//! Lattice Boltzmann kernel: D2Q9, BGK collision.
//!
//! The same algorithm as the WebGPU shaders in js/lbm-webgpu.js, rule for rule:
//! pull streaming with halfway bounce-back on solids, free-slip, no-slip or
//! periodic wall edges, equilibrium / zero-gradient boundary cells on open
//! edges, a Smagorinsky eddy viscosity, an outflow sponge, and momentum-exchange
//! forces on the objects. Populations are single precision, stored as structure
//! of arrays, f[i * N + cell], in two lattices that swap each step.
//!
//! Layout for large grids:
//!   * each row is cut into spans. Solid spans are skipped (their populations
//!     stay at rest). A span is "plain" when its cells and all their neighbours
//!     are inside the grid and not solid; there streaming needs no rules, and
//!     the loop runs four cells at a time where WebAssembly SIMD is built in.
//!     All other cells take the general path with the edge and boundary rules;
//!   * density and velocity are worked out only when the page asks for them
//!     (`fill_macro`), not on every step;
//!   * the links between fluid and objects are listed once per geometry.

use crate::{Advance, Kernel, P_CS2, P_DRIVE, P_NU, P_SPONGE_TAU, P_UIN};
use core::ops::{Add, Div, Mul, Sub};

const CX: [i32; 9] = [0, 1, 0, -1, 0, 1, -1, -1, 1];
const CY: [i32; 9] = [0, 0, 1, 0, -1, 1, 1, -1, -1];
const OPP: [usize; 9] = [0, 3, 4, 1, 2, 7, 8, 5, 6];
const MIR_X: [usize; 9] = [0, 3, 2, 1, 4, 6, 5, 8, 7];
const MIR_Y: [usize; 9] = [0, 1, 4, 3, 2, 8, 7, 6, 5];
const W0: f32 = 4.0 / 9.0;
const W1: f32 = 1.0 / 9.0;
const W2: f32 = 1.0 / 36.0;
const WD: [f64; 9] = [4.0 / 9.0, 1.0 / 9.0, 1.0 / 9.0, 1.0 / 9.0, 1.0 / 9.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0];

// Cell kinds in the low four bits of mask (js/config.js); odd kinds are solid.
const M_OBJECT: u32 = 1;
const M_VELOCITY: u32 = 2;
const M_PRESSURE: u32 = 4;
const M_DIR_SHIFT: u32 = 4;

const S_SOLID: u8 = 0;
const S_PLAIN: u8 = 1;
const S_GENERAL: u8 = 2;

#[derive(Clone, Copy)]
struct Span {
    start: u32,
    len: u32,
    kind: u8,
}

/// Collision constants.
#[derive(Clone, Copy)]
struct Coef {
    tau0: f32,
    d_tau: f32, // sponge: tau = tau0 + d_tau * weight^2
    smag: f32,  // 18 sqrt(2) Cs^2, 0 for no eddy viscosity
}

/// The arithmetic the collision needs, for one cell (f32) or four (F4).
trait Vf: Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Div<Output = Self> {
    const LANES: usize;
    fn splat(x: f32) -> Self;
    fn sqrt(self) -> Self;
    unsafe fn load(p: *const f32) -> Self;
    unsafe fn store(self, p: *mut f32);
}

impl Vf for f32 {
    const LANES: usize = 1;
    #[inline(always)]
    fn splat(x: f32) -> f32 {
        x
    }
    #[inline(always)]
    fn sqrt(self) -> f32 {
        f32::sqrt(self)
    }
    #[inline(always)]
    unsafe fn load(p: *const f32) -> f32 {
        *p
    }
    #[inline(always)]
    unsafe fn store(self, p: *mut f32) {
        *p = self;
    }
}

#[cfg(target_feature = "simd128")]
mod simd {
    use super::Vf;
    use core::arch::wasm32::*;
    use core::ops::{Add, Div, Mul, Sub};

    #[derive(Clone, Copy)]
    pub struct F4(v128);

    impl Add for F4 {
        type Output = F4;
        #[inline(always)]
        fn add(self, o: F4) -> F4 {
            F4(f32x4_add(self.0, o.0))
        }
    }
    impl Sub for F4 {
        type Output = F4;
        #[inline(always)]
        fn sub(self, o: F4) -> F4 {
            F4(f32x4_sub(self.0, o.0))
        }
    }
    impl Mul for F4 {
        type Output = F4;
        #[inline(always)]
        fn mul(self, o: F4) -> F4 {
            F4(f32x4_mul(self.0, o.0))
        }
    }
    impl Div for F4 {
        type Output = F4;
        #[inline(always)]
        fn div(self, o: F4) -> F4 {
            F4(f32x4_div(self.0, o.0))
        }
    }
    impl Vf for F4 {
        const LANES: usize = 4;
        #[inline(always)]
        fn splat(x: f32) -> F4 {
            F4(f32x4_splat(x))
        }
        #[inline(always)]
        fn sqrt(self) -> F4 {
            F4(f32x4_sqrt(self.0))
        }
        #[inline(always)]
        unsafe fn load(p: *const f32) -> F4 {
            F4(v128_load(p as *const v128))
        }
        #[inline(always)]
        unsafe fn store(self, p: *mut f32) {
            v128_store(p as *mut v128, self.0)
        }
    }
}

/// BGK collision of the populations f; sw is the sponge weight of the cell.
#[inline(always)]
fn collide<V: Vf>(f: [V; 9], sw: V, k: &Coef) -> [V; 9] {
    let [f0, f1, f2, f3, f4, f5, f6, f7, f8] = f;
    let one = V::splat(1.0);
    let rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8;
    let ir = one / rho;
    let ux = (f1 - f3 + f5 - f6 - f7 + f8) * ir;
    let uy = (f2 - f4 + f5 + f6 - f7 - f8) * ir;
    let base = one - V::splat(1.5) * (ux * ux + uy * uy);
    let (c3, c45) = (V::splat(3.0), V::splat(4.5));
    let (a5, a6) = (ux + uy, uy - ux);
    let (w1r, w2r) = (V::splat(W1) * rho, V::splat(W2) * rho);
    // equilibrium: w rho (1 + 3 cu + 4.5 cu^2 - 1.5 u^2); opposite directions share the even part
    let (qx, tx) = (base + c45 * ux * ux, c3 * ux);
    let (qy, ty) = (base + c45 * uy * uy, c3 * uy);
    let (q5, t5) = (base + c45 * a5 * a5, c3 * a5);
    let (q6, t6) = (base + c45 * a6 * a6, c3 * a6);
    // non-equilibrium parts
    let n0 = f0 - V::splat(W0) * rho * base;
    let n1 = f1 - w1r * (qx + tx);
    let n2 = f2 - w1r * (qy + ty);
    let n3 = f3 - w1r * (qx - tx);
    let n4 = f4 - w1r * (qy - ty);
    let n5 = f5 - w2r * (q5 + t5);
    let n6 = f6 - w2r * (q6 + t6);
    let n7 = f7 - w2r * (q5 - t5);
    let n8 = f8 - w2r * (q6 - t6);
    let mut tau = V::splat(k.tau0) + V::splat(k.d_tau) * sw * sw;
    if k.smag > 0.0 {
        let diag = n5 + n6 + n7 + n8;
        let pxx = n1 + n3 + diag;
        let pyy = n2 + n4 + diag;
        let pxy = n5 - n6 + n7 - n8;
        let q = (pxx * pxx + pyy * pyy + V::splat(2.0) * pxy * pxy).sqrt();
        tau = V::splat(0.5) * (tau + (tau * tau + V::splat(k.smag) * q * ir).sqrt());
    }
    let om = one / tau;
    [f0 - om * n0, f1 - om * n1, f2 - om * n2, f3 - om * n3, f4 - om * n4, f5 - om * n5, f6 - om * n6, f7 - om * n7, f8 - om * n8]
}

/// Stream and collide cells c0 .. end of a plain span, V::LANES at a time; returns the first cell not done.
/// Safety: every cell and its eight neighbours lie inside the planes of fin and fout.
#[inline(always)]
unsafe fn plain_run<V: Vf>(fin: *const f32, fout: *mut f32, sponge: *const f32, n: usize, nx: usize, c0: usize, end: usize, k: &Coef) -> usize {
    let mut c = c0;
    while c + V::LANES <= end {
        let f = [
            V::load(fin.add(c)),
            V::load(fin.add(n + c - 1)),
            V::load(fin.add(2 * n + c - nx)),
            V::load(fin.add(3 * n + c + 1)),
            V::load(fin.add(4 * n + c + nx)),
            V::load(fin.add(5 * n + c - 1 - nx)),
            V::load(fin.add(6 * n + c + 1 - nx)),
            V::load(fin.add(7 * n + c + 1 + nx)),
            V::load(fin.add(8 * n + c - 1 + nx)),
        ];
        let out = collide(f, V::load(sponge.add(c)), k);
        for i in 0..9 {
            out[i].store(fout.add(i * n + c));
        }
        c += V::LANES;
    }
    c
}

/// Equilibrium populations in double precision, as the page computes them for boundary cells.
fn equilibrium(rho: f64, ux: f64, uy: f64) -> [f32; 9] {
    let usq = 1.5 * (ux * ux + uy * uy);
    let mut e = [0.0f32; 9];
    for i in 0..9 {
        let cu = CX[i] as f64 * ux + CY[i] as f64 * uy;
        e[i] = (WD[i] * rho * (1.0 + 3.0 * cu + 4.5 * cu * cu - usq)) as f32;
    }
    e
}

pub struct Lbm {
    nx: usize,
    ny: usize,
    n: usize,
    modes: [u32; 4],
    fa: Vec<f32>, // current populations
    fb: Vec<f32>,
    mask: Vec<u32>,
    aux: Vec<f32>,
    mac: Vec<f32>,
    spans: Vec<Span>,
    links: [Vec<u32>; 9], // per direction j: index of the population that bounces off an object
    n_links: usize,
    n_fluid: usize,
    u_in: f64,
    drive: f64,
    p_scale: f64,
    coef: Coef,
    fx: f64,
    fy: f64,
    n_force: f64,
}

impl Lbm {
    pub fn new(nx: usize, ny: usize) -> Lbm {
        let n = nx * ny;
        let mut k = Lbm {
            nx,
            ny,
            n,
            modes: [1; 4],
            fa: vec![0.0; 9 * n],
            fb: vec![0.0; 9 * n],
            mask: vec![0; n],
            aux: vec![0.0; 3 * n],
            mac: vec![0.0; 3 * n],
            spans: Vec::new(),
            links: Default::default(),
            n_links: 0,
            n_fluid: 0,
            u_in: 0.1,
            drive: 1.0,
            p_scale: 0.015,
            coef: Coef { tau0: 0.6, d_tau: 0.0, smag: 0.0 },
            fx: 0.0,
            fy: 0.0,
            n_force: 0.0,
        };
        let rest = equilibrium(1.0, 0.0, 0.0);
        for i in 0..9 {
            k.fa[i * n..(i + 1) * n].fill(rest[i]);
            k.fb[i * n..(i + 1) * n].fill(rest[i]);
        }
        k
    }

    /// Momentum exchange on the objects: a population that bounces off an object
    /// in direction j gives it -2 c_j f.
    fn add_forces(&mut self) {
        let (mut fx, mut fy) = (0.0f64, 0.0f64);
        for j in 1..9 {
            let mut s = 0.0f64;
            for &idx in &self.links[j] {
                s += self.fa[idx as usize] as f64;
            }
            fx -= 2.0 * CX[j] as f64 * s;
            fy -= 2.0 * CY[j] as f64 * s;
        }
        self.fx += fx;
        self.fy += fy;
        self.n_force += 1.0;
    }

    /// Pull of direction i into cell (x, y) by the general rule, used on the first and
    /// last columns where the source can lie outside the grid in x.
    fn pull_general(&self, c: usize, x: i32, y: i32, i: usize) -> f32 {
        let (nx, ny, n) = (self.nx as i32, self.ny as i32, self.n);
        let m = &self.modes;
        let (mut sx, mut sy, mut d, mut bb) = (x - CX[i], y - CY[i], i, false);
        let ox = sx < 0 || sx >= nx;
        let oy = sy < 0 || sy >= ny;
        if ox && oy {
            if m[0] == 2 && m[2] == 2 {
                sx = (sx + nx) % nx;
                sy = (sy + ny) % ny;
            } else {
                bb = true;
            }
        } else if oy {
            let my = if sy < 0 { m[2] } else { m[3] };
            if my == 2 {
                sy = (sy + ny) % ny;
            } else if my == 0 {
                sy = y;
                d = MIR_Y[i];
            } else {
                bb = true;
            }
        } else if ox {
            let mx = if sx < 0 { m[0] } else { m[1] };
            if mx == 2 {
                sx = (sx + nx) % nx;
            } else if mx == 0 {
                sx = x;
                d = MIR_X[i];
            } else {
                bb = true;
            }
        }
        if !bb {
            let s = (sy * nx + sx) as usize;
            if self.mask[s] & 1 == 0 {
                return self.fa[d * n + s];
            }
        }
        self.fa[OPP[i] * n + c]
    }

    /// Open-edge boundary cell: fixed velocity, fixed pressure or zero gradient.
    fn boundary(&self, c: usize, m: u32) -> [f32; 9] {
        let (n, nx) = (self.n, self.nx);
        let kind = m & 15;
        if kind == M_VELOCITY {
            let ud = self.u_in * self.drive;
            return equilibrium(1.0, ud * self.aux[c] as f64, ud * self.aux[n + c] as f64);
        }
        // the inner neighbour
        let nb = match m >> M_DIR_SHIFT {
            0 => c + 1,
            1 => c.wrapping_sub(1),
            2 => c + nx,
            _ => c.wrapping_sub(nx),
        };
        let nb = if nb < n { nb } else { c };
        let mut g = [0.0f32; 9];
        for i in 0..9 {
            g[i] = self.fa[i * n + nb];
        }
        if kind == M_PRESSURE {
            let (mut r, mut mx, mut my) = (0.0f64, 0.0f64, 0.0f64);
            for i in 0..9 {
                r += g[i] as f64;
                mx += CX[i] as f64 * g[i] as f64;
                my += CY[i] as f64 * g[i] as f64;
            }
            return equilibrium(1.0 + self.p_scale * self.drive * self.aux[c] as f64, mx / r, my / r);
        }
        g // zero gradient
    }

    /// The cells of a span that need the edge and boundary rules.
    fn general_span(&mut self, start: usize, len: usize) {
        let (nx, ny, n) = (self.nx, self.ny, self.n);
        let y = start / nx;
        // Pull rule of this row for the inner columns: read population dn[i] at cell c + o[i],
        // or bounce back (bb[i]) off a no-slip bottom or top edge.
        let mut o = [0isize; 9];
        let mut dn = [0usize; 9];
        let mut bb = [false; 9];
        for i in 1..9 {
            let sy = y as i32 - CY[i];
            if sy >= 0 && sy < ny as i32 {
                o[i] = (-CX[i] - CY[i] * nx as i32) as isize;
                dn[i] = i;
                continue;
            }
            let wm = if sy < 0 { self.modes[2] } else { self.modes[3] };
            if wm == 0 {
                // specular reflection
                o[i] = -CX[i] as isize;
                dn[i] = MIR_Y[i];
            } else if wm == 1 {
                bb[i] = true;
            } else {
                // periodic
                o[i] = (-CX[i] + ((sy + ny as i32) % ny as i32 - y as i32) * nx as i32) as isize;
                dn[i] = i;
            }
        }
        let coef = self.coef;
        for c in start..start + len {
            let m = self.mask[c];
            if m & 1 == 1 {
                continue;
            }
            let out = if m != 0 {
                self.boundary(c, m)
            } else {
                let x = c - y * nx;
                let mut f = [self.fa[c]; 9];
                if x == 0 || x == nx - 1 {
                    for i in 1..9 {
                        f[i] = self.pull_general(c, x as i32, y as i32, i);
                    }
                } else {
                    for i in 1..9 {
                        let s = (c as isize + o[i]) as usize;
                        // halfway bounce-back: the opposite population of this cell
                        f[i] = if bb[i] || self.mask[s] & 1 == 1 { self.fa[OPP[i] * n + c] } else { self.fa[dn[i] * n + s] };
                    }
                }
                collide::<f32>(f, self.aux[2 * n + c], &coef)
            };
            for i in 0..9 {
                self.fb[i * n + c] = out[i];
            }
        }
    }

    #[inline(never)]
    fn step(&mut self) {
        if self.n_links > 0 {
            self.add_forces();
        }
        let (nx, n) = (self.nx, self.n);
        let coef = self.coef;
        for s in 0..self.spans.len() {
            let sp = self.spans[s];
            let (start, len) = (sp.start as usize, sp.len as usize);
            match sp.kind {
                S_PLAIN => {
                    // set_geometry puts plain spans strictly inside the grid
                    assert!(start > nx && start + len + nx < n && self.fa.len() == 9 * n && self.fb.len() == 9 * n && self.aux.len() == 3 * n);
                    let (fin, fout, sponge) = (self.fa.as_ptr(), self.fb.as_mut_ptr(), self.aux[2 * n..].as_ptr());
                    let end = start + len;
                    unsafe {
                        #[cfg(target_feature = "simd128")]
                        let done = plain_run::<simd::F4>(fin, fout, sponge, n, nx, start, end, &coef);
                        #[cfg(not(target_feature = "simd128"))]
                        let done = start;
                        plain_run::<f32>(fin, fout, sponge, n, nx, done, end, &coef);
                    }
                }
                S_GENERAL => self.general_span(start, len),
                _ => {}
            }
        }
        core::mem::swap(&mut self.fa, &mut self.fb);
    }

    fn write_solids(&mut self) {
        let n = self.n;
        let rest = equilibrium(1.0, 0.0, 0.0);
        for c in 0..n {
            if self.mask[c] & 1 == 1 {
                for i in 0..9 {
                    self.fa[i * n + c] = rest[i];
                    self.fb[i * n + c] = rest[i];
                }
            }
        }
    }
}

impl Kernel for Lbm {
    fn mask(&mut self) -> &mut [u32] {
        &mut self.mask
    }
    fn aux(&mut self) -> &mut [f32] {
        &mut self.aux
    }
    fn mac(&mut self) -> &mut [f32] {
        &mut self.mac
    }

    fn set_geometry(&mut self, modes: [u32; 4]) -> i32 {
        let (nx, ny, n) = (self.nx, self.ny, self.n);
        self.modes = modes;
        // solid cells hold the rest state in both lattices and are never updated
        self.write_solids();
        self.spans.clear();
        self.n_fluid = 0;
        let mask = &self.mask;
        for y in 0..ny {
            let row = y * nx;
            let inner_row = y >= 1 && y + 1 < ny;
            for x in 0..nx {
                let c = row + x;
                let m = mask[c];
                let kind = if m & 1 == 1 {
                    S_SOLID
                } else if m == 0 && inner_row && x >= 1 && x + 1 < nx && {
                    let (s, t) = (c - nx, c + nx);
                    (mask[s - 1] | mask[s] | mask[s + 1] | mask[c - 1] | mask[c + 1] | mask[t - 1] | mask[t] | mask[t + 1]) & 1 == 0
                } {
                    S_PLAIN
                } else {
                    S_GENERAL
                };
                if m == 0 {
                    self.n_fluid += 1;
                }
                match self.spans.last_mut() {
                    Some(sp) if x > 0 && sp.kind == kind => sp.len += 1,
                    _ => self.spans.push(Span { start: c as u32, len: 1, kind }),
                }
            }
        }
        self.spans.shrink_to_fit();
        // fluid cells next to an object carry the momentum-exchange force
        self.n_links = 0;
        for j in 1..9 {
            self.links[j].clear();
        }
        for y in 0..ny as i32 {
            for x in 0..nx as i32 {
                let c = y as usize * nx + x as usize;
                if mask[c] != 0 {
                    continue;
                }
                for j in 1..9 {
                    let (sx, sy) = (x - CX[j], y - CY[j]);
                    if sx < 0 || sx >= nx as i32 || sy < 0 || sy >= ny as i32 {
                        continue;
                    }
                    if mask[sy as usize * nx + sx as usize] == M_OBJECT {
                        self.links[j].push((OPP[j] * n + c) as u32);
                        self.n_links += 1;
                    }
                }
            }
        }
        for j in 1..9 {
            self.links[j].shrink_to_fit();
        }
        self.n_fluid as i32
    }

    fn set_params(&mut self, p: &[f64]) {
        let u = p[P_UIN];
        self.u_in = u;
        self.drive = p[P_DRIVE];
        self.p_scale = 1.5 * u * u;
        let tau0 = 3.0 * p[P_NU] + 0.5;
        self.coef = Coef {
            tau0: tau0 as f32,
            d_tau: (p[P_SPONGE_TAU].max(tau0) - tau0) as f32,
            smag: (18.0 * core::f64::consts::SQRT_2 * p[P_CS2]) as f32,
        };
    }

    fn reset(&mut self, amp: f64, xb: f64, yb: f64, sig2: f64) {
        let (nx, ny, n) = (self.nx, self.ny, self.n);
        for y in 0..ny {
            for x in 0..nx {
                let c = y * nx + x;
                let uy = if self.mask[c] & 1 == 1 || amp == 0.0 {
                    0.0
                } else {
                    let (dx, dy) = (x as f64 + 0.5 - xb, y as f64 + 0.5 - yb);
                    amp * (-(dx * dx + dy * dy) / sig2).exp()
                };
                let e = equilibrium(1.0, 0.0, uy);
                for i in 0..9 {
                    self.fa[i * n + c] = e[i];
                }
            }
        }
        self.write_solids();
        self.clear_forces();
    }

    /// One step covers one lattice time unit.
    fn advance(&mut self, amount: f64, max_steps: u32) -> Advance {
        let steps = if amount > 0.0 { (amount.ceil().min(4.0e9) as u32).min(max_steps) } else { 0 };
        for _ in 0..steps {
            self.step();
        }
        // a NaN or an infinity anywhere shows in the sum of the rest populations
        let mut acc = [0.0f32; 4];
        for ch in self.fa[..self.n].chunks_exact(4) {
            acc[0] += ch[0];
            acc[1] += ch[1];
            acc[2] += ch[2];
            acc[3] += ch[3];
        }
        let mut sum = acc[0] + acc[1] + acc[2] + acc[3];
        for &x in self.fa[..self.n].chunks_exact(4).remainder() {
            sum += x;
        }
        Advance { steps, time: steps as f64, ok: sum.is_finite() }
    }

    fn fill_macro(&mut self) {
        let n = self.n;
        let f = &self.fa;
        for c in 0..n {
            let (f1, f2, f3, f4) = (f[n + c], f[2 * n + c], f[3 * n + c], f[4 * n + c]);
            let (f5, f6, f7, f8) = (f[5 * n + c], f[6 * n + c], f[7 * n + c], f[8 * n + c]);
            let r = f[c] + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8;
            self.mac[c] = r;
            self.mac[n + c] = (f1 - f3 + f5 - f6 - f7 + f8) / r;
            self.mac[2 * n + c] = (f2 - f4 + f5 + f6 - f7 - f8) / r;
        }
    }

    /// Force on the objects summed over the steps since the last clear: x, y and the step count.
    fn forces(&self) -> [f64; 3] {
        [self.fx, self.fy, self.n_force]
    }

    fn clear_forces(&mut self) {
        self.fx = 0.0;
        self.fy = 0.0;
        self.n_force = 0.0;
    }

    fn stat(&self, id: u32) -> f64 {
        match id {
            3 => self.n_fluid as f64,
            _ => 0.0,
        }
    }

    fn set_option(&mut self, _id: u32, _value: f64) {}
}
