//! Pocket Flow 2D: incompressible finite volume solver for WebAssembly.
//!
//! Incompressible Navier-Stokes on a staggered (MAC) Cartesian grid with a
//! projection method, in the same lattice units as the lattice Boltzmann
//! solver (cell size h = 1, the same U and kinematic viscosity nu), so the app
//! reuses its renderer, its colour scales and its Cd, Cl and Cp formulas.
//!
//!   predictor   u* = u^n + dt [ (1 + r/2) H^n - (r/2) H^(n-1) ],  r = dt / dt_old
//!               H  = -div(u u) + div(nu_eff grad u)
//!   pressure    lap p = div(u*) / dt         (PCG with an aggregation multigrid V-cycle,
//!                                              mg.rs; modified incomplete Cholesky as option 0)
//!   corrector   u^(n+1) = u* - dt grad p
//!
//! Advection is conservative with the van Leer TVD limiter, diffusion uses the
//! five-point Laplacian with nu_eff = nu + Smagorinsky + outflow sponge.
//! The pressure p is kinematic (density 1); the app shows rho = 1 + 3 p, the
//! lattice Boltzmann density with the same pressure, so Cp = p / (U^2 / 2).
//!
//! The case comes from the app's mask and aux arrays (see js/geometry.js):
//!   fluid cells        unknown velocity and pressure
//!   solid cells        no-slip, the wall halfway between cell centres
//!   velocity cells     fixed velocity uIn * drive * aux (Dirichlet)
//!   pressure cells     fixed pressure Cp * U^2/2 * drive at the cell centre
//!   zero-grad cells    the normal velocity is copied from inside, then the
//!                      outflow is scaled so mass is conserved when no edge
//!                      has a fixed pressure
//!   grid edges         [L, R, B, T]: 0 free-slip, 1 no-slip, 2 periodic
//!
//! The exports are plain C functions; JavaScript writes mask and aux into the
//! module's memory, calls setup, then step, and reads the cell values back.

#![allow(static_mut_refs)]
#![allow(clippy::too_many_arguments)]

mod mg;

const HALO: i32 = 2;

// Cell types
const C_FLUID: u8 = 0;
const C_SOLID: u8 = 1; // no-slip solid or a no-slip grid edge
const C_SLIP: u8 = 2; // outside a free-slip grid edge
const C_VEL: u8 = 3;
const C_PRES: u8 = 4;
const C_ZERO: u8 = 5;

// Face kinds
const F_INT: u8 = 0; // unknown, fluid on both sides
const F_OUTP: u8 = 1; // unknown, fluid next to a fixed-pressure cell
const F_OUTZ: u8 = 2; // fluid next to a zero-gradient cell: copied from src, then mass-corrected
const F_FIX: u8 = 3; // fixed: 0 at a solid, or the velocity of a velocity cell (src = that cell)
const F_BCV: u8 = 4; // ghost next to velocity cells: their value (src, src2)
const F_COPY: u8 = 5; // ghost next to a pressure or zero-gradient cell: copy of src
const F_WRAP: u8 = 6; // periodic image of src
const F_REFLECT: u8 = 7; // ghost inside a no-slip solid: minus the face that reads it
const F_MIRROR: u8 = 8; // ghost outside a free-slip edge: plus the face that reads it

struct Solver {
    nx: i32,
    ny: i32,
    n: usize,
    w: i32,  // cells per extended row (nx + 2 HALO)
    modes: [u32; 4],
    px: bool,
    py: bool,

    mask: Vec<u32>,
    aux: Vec<f32>,
    mac: Vec<f32>,

    // faces: u at x = i (between cells i-1 and i), v at y = j
    u: Vec<f64>,
    v: Vec<f64>,
    hu: Vec<f64>,
    hv: Vec<f64>,
    hu_new: Vec<f64>,
    hv_new: Vec<f64>,
    ukind: Vec<u8>,
    vkind: Vec<u8>,
    usrc: Vec<i32>,
    vsrc: Vec<i32>,
    usrc2: Vec<i32>,
    vsrc2: Vec<i32>,

    // unknown faces with the array cells on their low and high sides
    unk_u: Vec<u32>,
    unk_ua: Vec<u32>,
    unk_ub: Vec<u32>,
    unk_v: Vec<u32>,
    unk_va: Vec<u32>,
    unk_vb: Vec<u32>,
    // filled faces, in order
    fill_fix_u: Vec<u32>,
    fill_fix_v: Vec<u32>,
    fill_cw_u: Vec<u32>,
    fill_cw_v: Vec<u32>,
    outz_u: Vec<u32>,
    outz_v: Vec<u32>,
    outz_us: Vec<f64>,
    outz_vs: Vec<f64>,
    n_outp: usize,

    // cells
    ctype: Vec<u8>, // per array cell
    inner: Vec<i32>, // inner neighbour (array index) of boundary cells
    fluid: Vec<u32>,
    nb: Vec<i32>, // 4 pressure links per cell (array index or -1)
    diag: Vec<f64>,
    aplus_i: Vec<f64>,
    aplus_j: Vec<f64>,
    precon: Vec<f64>,
    p: Vec<f64>,
    rhs: Vec<f64>,
    r: Vec<f64>,
    z: Vec<f64>,
    d: Vec<f64>,
    q: Vec<f64>,
    nu_eff: Vec<f64>,
    mg: Option<mg::Mg>,
    precond_kind: u32, // 1 aggregation multigrid, 0 MIC(0)
    mg_alpha: f64,
    mg_sweeps: u32,
    rb: Vec<f64>,
    zb: Vec<f64>,
    obj_faces: Vec<u32>, // fluid cell * 4 + direction (0 +x, 1 -x, 2 +y, 3 -y) into an object

    // parameters
    u_in: f64,
    drive: f64,
    nu: f64,
    cs2: f64,
    p_kin: f64, // U^2 / 2: Cp -> kinematic pressure
    nu_sponge: f64,
    cfl: f64,
    dt_max: f64,
    tol: f64,
    max_iter: u32,

    // state
    dt_old: f64,
    first: bool,
    fx: f64,
    fy: f64,
    ftime: f64,
    last_iters: u32,
    last_res: f64,
}

static mut SOLVER: Option<Box<Solver>> = None;

fn s() -> &'static mut Solver {
    unsafe { SOLVER.as_mut().expect("init first") }
}

#[inline]
fn van_leer(r: f64) -> f64 {
    (r + r.abs()) / (1.0 + r.abs())
}

/// Face value by the TVD rule. a: transporting velocity; lo/hi: values on the
/// two sides; llo/hhi: the next values out, with flags that switch the limiter
/// off when they are ghost reflections.
#[inline]
fn tvd(a: f64, llo: f64, lo: f64, hi: f64, hhi: f64, ok_lo: bool, ok_hi: bool) -> f64 {
    if a >= 0.0 {
        let den = hi - lo;
        if !ok_lo || den.abs() < 1e-30 {
            return lo;
        }
        lo + 0.5 * van_leer((lo - llo) / den) * den
    } else {
        let den = lo - hi;
        if !ok_hi || den.abs() < 1e-30 {
            return hi;
        }
        hi + 0.5 * van_leer((hi - hhi) / den) * den
    }
}

impl Solver {
    fn new(nx: i32, ny: i32) -> Solver {
        let n = (nx * ny) as usize;
        let w = nx + 2 * HALO;
        let hh = ny + 2 * HALO;
        let nuf = ((w + 1) * hh) as usize;
        let nvf = (w * (hh + 1)) as usize;
        Solver {
            nx,
            ny,
            n,
            w,
            modes: [1; 4],
            px: false,
            py: false,
            mask: vec![0; n],
            aux: vec![0.0; 3 * n],
            mac: vec![0.0; 3 * n],
            u: vec![0.0; nuf],
            v: vec![0.0; nvf],
            hu: vec![0.0; nuf],
            hv: vec![0.0; nvf],
            hu_new: vec![0.0; nuf],
            hv_new: vec![0.0; nvf],
            ukind: vec![F_REFLECT; nuf],
            vkind: vec![F_REFLECT; nvf],
            usrc: vec![-1; nuf],
            vsrc: vec![-1; nvf],
            usrc2: vec![-1; nuf],
            vsrc2: vec![-1; nvf],
            unk_u: Vec::new(),
            unk_ua: Vec::new(),
            unk_ub: Vec::new(),
            unk_v: Vec::new(),
            unk_va: Vec::new(),
            unk_vb: Vec::new(),
            fill_fix_u: Vec::new(),
            fill_fix_v: Vec::new(),
            fill_cw_u: Vec::new(),
            fill_cw_v: Vec::new(),
            outz_u: Vec::new(),
            outz_v: Vec::new(),
            outz_us: Vec::new(),
            outz_vs: Vec::new(),
            n_outp: 0,
            ctype: vec![C_SOLID; n],
            inner: vec![-1; n],
            fluid: Vec::new(),
            nb: vec![-1; 4 * n],
            diag: vec![0.0; n],
            aplus_i: vec![0.0; n],
            aplus_j: vec![0.0; n],
            precon: vec![0.0; n],
            p: vec![0.0; n],
            rhs: vec![0.0; n],
            r: vec![0.0; n],
            z: vec![0.0; n],
            d: vec![0.0; n],
            q: vec![0.0; n],
            nu_eff: vec![0.0; n],
            mg: None,
            precond_kind: 1,
            mg_alpha: 1.8,
            mg_sweeps: 1,
            rb: Vec::new(),
            zb: Vec::new(),
            obj_faces: Vec::new(),
            u_in: 0.1,
            drive: 1.0,
            nu: 0.01,
            cs2: 0.0,
            p_kin: 0.005,
            nu_sponge: 0.0,
            cfl: 0.4,
            dt_max: 4.0,
            tol: 1e-4,
            max_iter: 400,
            dt_old: 0.0,
            first: true,
            fx: 0.0,
            fy: 0.0,
            ftime: 0.0,
            last_iters: 0,
            last_res: 0.0,
        }
    }

    // ---- indexing -------------------------------------------------------

    #[inline]
    fn fu(&self, i: i32, j: i32) -> usize {
        ((j + HALO) * (self.w + 1) + (i + HALO)) as usize
    }
    #[inline]
    fn fv(&self, i: i32, j: i32) -> usize {
        ((j + HALO) * self.w + (i + HALO)) as usize
    }
    #[inline]
    fn in_u(&self, i: i32, j: i32) -> bool {
        i >= -HALO && i <= self.nx + HALO && j >= -HALO && j < self.ny + HALO
    }
    #[inline]
    fn in_v(&self, i: i32, j: i32) -> bool {
        i >= -HALO && i < self.nx + HALO && j >= -HALO && j <= self.ny + HALO
    }

    /// Cell type and array index at (i, j), wrapping periodic edges.
    fn cell(&self, mut i: i32, mut j: i32) -> (u8, i32) {
        if self.px {
            i = i.rem_euclid(self.nx);
        }
        if self.py {
            j = j.rem_euclid(self.ny);
        }
        if i >= 0 && i < self.nx && j >= 0 && j < self.ny {
            let c = (j * self.nx + i) as usize;
            return (self.ctype[c], c as i32);
        }
        let mode = if j < 0 {
            self.modes[2]
        } else if j >= self.ny {
            self.modes[3]
        } else if i < 0 {
            self.modes[0]
        } else {
            self.modes[1]
        };
        (if mode == 0 { C_SLIP } else { C_SOLID }, -1)
    }

    /// Offset (di, dj) of a boundary cell's inner neighbour.
    fn inner_off(&self, c: i32) -> (i32, i32) {
        let dir = self.mask[c as usize] >> 4;
        match dir {
            0 => (1, 0),
            1 => (-1, 0),
            2 => (0, 1),
            _ => (0, -1),
        }
    }

    // ---- set-up ----------------------------------------------------------

    /// Classify one face between cell a (low side) and cell b (high side).
    /// Returns (kind, src, src2, outz sign). `shift` turns a cell offset into
    /// the face index of the same face kind shifted by that offset.
    fn classify(&self, a: (u8, i32), b: (u8, i32), comp: usize, at: (i32, i32), is_u: bool) -> (u8, i32, i32, f64) {
        let (ta, ca) = a;
        let (tb, cb) = b;
        let fa = ta == C_FLUID;
        let fb = tb == C_FLUID;
        let shifted = |off: (i32, i32)| -> i32 {
            let (i, j) = (at.0 + off.0, at.1 + off.1);
            if is_u {
                if self.in_u(i, j) { self.fu(i, j) as i32 } else { -1 }
            } else if self.in_v(i, j) {
                self.fv(i, j) as i32
            } else {
                -1
            }
        };
        let _ = comp;
        if fa && fb {
            return (F_INT, -1, -1, 0.0);
        }
        if fa || fb {
            let (to, co, sign) = if fa { (tb, cb, 1.0) } else { (ta, ca, -1.0) };
            return match to {
                C_PRES => (F_OUTP, -1, -1, 0.0),
                C_ZERO => (F_OUTZ, shifted(self.inner_off(co)), -1, sign),
                C_VEL => (F_FIX, co, -1, 0.0),
                _ => (F_FIX, -1, -1, 0.0),
            };
        }
        // ghost face: no fluid on either side
        if ta == C_VEL || tb == C_VEL {
            let s1 = if ta == C_VEL { ca } else { cb };
            let s2 = if tb == C_VEL { cb } else { ca };
            return (F_BCV, s1, s2, 0.0);
        }
        for (t, c) in [(ta, ca), (tb, cb)] {
            if t == C_PRES || t == C_ZERO {
                return (F_COPY, shifted(self.inner_off(c)), -1, 0.0);
            }
        }
        if ta == C_SLIP || tb == C_SLIP {
            return (F_MIRROR, -1, -1, 0.0);
        }
        (F_REFLECT, -1, -1, 0.0)
    }

    fn setup(&mut self, m: [u32; 4]) -> i32 {
        let (nx, ny, n) = (self.nx, self.ny, self.n);
        self.modes = m;
        self.px = m[0] == 2 || m[1] == 2;
        self.py = m[2] == 2 || m[3] == 2;
        for c in 0..n {
            let mk = self.mask[c];
            let t = if mk & 1 == 1 {
                C_SOLID
            } else {
                match mk & 15 {
                    0 => C_FLUID,
                    2 => C_VEL,
                    4 => C_PRES,
                    6 => C_ZERO,
                    _ => C_SOLID,
                }
            };
            self.ctype[c] = t;
            self.inner[c] = -1;
            if t == C_VEL || t == C_PRES || t == C_ZERO {
                let (di, dj) = self.inner_off(c as i32);
                let (i, j) = ((c as i32) % nx + di, (c as i32) / nx + dj);
                let (_, ci) = self.cell(i, j);
                self.inner[c] = ci;
            }
        }

        // u faces
        let nuf = self.u.len();
        for k in 0..nuf {
            self.ukind[k] = F_REFLECT;
            self.usrc[k] = -1;
            self.usrc2[k] = -1;
        }
        let nvf = self.v.len();
        for k in 0..nvf {
            self.vkind[k] = F_REFLECT;
            self.vsrc[k] = -1;
            self.vsrc2[k] = -1;
        }
        self.unk_u.clear();
        self.unk_ua.clear();
        self.unk_ub.clear();
        self.unk_v.clear();
        self.unk_va.clear();
        self.unk_vb.clear();
        self.fill_fix_u.clear();
        self.fill_fix_v.clear();
        self.fill_cw_u.clear();
        self.fill_cw_v.clear();
        self.outz_u.clear();
        self.outz_v.clear();
        self.outz_us.clear();
        self.outz_vs.clear();
        self.n_outp = 0;

        for j in -HALO..ny + HALO {
            for i in -HALO..=nx + HALO {
                let k = self.fu(i, j);
                let wrap_x = self.px && (i < 0 || i >= nx);
                let wrap_y = self.py && (j < 0 || j >= ny);
                if wrap_x || wrap_y {
                    let wi = if self.px { i.rem_euclid(nx) } else { i };
                    let wj = if self.py { j.rem_euclid(ny) } else { j };
                    self.ukind[k] = F_WRAP;
                    self.usrc[k] = self.fu(wi, wj) as i32;
                    continue;
                }
                let a = self.cell(i - 1, j);
                let b = self.cell(i, j);
                let (kind, s1, s2, sg) = self.classify(a, b, 0, (i, j), true);
                self.ukind[k] = kind;
                self.usrc[k] = s1;
                self.usrc2[k] = s2;
                match kind {
                    F_INT | F_OUTP => {
                        if kind == F_OUTP {
                            self.n_outp += 1;
                        }
                        self.unk_u.push(k as u32);
                        self.unk_ua.push(a.1.max(0) as u32);
                        self.unk_ub.push(b.1.max(0) as u32);
                    }
                    F_OUTZ => {
                        self.outz_u.push(k as u32);
                        self.outz_us.push(sg);
                    }
                    F_FIX | F_BCV => self.fill_fix_u.push(k as u32),
                    F_COPY => self.fill_cw_u.push(k as u32),
                    _ => {}
                }
            }
        }
        for j in -HALO..=ny + HALO {
            for i in -HALO..nx + HALO {
                let k = self.fv(i, j);
                let wrap_x = self.px && (i < 0 || i >= nx);
                let wrap_y = self.py && (j < 0 || j >= ny);
                if wrap_x || wrap_y {
                    let wi = if self.px { i.rem_euclid(nx) } else { i };
                    let wj = if self.py { j.rem_euclid(ny) } else { j };
                    self.vkind[k] = F_WRAP;
                    self.vsrc[k] = self.fv(wi, wj) as i32;
                    continue;
                }
                let a = self.cell(i, j - 1);
                let b = self.cell(i, j);
                let (kind, s1, s2, sg) = self.classify(a, b, 1, (i, j), false);
                self.vkind[k] = kind;
                self.vsrc[k] = s1;
                self.vsrc2[k] = s2;
                match kind {
                    F_INT | F_OUTP => {
                        if kind == F_OUTP {
                            self.n_outp += 1;
                        }
                        self.unk_v.push(k as u32);
                        self.unk_va.push(a.1.max(0) as u32);
                        self.unk_vb.push(b.1.max(0) as u32);
                    }
                    F_OUTZ => {
                        self.outz_v.push(k as u32);
                        self.outz_vs.push(sg);
                    }
                    F_FIX | F_BCV => self.fill_fix_v.push(k as u32),
                    F_COPY => self.fill_cw_v.push(k as u32),
                    _ => {}
                }
            }
        }
        // Wrapped faces copy their source; a wrapped ghost reflection stays a reflection.
        for k in 0..nuf {
            if self.ukind[k] == F_WRAP {
                let sk = self.ukind[self.usrc[k] as usize];
                if sk == F_REFLECT || sk == F_MIRROR {
                    self.ukind[k] = sk;
                } else {
                    self.fill_cw_u.push(k as u32);
                }
            }
        }
        for k in 0..nvf {
            if self.vkind[k] == F_WRAP {
                let sk = self.vkind[self.vsrc[k] as usize];
                if sk == F_REFLECT || sk == F_MIRROR {
                    self.vkind[k] = sk;
                } else {
                    self.fill_cw_v.push(k as u32);
                }
            }
        }
        // A copy whose source lies off the grid reads as a reflection.
        for k in 0..nuf {
            if (self.ukind[k] == F_COPY || self.ukind[k] == F_OUTZ) && self.usrc[k] < 0 {
                self.ukind[k] = if self.ukind[k] == F_OUTZ { F_FIX } else { F_REFLECT };
            }
        }
        for k in 0..nvf {
            if (self.vkind[k] == F_COPY || self.vkind[k] == F_OUTZ) && self.vsrc[k] < 0 {
                self.vkind[k] = if self.vkind[k] == F_OUTZ { F_FIX } else { F_REFLECT };
            }
        }
        self.outz_u.retain(|&k| self.ukind[k as usize] == F_OUTZ);
        self.outz_v.retain(|&k| self.vkind[k as usize] == F_OUTZ);
        self.rebuild_outz_signs();

        self.build_pressure();
        self.build_objects();
        self.fluid.len() as i32
    }

    fn rebuild_outz_signs(&mut self) {
        let (nx, w) = (self.nx, self.w);
        let _ = nx;
        let mut su = Vec::with_capacity(self.outz_u.len());
        for &k in &self.outz_u {
            let i = (k as i32) % (w + 1) - HALO;
            let j = (k as i32) / (w + 1) - HALO;
            let (ta, _) = self.cell(i - 1, j);
            su.push(if ta == C_FLUID { 1.0 } else { -1.0 });
        }
        let mut sv = Vec::with_capacity(self.outz_v.len());
        for &k in &self.outz_v {
            let i = (k as i32) % w - HALO;
            let j = (k as i32) / w - HALO;
            let (ta, _) = self.cell(i, j - 1);
            sv.push(if ta == C_FLUID { 1.0 } else { -1.0 });
        }
        self.outz_us = su;
        self.outz_vs = sv;
    }

    fn build_pressure(&mut self) {
        let (nx, n) = (self.nx as usize, self.n);
        self.fluid.clear();
        for c in 0..n {
            if self.ctype[c] == C_FLUID {
                self.fluid.push(c as u32);
            }
        }
        for x in self.nb.iter_mut() {
            *x = -1;
        }
        for x in self.diag.iter_mut() {
            *x = 0.0;
        }
        let mut dirichlet = vec![false; n];
        let link = |nb: &mut Vec<i32>, diag: &mut Vec<f64>, a: usize, b: usize| {
            for k in 0..4 {
                if nb[4 * a + k] < 0 {
                    nb[4 * a + k] = b as i32;
                    break;
                }
            }
            diag[a] += 1.0;
        };
        for t in 0..self.unk_u.len() {
            let (a, b) = (self.unk_ua[t] as usize, self.unk_ub[t] as usize);
            let fa = self.ctype[a] == C_FLUID;
            let fb = self.ctype[b] == C_FLUID;
            if fa && fb {
                link(&mut self.nb, &mut self.diag, a, b);
                link(&mut self.nb, &mut self.diag, b, a);
            } else if fa {
                self.diag[a] += 1.0;
                dirichlet[a] = true;
            } else if fb {
                self.diag[b] += 1.0;
                dirichlet[b] = true;
            }
        }
        for t in 0..self.unk_v.len() {
            let (a, b) = (self.unk_va[t] as usize, self.unk_vb[t] as usize);
            let fa = self.ctype[a] == C_FLUID;
            let fb = self.ctype[b] == C_FLUID;
            if fa && fb {
                link(&mut self.nb, &mut self.diag, a, b);
                link(&mut self.nb, &mut self.diag, b, a);
            } else if fa {
                self.diag[a] += 1.0;
                dirichlet[a] = true;
            } else if fb {
                self.diag[b] += 1.0;
                dirichlet[b] = true;
            }
        }
        // Each connected fluid region without a fixed pressure gets one pinned cell.
        let mut comp = vec![-1i32; n];
        let mut stack: Vec<usize> = Vec::new();
        for &c0 in &self.fluid {
            let c0 = c0 as usize;
            if comp[c0] >= 0 {
                continue;
            }
            comp[c0] = c0 as i32;
            stack.push(c0);
            let mut has_d = false;
            while let Some(c) = stack.pop() {
                has_d |= dirichlet[c];
                for k in 0..4 {
                    let b = self.nb[4 * c + k];
                    if b >= 0 && comp[b as usize] < 0 {
                        comp[b as usize] = c0 as i32;
                        stack.push(b as usize);
                    }
                }
            }
            if !has_d {
                self.diag[c0] += 1.0;
            }
        }
        // Modified incomplete Cholesky, MIC(0) (Bridson), on the non-wrapping links.
        for c in 0..n {
            self.aplus_i[c] = 0.0;
            self.aplus_j[c] = 0.0;
            self.precon[c] = 0.0;
        }
        for &c in &self.fluid {
            let c = c as usize;
            for k in 0..4 {
                let b = self.nb[4 * c + k];
                if b < 0 {
                    continue;
                }
                let b = b as usize;
                if b == c + 1 && c % nx != nx - 1 {
                    self.aplus_i[c] = -1.0;
                }
                if b == c + nx {
                    self.aplus_j[c] = -1.0;
                }
            }
        }
        let tau = 0.97;
        let sigma = 0.25;
        for idx in 0..self.fluid.len() {
            let c = self.fluid[idx] as usize;
            let mut e = self.diag[c];
            if c >= 1 && c % nx != 0 && self.ctype[c - 1] == C_FLUID {
                let a = self.aplus_i[c - 1] * self.precon[c - 1];
                e -= a * a + tau * self.aplus_i[c - 1] * self.aplus_j[c - 1] * self.precon[c - 1] * self.precon[c - 1];
            }
            if c >= nx && self.ctype[c - nx] == C_FLUID {
                let a = self.aplus_j[c - nx] * self.precon[c - nx];
                e -= a * a + tau * self.aplus_j[c - nx] * self.aplus_i[c - nx] * self.precon[c - nx] * self.precon[c - nx];
            }
            if e < sigma * self.diag[c] {
                e = self.diag[c];
            }
            self.precon[c] = 1.0 / e.sqrt();
        }
        self.build_mg();
    }

    /// Level-0 matrix in compact CSR form (fluid cells only) for the multigrid preconditioner.
    fn build_mg(&mut self) {
        let nx = self.nx;
        let nf = self.fluid.len();
        let mut fidx = vec![-1i32; self.n];
        for (k, &c) in self.fluid.iter().enumerate() {
            fidx[c as usize] = k as i32;
        }
        let mut rowptr = Vec::with_capacity(nf + 1);
        let mut col = Vec::with_capacity(5 * nf);
        let mut val = Vec::with_capacity(5 * nf);
        let mut ci = Vec::with_capacity(nf);
        let mut cj = Vec::with_capacity(nf);
        rowptr.push(0u32);
        for (k, &c) in self.fluid.iter().enumerate() {
            let c = c as usize;
            let mut row: Vec<(u32, f64)> = vec![(k as u32, self.diag[c])];
            for t in 0..4 {
                let b = self.nb[4 * c + t];
                if b >= 0 {
                    row.push((fidx[b as usize] as u32, -1.0));
                }
            }
            row.sort_by_key(|e| e.0);
            for (cc, v) in row {
                col.push(cc);
                val.push(v);
            }
            rowptr.push(col.len() as u32);
            ci.push(c as i32 % nx);
            cj.push(c as i32 / nx);
        }
        self.rb = vec![0.0; nf];
        self.zb = vec![0.0; nf];
        self.mg = if nf > 0 { Some(mg::Mg::build(nf, rowptr, col, val, ci, cj)) } else { None };
        if let Some(m) = self.mg.as_mut() {
            m.alpha = self.mg_alpha;
            m.sweeps = self.mg_sweeps;
        }
    }

    fn build_objects(&mut self) {
        self.obj_faces.clear();
        let (nx, ny) = (self.nx, self.ny);
        for &c in &self.fluid {
            let ci = c as i32;
            let (i, j) = (ci % nx, ci / nx);
            let offs = [(1, 0), (-1, 0), (0, 1), (0, -1)];
            for (d, (di, dj)) in offs.iter().enumerate() {
                let (mut a, mut b) = (i + di, j + dj);
                if self.px {
                    a = a.rem_euclid(nx);
                }
                if self.py {
                    b = b.rem_euclid(ny);
                }
                if a < 0 || a >= nx || b < 0 || b >= ny {
                    continue;
                }
                if self.mask[(b * nx + a) as usize] == 1 {
                    self.obj_faces.push(c * 4 + d as u32);
                }
            }
        }
    }

    // ---- boundary values -------------------------------------------------

    fn fill_fixed(&mut self) {
        let n = self.n;
        let ud = self.u_in * self.drive;
        for &k in &self.fill_fix_u {
            let k = k as usize;
            let (s1, s2) = (self.usrc[k], self.usrc2[k]);
            self.u[k] = if s1 < 0 {
                0.0
            } else if s2 < 0 {
                ud * self.aux[s1 as usize] as f64
            } else {
                0.5 * ud * (self.aux[s1 as usize] as f64 + self.aux[s2 as usize] as f64)
            };
        }
        for &k in &self.fill_fix_v {
            let k = k as usize;
            let (s1, s2) = (self.vsrc[k], self.vsrc2[k]);
            self.v[k] = if s1 < 0 {
                0.0
            } else if s2 < 0 {
                ud * self.aux[n + s1 as usize] as f64
            } else {
                0.5 * ud * (self.aux[n + s1 as usize] as f64 + self.aux[n + s2 as usize] as f64)
            };
        }
    }

    fn fill_copies(&mut self) {
        for _ in 0..2 {
            for &k in &self.fill_cw_u {
                let k = k as usize;
                self.u[k] = self.u[self.usrc[k] as usize];
            }
            for &k in &self.fill_cw_v {
                let k = k as usize;
                self.v[k] = self.v[self.vsrc[k] as usize];
            }
        }
    }

    /// Zero-gradient outflow faces, scaled so the net flux out of the fluid is
    /// zero when no edge has a fixed pressure.
    fn fill_outflow(&mut self) {
        for &k in &self.outz_u {
            let k = k as usize;
            self.u[k] = self.u[self.usrc[k] as usize];
        }
        for &k in &self.outz_v {
            let k = k as usize;
            self.v[k] = self.v[self.vsrc[k] as usize];
        }
        let nz = self.outz_u.len() + self.outz_v.len();
        if self.n_outp > 0 || nz == 0 {
            return;
        }
        let mut net = 0.0;
        for &c in &self.fluid {
            net += self.div(c as usize);
        }
        // Spread the excess outflow over the outflow faces (the sign takes each face outward).
        let corr = net / nz as f64;
        for t in 0..self.outz_u.len() {
            let k = self.outz_u[t] as usize;
            self.u[k] -= self.outz_us[t] * corr;
        }
        for t in 0..self.outz_v.len() {
            let k = self.outz_v[t] as usize;
            self.v[k] -= self.outz_vs[t] * corr;
        }
    }

    fn fill_all(&mut self) {
        self.fill_fixed();
        self.fill_copies();
        self.fill_outflow();
        self.fill_copies();
    }

    #[inline]
    fn div(&self, c: usize) -> f64 {
        let ci = c as i32;
        let (i, j) = (ci % self.nx, ci / self.nx);
        self.u[self.fu(i + 1, j)] - self.u[self.fu(i, j)] + self.v[self.fv(i, j + 1)] - self.v[self.fv(i, j)]
    }

    // ---- momentum ----------------------------------------------------------

    /// Value of u face k read from face r (reflection rules); the flag says whether it is real.
    #[inline]
    fn gu(&self, k: usize, r: f64) -> (f64, bool) {
        match self.ukind[k] {
            F_REFLECT => (-r, false),
            F_MIRROR => (r, false),
            _ => (self.u[k], true),
        }
    }
    #[inline]
    fn gv(&self, k: usize, r: f64) -> (f64, bool) {
        match self.vkind[k] {
            F_REFLECT => (-r, false),
            F_MIRROR => (r, false),
            _ => (self.v[k], true),
        }
    }

    fn compute_nu(&mut self) -> f64 {
        let (nx, n) = (self.nx, self.n);
        let mut numax: f64 = self.nu;
        for c in 0..n {
            let t = self.ctype[c];
            if t == C_SOLID || t == C_SLIP {
                self.nu_eff[c] = self.nu;
                continue;
            }
            let sw = self.aux[2 * n + c] as f64;
            let mut nu = self.nu + self.nu_sponge * sw * sw;
            if t == C_FLUID && self.cs2 > 0.0 {
                let ci = c as i32;
                let (i, j) = (ci % nx, ci / nx);
                let dudx = self.u[self.fu(i + 1, j)] - self.u[self.fu(i, j)];
                let dvdy = self.v[self.fv(i, j + 1)] - self.v[self.fv(i, j)];
                let ucn = 0.5 * (self.u[self.fu(i, j + 1)] + self.u[self.fu(i + 1, j + 1)]);
                let ucs = 0.5 * (self.u[self.fu(i, j - 1)] + self.u[self.fu(i + 1, j - 1)]);
                let vce = 0.5 * (self.v[self.fv(i + 1, j)] + self.v[self.fv(i + 1, j + 1)]);
                let vcw = 0.5 * (self.v[self.fv(i - 1, j)] + self.v[self.fv(i - 1, j + 1)]);
                let sxy = 0.5 * (ucn - ucs) + 0.5 * (vce - vcw);
                let smag = (2.0 * (dudx * dudx + dvdy * dvdy) + sxy * sxy).sqrt();
                nu += self.cs2 * smag;
            }
            self.nu_eff[c] = nu;
            if t == C_FLUID && nu > numax {
                numax = nu;
            }
        }
        numax
    }

    /// Advection and diffusion H on the unknown u faces, written into `out`.
    fn rhs_u(&self, out: &mut Vec<f64>) {
        let ws = (self.w + 1) as usize; // u row stride
        let vs = self.w as usize; // v row stride
        for t in 0..self.unk_u.len() {
            let k = self.unk_u[t] as usize;
            let uc = self.u[k];
            let (ue, oke) = self.gu(k + 1, uc);
            let (uw, okw) = self.gu(k - 1, uc);
            let (uee, okee) = self.gu(k + 2, ue);
            let (uww, okww) = self.gu(k - 2, uw);
            let (un, okn) = self.gu(k + ws, uc);
            let (us, oks) = self.gu(k - ws, uc);
            let (unn, oknn) = self.gu(k + 2 * ws, un);
            let (uss, okss) = self.gu(k - 2 * ws, us);
            // face (i, j) <-> v index of cell column i at the same row: kv = fv(i, j)
            let i = (k % ws) as i32 - HALO;
            let j = (k / ws) as i32 - HALO;
            let kv = self.fv(i, j);
            let vne = self.v[kv + vs];
            let vnw = self.v[kv + vs - 1];
            let vse = self.v[kv];
            let vsw = self.v[kv - 1];
            let ae = 0.5 * (uc + ue);
            let aw = 0.5 * (uw + uc);
            let an = 0.5 * (vnw + vne);
            let as_ = 0.5 * (vsw + vse);
            let fe = ae * tvd(ae, uw, uc, ue, uee, okw && oke, oke && okee);
            let fw = aw * tvd(aw, uww, uw, uc, ue, okww && okw, oke);
            let fnn = an * tvd(an, us, uc, un, unn, oks && okn, okn && oknn);
            let fs = as_ * tvd(as_, uss, us, uc, un, okss && oks, okn);
            let nu = 0.5 * (self.nu_eff[self.unk_ua[t] as usize] + self.nu_eff[self.unk_ub[t] as usize]);
            out[k] = -(fe - fw + fnn - fs) + nu * (ue + uw + un + us - 4.0 * uc);
            let _ = okn;
        }
    }

    fn rhs_v(&self, out: &mut Vec<f64>) {
        let ws = (self.w + 1) as usize;
        let vs = self.w as usize;
        for t in 0..self.unk_v.len() {
            let k = self.unk_v[t] as usize;
            let vc = self.v[k];
            let (vn, okn) = self.gv(k + vs, vc);
            let (vs_, oks) = self.gv(k - vs, vc);
            let (vnn, oknn) = self.gv(k + 2 * vs, vn);
            let (vss, okss) = self.gv(k - 2 * vs, vs_);
            let (ve, oke) = self.gv(k + 1, vc);
            let (vw, okw) = self.gv(k - 1, vc);
            let (vee, okee) = self.gv(k + 2, ve);
            let (vww, okww) = self.gv(k - 2, vw);
            let i = (k % vs) as i32 - HALO;
            let j = (k / vs) as i32 - HALO;
            let ku = self.fu(i, j); // u face at the west side of cell (i, j)
            let uen = self.u[ku + 1];
            let ues = self.u[ku + 1 - ws];
            let uwn = self.u[ku];
            let uws = self.u[ku - ws];
            let an = 0.5 * (vc + vn);
            let as_ = 0.5 * (vs_ + vc);
            let ae = 0.5 * (ues + uen);
            let aw = 0.5 * (uws + uwn);
            let fnn = an * tvd(an, vs_, vc, vn, vnn, oks && okn, okn && oknn);
            let fs = as_ * tvd(as_, vss, vs_, vc, vn, okss && oks, okn);
            let fe = ae * tvd(ae, vw, vc, ve, vee, okw && oke, oke && okee);
            let fw = aw * tvd(aw, vww, vw, vc, ve, okww && okw, oke);
            let nu = 0.5 * (self.nu_eff[self.unk_va[t] as usize] + self.nu_eff[self.unk_vb[t] as usize]);
            out[k] = -(fe - fw + fnn - fs) + nu * (ve + vw + vn + vs_ - 4.0 * vc);
        }
    }

    // ---- pressure ---------------------------------------------------------

    fn apply_a(&self, x: &[f64], y: &mut [f64]) {
        for &c in &self.fluid {
            let c = c as usize;
            let mut acc = self.diag[c] * x[c];
            for k in 0..4 {
                let b = self.nb[4 * c + k];
                if b >= 0 {
                    acc -= x[b as usize];
                }
            }
            y[c] = acc;
        }
    }

    fn apply_precon(&mut self) {
        if self.precond_kind == 1 {
            if let Some(m) = self.mg.as_mut() {
                for (k, &c) in self.fluid.iter().enumerate() {
                    self.rb[k] = self.r[c as usize];
                }
                m.apply(&self.rb, &mut self.zb);
                for (k, &c) in self.fluid.iter().enumerate() {
                    self.z[c as usize] = self.zb[k];
                }
                return;
            }
        }
        let nx = self.nx as usize;
        // forward: L q = r
        for idx in 0..self.fluid.len() {
            let c = self.fluid[idx] as usize;
            let mut t = self.r[c];
            if c >= 1 && c % nx != 0 && self.ctype[c - 1] == C_FLUID {
                t -= self.aplus_i[c - 1] * self.precon[c - 1] * self.q[c - 1];
            }
            if c >= nx && self.ctype[c - nx] == C_FLUID {
                t -= self.aplus_j[c - nx] * self.precon[c - nx] * self.q[c - nx];
            }
            self.q[c] = t * self.precon[c];
        }
        // backward: L^T z = q
        for idx in (0..self.fluid.len()).rev() {
            let c = self.fluid[idx] as usize;
            let mut t = self.q[c];
            if self.aplus_i[c] != 0.0 {
                t -= self.aplus_i[c] * self.precon[c] * self.z[c + 1];
            }
            if self.aplus_j[c] != 0.0 {
                t -= self.aplus_j[c] * self.precon[c] * self.z[c + nx];
            }
            self.z[c] = t * self.precon[c];
        }
    }

    /// Solve A p = rhs (warm start from the current p) on the fluid cells.
    fn pcg(&mut self, tol: f64) -> u32 {
        let fl = self.fluid.len();
        if fl == 0 {
            return 0;
        }
        let mut ap = std::mem::take(&mut self.d);
        self.apply_a(&self.p, &mut ap);
        self.d = ap;
        let mut rmax: f64 = 0.0;
        for idx in 0..fl {
            let c = self.fluid[idx] as usize;
            self.r[c] = self.rhs[c] - self.d[c];
            rmax = rmax.max(self.r[c].abs());
        }
        self.last_res = rmax;
        if rmax <= tol {
            return 0;
        }
        self.apply_precon();
        let mut rho = 0.0;
        for idx in 0..fl {
            let c = self.fluid[idx] as usize;
            self.d[c] = self.z[c];
            rho += self.r[c] * self.z[c];
        }
        let mut it = 0;
        while it < self.max_iter {
            it += 1;
            // q = A d (the q buffer doubles as the preconditioner's scratch, so use rhs-free temp)
            let mut qa = std::mem::take(&mut self.q);
            self.apply_a(&self.d, &mut qa);
            let mut dq = 0.0;
            for idx in 0..fl {
                let c = self.fluid[idx] as usize;
                dq += self.d[c] * qa[c];
            }
            if dq.abs() < 1e-300 {
                self.q = qa;
                break;
            }
            let alpha = rho / dq;
            rmax = 0.0;
            for idx in 0..fl {
                let c = self.fluid[idx] as usize;
                self.p[c] += alpha * self.d[c];
                self.r[c] -= alpha * qa[c];
                rmax = rmax.max(self.r[c].abs());
            }
            self.q = qa;
            self.last_res = rmax;
            if rmax <= tol {
                break;
            }
            self.apply_precon();
            let mut rho_new = 0.0;
            for idx in 0..fl {
                let c = self.fluid[idx] as usize;
                rho_new += self.r[c] * self.z[c];
            }
            let beta = rho_new / rho;
            rho = rho_new;
            for idx in 0..fl {
                let c = self.fluid[idx] as usize;
                self.d[c] = self.z[c] + beta * self.d[c];
            }
        }
        it
    }

    /// Project the face velocities onto divergence-free fields with time step dt.
    fn project(&mut self, dt: f64) {
        let n = self.n;
        // pressure-cell values
        let pk = self.p_kin * self.drive;
        for c in 0..n {
            if self.ctype[c] == C_PRES {
                self.p[c] = pk * self.aux[c] as f64;
            }
        }
        for idx in 0..self.fluid.len() {
            let c = self.fluid[idx] as usize;
            self.rhs[c] = -self.div(c) / dt;
        }
        for t in 0..self.unk_u.len() {
            let (a, b) = (self.unk_ua[t] as usize, self.unk_ub[t] as usize);
            if self.ctype[a] == C_PRES {
                self.rhs[b] += self.p[a];
            } else if self.ctype[b] == C_PRES {
                self.rhs[a] += self.p[b];
            }
        }
        for t in 0..self.unk_v.len() {
            let (a, b) = (self.unk_va[t] as usize, self.unk_vb[t] as usize);
            if self.ctype[a] == C_PRES {
                self.rhs[b] += self.p[a];
            } else if self.ctype[b] == C_PRES {
                self.rhs[a] += self.p[b];
            }
        }
        // residual tolerance: divergence left after the step below tol * U per cell
        let tol = self.tol * self.u_in.max(1e-6) / dt;
        self.last_iters = self.pcg(tol);
        for t in 0..self.unk_u.len() {
            let k = self.unk_u[t] as usize;
            let (a, b) = (self.unk_ua[t] as usize, self.unk_ub[t] as usize);
            self.u[k] -= dt * (self.p[b] - self.p[a]);
        }
        for t in 0..self.unk_v.len() {
            let k = self.unk_v[t] as usize;
            let (a, b) = (self.unk_va[t] as usize, self.unk_vb[t] as usize);
            self.v[k] -= dt * (self.p[b] - self.p[a]);
        }
        self.fill_copies();
    }

    // ---- time step --------------------------------------------------------

    fn step(&mut self, dt_cap: f64) -> f64 {
        let numax = self.compute_nu();
        let mut umax: f64 = 0.0;
        let mut vmax: f64 = 0.0;
        for &k in &self.unk_u {
            umax = umax.max(self.u[k as usize].abs());
        }
        for &k in &self.unk_v {
            vmax = vmax.max(self.v[k as usize].abs());
        }
        let uref = self.u_in * self.drive.max(0.05);
        let mut dt = self.cfl / (umax + vmax).max(uref);
        dt = dt.min(0.1 / numax).min(self.dt_max).min(dt_cap.max(1e-3));
        if self.dt_old > 0.0 {
            dt = dt.min(1.2 * self.dt_old);
        }
        // H^n into hu_new / hv_new (hu / hv hold H^(n-1))
        let mut hu = std::mem::take(&mut self.hu_new);
        let mut hv = std::mem::take(&mut self.hv_new);
        self.rhs_u(&mut hu);
        self.rhs_v(&mut hv);
        let (c1, c0) = if self.first || self.dt_old <= 0.0 {
            (1.0, 0.0)
        } else {
            let r = dt / self.dt_old;
            (1.0 + 0.5 * r, -0.5 * r)
        };
        for &k in &self.unk_u {
            let k = k as usize;
            self.u[k] += dt * (c1 * hu[k] + c0 * self.hu[k]);
        }
        for &k in &self.unk_v {
            let k = k as usize;
            self.v[k] += dt * (c1 * hv[k] + c0 * self.hv[k]);
        }
        self.hu_new = std::mem::replace(&mut self.hu, hu);
        self.hv_new = std::mem::replace(&mut self.hv, hv);
        self.fill_all();
        self.project(dt);
        self.dt_old = dt;
        self.first = false;
        self.add_forces(dt);
        if !(umax + vmax).is_finite() || !self.fluid.iter().all(|&c| self.p[c as usize].is_finite()) {
            return -1.0;
        }
        dt
    }

    fn cell_vel(&self, c: usize) -> (f64, f64) {
        let ci = c as i32;
        let (i, j) = (ci % self.nx, ci / self.nx);
        (
            0.5 * (self.u[self.fu(i, j)] + self.u[self.fu(i + 1, j)]),
            0.5 * (self.v[self.fv(i, j)] + self.v[self.fv(i, j + 1)]),
        )
    }

    fn add_forces(&mut self, dt: f64) {
        let (mut fx, mut fy) = (0.0, 0.0);
        for &e in &self.obj_faces {
            let c = (e / 4) as usize;
            let d = e % 4;
            let p = self.p[c];
            let nu2 = 2.0 * self.nu_eff[c];
            let (uc, vc) = self.cell_vel(c);
            match d {
                0 => {
                    fx += p;
                    fy += nu2 * vc;
                }
                1 => {
                    fx -= p;
                    fy += nu2 * vc;
                }
                2 => {
                    fy += p;
                    fx += nu2 * uc;
                }
                _ => {
                    fy -= p;
                    fx += nu2 * uc;
                }
            }
        }
        self.fx += fx * dt;
        self.fy += fy * dt;
        self.ftime += dt;
    }

    fn reset(&mut self, amp: f64, xb: f64, yb: f64, sig2: f64) {
        for x in self.u.iter_mut() {
            *x = 0.0;
        }
        for x in self.v.iter_mut() {
            *x = 0.0;
        }
        for x in self.hu.iter_mut() {
            *x = 0.0;
        }
        for x in self.hv.iter_mut() {
            *x = 0.0;
        }
        for x in self.p.iter_mut() {
            *x = 0.0;
        }
        if amp != 0.0 {
            for t in 0..self.unk_v.len() {
                let k = self.unk_v[t] as usize;
                let i = (k as i32) % self.w - HALO;
                let j = (k as i32) / self.w - HALO;
                let (dx, dy) = (i as f64 + 0.5 - xb, j as f64 - yb);
                self.v[k] = amp * (-(dx * dx + dy * dy) / sig2).exp();
            }
        }
        self.fill_all();
        let tol = self.tol;
        self.tol = tol * 0.1;
        self.project(1.0);
        self.tol = tol;
        for x in self.p.iter_mut() {
            *x = 0.0;
        }
        self.first = true;
        self.dt_old = 0.0;
        self.fx = 0.0;
        self.fy = 0.0;
        self.ftime = 0.0;
    }

    fn fill_macro(&mut self) {
        let n = self.n;
        for c in 0..n {
            let t = self.ctype[c];
            let (rho, ux, uy) = match t {
                C_SOLID | C_SLIP => (1.0, 0.0, 0.0),
                _ => {
                    let pc = if t == C_FLUID || t == C_PRES {
                        self.p[c]
                    } else if self.inner[c] >= 0 && self.ctype[self.inner[c] as usize] == C_FLUID {
                        self.p[self.inner[c] as usize]
                    } else {
                        0.0
                    };
                    let (a, b) = self.cell_vel(c);
                    (1.0 + 3.0 * pc, a, b)
                }
            };
            self.mac[c] = rho as f32;
            self.mac[n + c] = ux as f32;
            self.mac[2 * n + c] = uy as f32;
        }
    }
}

// ---- exports ---------------------------------------------------------------

#[no_mangle]
pub extern "C" fn init(nx: i32, ny: i32) -> i32 {
    unsafe {
        SOLVER = Some(Box::new(Solver::new(nx, ny)));
    }
    0
}

#[no_mangle]
pub extern "C" fn mask_ptr() -> *mut u32 {
    s().mask.as_mut_ptr()
}

#[no_mangle]
pub extern "C" fn aux_ptr() -> *mut f32 {
    s().aux.as_mut_ptr()
}

#[no_mangle]
pub extern "C" fn mac_ptr() -> *mut f32 {
    s().mac.as_mut_ptr()
}

/// Build the faces, the pressure matrix and its preconditioner from mask and aux.
/// Returns the number of fluid cells.
#[no_mangle]
pub extern "C" fn setup(m0: u32, m1: u32, m2: u32, m3: u32) -> i32 {
    s().setup([m0, m1, m2, m3])
}

#[no_mangle]
pub extern "C" fn set_params(u_in: f64, drive: f64, nu: f64, cs2: f64, p_kin: f64, nu_sponge: f64, cfl: f64, dt_max: f64, tol: f64, max_iter: u32) {
    let sv = s();
    sv.u_in = u_in;
    sv.drive = drive;
    sv.nu = nu;
    sv.cs2 = cs2;
    sv.p_kin = p_kin;
    sv.nu_sponge = nu_sponge;
    sv.cfl = cfl;
    sv.dt_max = dt_max;
    sv.tol = tol;
    sv.max_iter = max_iter.max(1);
}

/// Fluid at rest plus a transverse velocity bump, projected to zero divergence.
#[no_mangle]
pub extern "C" fn reset(amp: f64, xb: f64, yb: f64, sig2: f64) {
    s().reset(amp, xb, yb, sig2)
}

/// One time step of at most dt_cap; returns the step taken, or -1 if the solution diverged.
#[no_mangle]
pub extern "C" fn step(dt_cap: f64) -> f64 {
    s().step(dt_cap)
}

#[no_mangle]
pub extern "C" fn fill_macro() {
    s().fill_macro()
}

/// Time-integrated forces on the objects since the last take_forces: x, y and the time.
#[no_mangle]
pub extern "C" fn force_x() -> f64 {
    s().fx
}
#[no_mangle]
pub extern "C" fn force_y() -> f64 {
    s().fy
}
#[no_mangle]
pub extern "C" fn force_time() -> f64 {
    s().ftime
}
#[no_mangle]
pub extern "C" fn clear_forces() {
    let sv = s();
    sv.fx = 0.0;
    sv.fy = 0.0;
    sv.ftime = 0.0;
}

#[no_mangle]
pub extern "C" fn last_iters() -> u32 {
    s().last_iters
}

#[no_mangle]
pub extern "C" fn last_residual() -> f64 {
    s().last_res
}

/// Pressure preconditioner: 1 aggregation multigrid (default), 0 MIC(0). alpha scales the coarse correction.
#[no_mangle]
pub extern "C" fn set_precond(kind: u32, alpha: f64, sweeps: u32) {
    let sv = s();
    sv.precond_kind = kind;
    sv.mg_alpha = alpha;
    sv.mg_sweeps = sweeps.max(1);
    if let Some(m) = sv.mg.as_mut() {
        m.alpha = alpha;
        m.sweeps = sweeps.max(1);
    }
}

#[no_mangle]
pub extern "C" fn mg_levels() -> u32 {
    s().mg.as_ref().map(|m| m.n_levels() as u32).unwrap_or(0)
}
