//! Incompressible finite volume kernel.
//!
//! Incompressible Navier-Stokes on a staggered (MAC) Cartesian grid with a
//! projection method, in the same lattice units as the lattice Boltzmann
//! kernel (cell size h = 1, the same U and kinematic viscosity nu), so the app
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
//! Layout for large grids:
//!   * the unknown faces are kept as runs of consecutive faces in a row; a run
//!     is "plain" when every face its stencil reads is a stored value, and then
//!     the momentum loop needs no ghost rules, each flux between two faces is
//!     computed once, and the loop runs two faces at a time where WebAssembly
//!     SIMD is built in;
//!   * the fluid cells are kept as spans of consecutive cells in a row, for the
//!     loops over cells;
//!   * the pressure vectors cover all grid cells plus one zero slot that
//!     stands in for a missing neighbour, so the solver loops have no branches;
//!     a cell keeps its links in fixed slots (west, east, south, north), and
//!     stretches of cells with all four direct neighbours take the plain
//!     five-point stencil without reading the links;
//!   * tables needed only while a geometry is set up are freed afterwards.

use crate::lanes::{Vd, WideD};
use crate::mg;
use crate::{Advance, Kernel, P_CFL, P_CS2, P_DRIVE, P_DT_MAX, P_MAX_ITER, P_NU, P_SPONGE_NU_MAX, P_SPONGE_TAU, P_TOL, P_UIN};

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

/// `len` unknown faces k, k + 1, ... in one row. Face k + t has cell b + t on its high
/// side and cell b + t + a_off on its low side. `south`: a plain run whose faces one
/// row below are plain too, so their north fluxes are this run's south fluxes.
#[derive(Clone, Copy)]
struct Run {
    k: u32,
    b: u32,
    a_off: i32,
    len: u32,
    plain: bool,
    south: bool,
}

/// Modified incomplete Cholesky, MIC(0) (Bridson), on the non-wrapping links: preconditioner option 0.
struct Mic {
    aplus_i: Vec<f64>,
    aplus_j: Vec<f64>,
    precon: Vec<f64>,
    t: Vec<f64>,
}

pub struct Fvm {
    nx: i32,
    ny: i32,
    n: usize,
    w: i32, // cells per extended row (nx + 2 HALO)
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
    runs_u: Vec<Run>,
    runs_v: Vec<Run>,
    flux: Vec<f64>, // north fluxes of the row the momentum loop did last, by column
    // filled faces, in order
    fix_u: Vec<(u32, i32, i32)>, // face, velocity cell or -1, second velocity cell or -1
    fix_v: Vec<(u32, i32, i32)>,
    cw_u: Vec<(u32, u32)>, // face, source face
    cw_v: Vec<(u32, u32)>,
    outz_u: Vec<(u32, u32, f64)>, // face, source face, outward sign
    outz_v: Vec<(u32, u32, f64)>,
    n_outp: usize,

    // cells
    ctype: Vec<u8>,
    edge_inner: Vec<(u32, u32)>, // velocity / zero-gradient cell, its inner neighbour
    pres_cells: Vec<u32>,
    pres_links: Vec<(u32, u32)>, // fluid cell, fixed-pressure cell across an unknown face
    n_fluid: usize,
    spans: Vec<(u32, u32)>, // fluid cells: first cell and length of each stretch in a row
    nb: Vec<u32>, // 4 pressure links per cell (cell index, or n for none)
    inner: Vec<(u32, u32)>, // stretches of cells whose links are their four grid neighbours and whose diagonal is 4
    diag: Vec<f64>,
    p: Vec<f64>, // the pressure vectors have n + 1 entries; the last one stays zero
    r: Vec<f64>,
    d: Vec<f64>,
    q: Vec<f64>,
    nu_eff: Vec<f64>,
    mg: Option<mg::Mg>,
    mic: Option<Mic>,
    precond_kind: u32, // 1 aggregation multigrid, 0 MIC(0)
    mg_alpha: f64,
    mg_sweeps: u32,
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
    adv_iters: u32,
}

/// Face value by the TVD rule with the van Leer limiter. a: transporting velocity;
/// lo/hi: values on the two sides; llo/hhi: the next values out, with flags that
/// switch the limiter off when they are ghost reflections.
///
/// With up the upwind value, dn the downwind one and far the value behind up:
///   face = up + phi(r) (dn - up) / 2,   r = (up - far) / (dn - up),   phi(r) = (r + |r|) / (1 + |r|)
/// written with one division: phi(r) (dn - up) = (num |den| + |num| den) / (|den| + |num|).
#[inline(always)]
fn tvd(a: f64, llo: f64, lo: f64, hi: f64, hhi: f64, ok_lo: bool, ok_hi: bool) -> f64 {
    let (up, dn, far, ok) = if a >= 0.0 { (lo, hi, llo, ok_lo) } else { (hi, lo, hhi, ok_hi) };
    let den = dn - up;
    if !ok || den.abs() < 1e-30 {
        return up;
    }
    let num = up - far;
    up + 0.5 * (num * den.abs() + num.abs() * den) / (den.abs() + num.abs())
}

#[inline(always)]
fn real(kind: u8) -> bool {
    kind != F_REFLECT && kind != F_MIRROR
}

fn push_face(runs: &mut Vec<Run>, k: usize, a: i32, b: i32) {
    let (a, b) = (a.max(0), b.max(0));
    let a_off = a - b;
    if let Some(r) = runs.last_mut() {
        if (r.k + r.len) as usize == k && (r.b + r.len) as i32 == b && r.a_off == a_off {
            r.len += 1;
            return;
        }
    }
    runs.push(Run { k: k as u32, b: b as u32, a_off, len: 1, plain: false, south: false });
}

/// The TVD face value on lanes, where every value the stencil reads is a real one:
/// the same arithmetic as `tvd`, with selects in place of its branches.
#[inline(always)]
fn tvd_lanes<V: Vd>(a: V, llo: V, lo: V, hi: V, hhi: V) -> V {
    let zero = V::splat(0.0);
    let up = V::pick_ge(a, zero, lo, hi);
    let dn = V::pick_ge(a, zero, hi, lo);
    let far = V::pick_ge(a, zero, llo, hhi);
    let den = dn - up;
    let num = up - far;
    let (ad, an) = (den.abs(), num.abs());
    let val = up + V::splat(0.5) * (num * ad + an * den) / (ad + an);
    V::pick_lt(ad, V::splat(1e-30), up, val)
}

/// H on faces t0 .. len of a plain u run, V::LANES at a time; returns the first face not
/// done. `fw` carries the flux through the west side from one face to the next, and
/// `fl` the north fluxes by column from one row to the next.
/// Safety: the run and the two faces around it in each direction lie inside u, the
/// v faces and cells around it inside v and nu_eff, and its columns inside fl.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
unsafe fn u_plain<V: Vd>(u: *const f64, v: *const f64, nu_eff: *const f64, out: *mut f64, fl: *mut f64, ws: usize, vs: usize, k0: usize, kv0: usize, b0: usize, south: bool, t0: usize, len: usize, fw: &mut f64) -> usize {
    let (half, four) = (V::splat(0.5), V::splat(4.0));
    let col0 = k0 % ws;
    let mut fe_last = V::splat(*fw);
    let mut t = t0;
    while t + V::LANES <= len {
        let (k, kv, b) = (k0 + t, kv0 + t, b0 + t);
        let uc = V::load(u.add(k));
        let ue = V::load(u.add(k + 1));
        let uw = V::load(u.add(k - 1));
        let uee = V::load(u.add(k + 2));
        let un = V::load(u.add(k + ws));
        let us = V::load(u.add(k - ws));
        let unn = V::load(u.add(k + 2 * ws));
        let ae = half * (uc + ue);
        let an = half * (V::load(v.add(kv + vs - 1)) + V::load(v.add(kv + vs)));
        let fe = ae * tvd_lanes(ae, uw, uc, ue, uee);
        let fnn = an * tvd_lanes(an, us, uc, un, unn);
        let fs = if south {
            V::load(fl.add(col0 + t))
        } else {
            let uss = V::load(u.add(k - 2 * ws));
            let as_ = half * (V::load(v.add(kv - 1)) + V::load(v.add(kv)));
            as_ * tvd_lanes(as_, uss, us, uc, un)
        };
        fnn.store(fl.add(col0 + t));
        let fw = V::carry(fe_last, fe);
        let nu = half * (V::load(nu_eff.add(b - 1)) + V::load(nu_eff.add(b)));
        ((fe - fw + fnn - fs).neg() + nu * (ue + uw + un + us - four * uc)).store(out.add(k));
        fe_last = fe;
        t += V::LANES;
    }
    *fw = fe_last.last();
    t
}

/// The same for a plain v run; `nx` is the cell row stride.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
unsafe fn v_plain<V: Vd>(u: *const f64, v: *const f64, nu_eff: *const f64, out: *mut f64, fl: *mut f64, ws: usize, vs: usize, nx: usize, k0: usize, ku0: usize, b0: usize, south: bool, t0: usize, len: usize, fw: &mut f64) -> usize {
    let (half, four) = (V::splat(0.5), V::splat(4.0));
    let col0 = k0 % vs;
    let mut fe_last = V::splat(*fw);
    let mut t = t0;
    while t + V::LANES <= len {
        let (k, ku, b) = (k0 + t, ku0 + t, b0 + t);
        let vc = V::load(v.add(k));
        let vn = V::load(v.add(k + vs));
        let vs_ = V::load(v.add(k - vs));
        let vnn = V::load(v.add(k + 2 * vs));
        let ve = V::load(v.add(k + 1));
        let vw = V::load(v.add(k - 1));
        let vee = V::load(v.add(k + 2));
        let an = half * (vc + vn);
        let ae = half * (V::load(u.add(ku + 1 - ws)) + V::load(u.add(ku + 1)));
        let fnn = an * tvd_lanes(an, vs_, vc, vn, vnn);
        let fs = if south {
            V::load(fl.add(col0 + t))
        } else {
            let vss = V::load(v.add(k - 2 * vs));
            let as_ = half * (vs_ + vc);
            as_ * tvd_lanes(as_, vss, vs_, vc, vn)
        };
        fnn.store(fl.add(col0 + t));
        let fe = ae * tvd_lanes(ae, vw, vc, ve, vee);
        let fw = V::carry(fe_last, fe);
        let nu = half * (V::load(nu_eff.add(b - nx)) + V::load(nu_eff.add(b)));
        ((fe - fw + fnn - fs).neg() + nu * (ve + vw + vn + vs_ - four * vc)).store(out.add(k));
        fe_last = fe;
        t += V::LANES;
    }
    *fw = fe_last.last();
    t
}

/// Viscosity constants of one step.
#[derive(Clone, Copy)]
struct NuCoef {
    nu: f64,
    sponge: f64,
    cs2: f64,
}

/// Effective viscosity on the fluid cells c0 .. end of one row, V::LANES at a time;
/// returns the first cell not done and keeps the largest value in `top`. The u faces
/// of cell c start at c + du and its v faces at c + dv.
/// Safety: the cells lie inside sw and out, and their faces, with one more on every
/// side, inside u and v.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
unsafe fn nu_span<V: Vd>(u: *const f64, v: *const f64, sw: *const f32, out: *mut f64, du: usize, dv: usize, ws: usize, w: usize, c0: usize, end: usize, k: &NuCoef, top: &mut V) -> usize {
    let (half, two) = (V::splat(0.5), V::splat(2.0));
    let mut c = c0;
    while c + V::LANES <= end {
        let s = V::load_f32(sw.add(c));
        let mut nu = V::splat(k.nu) + V::splat(k.sponge) * s * s;
        if k.cs2 > 0.0 {
            let (ku, kv) = (c + du, c + dv);
            let dudx = V::load(u.add(ku + 1)) - V::load(u.add(ku));
            let dvdy = V::load(v.add(kv + w)) - V::load(v.add(kv));
            let ucn = half * (V::load(u.add(ku + ws)) + V::load(u.add(ku + 1 + ws)));
            let ucs = half * (V::load(u.add(ku - ws)) + V::load(u.add(ku + 1 - ws)));
            let vce = half * (V::load(v.add(kv + 1)) + V::load(v.add(kv + 1 + w)));
            let vcw = half * (V::load(v.add(kv - 1)) + V::load(v.add(kv - 1 + w)));
            let sxy = half * (ucn - ucs) + half * (vce - vcw);
            let sm = (two * (dudx * dudx + dvdy * dvdy) + sxy * sxy).sqrt();
            nu = nu + V::splat(k.cs2) * sm;
        }
        *top = top.max_of(nu);
        nu.store(out.add(c));
        c += V::LANES;
    }
    c
}

/// Minus the divergence over dt on the fluid cells c0 .. end of one row.
/// Safety: as for `nu_span`.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
unsafe fn div_span<V: Vd>(u: *const f64, v: *const f64, out: *mut f64, du: usize, dv: usize, w: usize, c0: usize, end: usize, dt: f64) -> usize {
    let dtv = V::splat(dt);
    let mut c = c0;
    while c + V::LANES <= end {
        let (ku, kv) = (c + du, c + dv);
        let div = V::load(u.add(ku + 1)) - V::load(u.add(ku)) + V::load(v.add(kv + w)) - V::load(v.add(kv));
        (div.neg() / dtv).store(out.add(c));
        c += V::LANES;
    }
    c
}

/// The largest |x|; a NaN is passed over.
fn max_abs(x: &[f64], start: f64) -> f64 {
    let mut i = 0;
    let mut top = WideD::splat(start);
    while i + WideD::LANES <= x.len() {
        // in range by the loop condition
        top = top.max_of(unsafe { WideD::load(x.as_ptr().add(i)) }.abs());
        i += WideD::LANES;
    }
    let mut m = top.hmax();
    for &a in &x[i..] {
        m = m.max(a.abs());
    }
    m
}

/// Split runs where the plain flag changes, and plain runs where the faces one row
/// below (`stride` faces back) start or stop being plain too.
fn split_runs(raw: &[Run], std_off: i32, stride: usize, n_faces: usize, plain: &dyn Fn(usize) -> bool) -> Vec<Run> {
    let mut is_plain = vec![false; n_faces];
    // the fluxes pass from row to row only if the runs come in face order
    let mut ordered = true;
    let mut end = 0u32;
    for r in raw {
        ordered &= r.k >= end;
        end = r.k + r.len;
        if r.a_off == std_off {
            for k in r.k as usize..(r.k + r.len) as usize {
                is_plain[k] = plain(k);
            }
        }
    }
    let class = |k: usize| -> u8 {
        if !is_plain[k] {
            0
        } else if ordered && k >= stride && is_plain[k - stride] {
            2
        } else {
            1
        }
    };
    let mut out: Vec<Run> = Vec::with_capacity(raw.len());
    for r in raw {
        let mut t0 = 0u32;
        while t0 < r.len {
            let cl = class((r.k + t0) as usize);
            let mut t1 = t0 + 1;
            while t1 < r.len && class((r.k + t1) as usize) == cl {
                t1 += 1;
            }
            out.push(Run { k: r.k + t0, b: r.b + t0, a_off: r.a_off, len: t1 - t0, plain: cl > 0, south: cl == 2 });
            t0 = t1;
        }
    }
    out.shrink_to_fit();
    out
}

/// A x on the inner cells c0 .. end, whose four links are the grid neighbours and whose
/// diagonal is 4, V::LANES at a time: y = A x, and x . y is added to `dot` cell by cell.
/// Returns the first cell not done.
/// Safety: cells c0 - nx .. end + nx lie inside x, and c0 .. end inside y.
#[inline(always)]
unsafe fn a_inner<V: Vd>(x: *const f64, y: *mut f64, nx: usize, c0: usize, end: usize, dot: &mut f64) -> usize {
    let four = V::splat(4.0);
    let mut c = c0;
    while c + V::LANES <= end {
        let xc = V::load(x.add(c));
        let acc = four * xc - V::load(x.add(c - 1)) - V::load(x.add(c + 1)) - V::load(x.add(c - nx)) - V::load(x.add(c + nx));
        acc.store(y.add(c));
        *dot = (xc * acc).add_to(*dot);
        c += V::LANES;
    }
    c
}

/// r -= A x on the inner cells c0 .. end; keeps the largest |r| in `top`.
/// Safety: as for `a_inner`, with r in place of y.
#[inline(always)]
unsafe fn r_inner<V: Vd>(x: *const f64, r: *mut f64, nx: usize, c0: usize, end: usize, top: &mut V) -> usize {
    let four = V::splat(4.0);
    let mut c = c0;
    while c + V::LANES <= end {
        let acc = four * V::load(x.add(c)) - V::load(x.add(c - 1)) - V::load(x.add(c + 1)) - V::load(x.add(c - nx)) - V::load(x.add(c + nx));
        let v = V::load(r.add(c)) - acc;
        v.store(r.add(c));
        *top = top.max_of(v.abs());
        c += V::LANES;
    }
    c
}

/// The cells from the last inner stretch to the next one, then that stretch: `f` gets
/// each stretch of `inner` in turn with the first cell before it that is not done.
/// Every stretch is checked to lie at least one row inside the grid.
#[inline(always)]
fn stretches(n: usize, nx: usize, inner: &[(u32, u32)], mut f: impl FnMut(usize, usize, usize)) {
    let mut c = 0;
    for &(s, len) in inner {
        let (s, e) = (s as usize, (s + len) as usize);
        assert!(c <= s && s >= nx && e + nx <= n);
        f(c, s, e);
        c = e;
    }
    f(c, n, n);
}

/// y = A x on all cells (y = 0 off the fluid); returns x . y.
/// Links are cell indices or n, the zero slot.
#[inline(never)]
fn apply_a(n: usize, nx: usize, nb: &[u32], diag: &[f64], inner: &[(u32, u32)], x: &[f64], y: &mut [f64]) -> f64 {
    let (nb, diag, x, y) = (&nb[..4 * n], &diag[..n], &x[..n + 1], &mut y[..n]);
    let mut dot = 0.0;
    stretches(n, nx, inner, |from, s, e| {
        // the links are <= n by construction (build_pressure); the inner cells are in range by `stretches`
        unsafe {
            for c in from..s {
                let xc = *x.get_unchecked(c);
                let mut acc = *diag.get_unchecked(c) * xc;
                acc -= *x.get_unchecked(*nb.get_unchecked(4 * c) as usize);
                acc -= *x.get_unchecked(*nb.get_unchecked(4 * c + 1) as usize);
                acc -= *x.get_unchecked(*nb.get_unchecked(4 * c + 2) as usize);
                acc -= *x.get_unchecked(*nb.get_unchecked(4 * c + 3) as usize);
                *y.get_unchecked_mut(c) = acc;
                dot += xc * acc;
            }
            let done = a_inner::<WideD>(x.as_ptr(), y.as_mut_ptr(), nx, s, e, &mut dot);
            a_inner::<f64>(x.as_ptr(), y.as_mut_ptr(), nx, done, e, &mut dot);
        }
    });
    dot
}

/// r -= A x on all cells; returns the largest |r|.
#[inline(never)]
fn residual(n: usize, nx: usize, nb: &[u32], diag: &[f64], inner: &[(u32, u32)], x: &[f64], r: &mut [f64]) -> f64 {
    let (nb, diag, x, r) = (&nb[..4 * n], &diag[..n], &x[..n + 1], &mut r[..n]);
    let mut rmax: f64 = 0.0;
    let mut wide = WideD::splat(0.0);
    stretches(n, nx, inner, |from, s, e| {
        // the links are <= n by construction (build_pressure); the inner cells are in range by `stretches`
        unsafe {
            for c in from..s {
                let mut acc = *diag.get_unchecked(c) * *x.get_unchecked(c);
                acc -= *x.get_unchecked(*nb.get_unchecked(4 * c) as usize);
                acc -= *x.get_unchecked(*nb.get_unchecked(4 * c + 1) as usize);
                acc -= *x.get_unchecked(*nb.get_unchecked(4 * c + 2) as usize);
                acc -= *x.get_unchecked(*nb.get_unchecked(4 * c + 3) as usize);
                let v = *r.get_unchecked(c) - acc;
                *r.get_unchecked_mut(c) = v;
                rmax = rmax.max(v.abs());
            }
            let done = r_inner::<WideD>(x.as_ptr(), r.as_mut_ptr(), nx, s, e, &mut wide);
            r_inner::<f64>(x.as_ptr(), r.as_mut_ptr(), nx, done, e, &mut rmax);
        }
    });
    rmax.max_of(wide.hmax())
}

impl Fvm {
    pub fn new(nx: i32, ny: i32) -> Fvm {
        let n = (nx * ny) as usize;
        let w = nx + 2 * HALO;
        let hh = ny + 2 * HALO;
        let nuf = ((w + 1) * hh) as usize;
        let nvf = (w * (hh + 1)) as usize;
        Fvm {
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
            runs_u: Vec::new(),
            runs_v: Vec::new(),
            flux: vec![0.0; (w + 1) as usize],
            fix_u: Vec::new(),
            fix_v: Vec::new(),
            cw_u: Vec::new(),
            cw_v: Vec::new(),
            outz_u: Vec::new(),
            outz_v: Vec::new(),
            n_outp: 0,
            ctype: vec![C_SOLID; n],
            edge_inner: Vec::new(),
            pres_cells: Vec::new(),
            pres_links: Vec::new(),
            n_fluid: 0,
            spans: Vec::new(),
            nb: vec![n as u32; 4 * n],
            inner: Vec::new(),
            diag: vec![0.0; n],
            p: vec![0.0; n + 1],
            r: vec![0.0; n + 1],
            d: vec![0.0; n + 1],
            q: vec![0.0; n + 1],
            nu_eff: vec![0.0; n],
            mg: None,
            mic: None,
            precond_kind: 1,
            mg_alpha: 1.8,
            mg_sweeps: 1,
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
            adv_iters: 0,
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
    /// Returns (kind, src, src2).
    fn classify(&self, a: (u8, i32), b: (u8, i32), at: (i32, i32), is_u: bool) -> (u8, i32, i32) {
        let (ta, ca) = a;
        let (tb, cb) = b;
        let fa = ta == C_FLUID;
        let fb = tb == C_FLUID;
        // the face of the same kind shifted by a cell offset
        let shifted = |off: (i32, i32)| -> i32 {
            let (i, j) = (at.0 + off.0, at.1 + off.1);
            if is_u {
                if self.in_u(i, j) {
                    self.fu(i, j) as i32
                } else {
                    -1
                }
            } else if self.in_v(i, j) {
                self.fv(i, j) as i32
            } else {
                -1
            }
        };
        if fa && fb {
            return (F_INT, -1, -1);
        }
        if fa || fb {
            let (to, co) = if fa { (tb, cb) } else { (ta, ca) };
            return match to {
                C_PRES => (F_OUTP, -1, -1),
                C_ZERO => (F_OUTZ, shifted(self.inner_off(co)), -1),
                C_VEL => (F_FIX, co, -1),
                _ => (F_FIX, -1, -1),
            };
        }
        // ghost face: no fluid on either side
        if ta == C_VEL || tb == C_VEL {
            let s1 = if ta == C_VEL { ca } else { cb };
            let s2 = if tb == C_VEL { cb } else { ca };
            return (F_BCV, s1, s2);
        }
        for (t, c) in [(ta, ca), (tb, cb)] {
            if t == C_PRES || t == C_ZERO {
                return (F_COPY, shifted(self.inner_off(c)), -1);
            }
        }
        if ta == C_SLIP || tb == C_SLIP {
            return (F_MIRROR, -1, -1);
        }
        (F_REFLECT, -1, -1)
    }

    fn setup(&mut self, m: [u32; 4]) -> i32 {
        let (nx, ny, n) = (self.nx, self.ny, self.n);
        self.modes = m;
        self.px = m[0] == 2 || m[1] == 2;
        self.py = m[2] == 2 || m[3] == 2;
        self.edge_inner.clear();
        self.pres_cells.clear();
        self.n_fluid = 0;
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
            if t == C_FLUID {
                self.n_fluid += 1;
            }
            if t == C_PRES {
                self.pres_cells.push(c as u32);
            }
        }
        self.spans.clear();
        for c in 0..n {
            if self.ctype[c] != C_FLUID {
                continue;
            }
            match self.spans.last_mut() {
                Some(s) if (s.0 + s.1) as usize == c && c % nx as usize != 0 => s.1 += 1,
                _ => self.spans.push((c as u32, 1)),
            }
        }
        self.spans.shrink_to_fit();
        for c in 0..n {
            let t = self.ctype[c];
            if t == C_VEL || t == C_ZERO {
                let (di, dj) = self.inner_off(c as i32);
                let (i, j) = ((c as i32) % nx + di, (c as i32) / nx + dj);
                let (_, ci) = self.cell(i, j);
                if ci >= 0 {
                    self.edge_inner.push((c as u32, ci as u32));
                }
            }
        }

        // Face tables. The source faces are needed only while the lists are built.
        let nuf = self.u.len();
        let nvf = self.v.len();
        for k in 0..nuf {
            self.ukind[k] = F_REFLECT;
        }
        for k in 0..nvf {
            self.vkind[k] = F_REFLECT;
        }
        let mut usrc = vec![-1i32; nuf];
        let mut usrc2 = vec![-1i32; nuf];
        let mut vsrc = vec![-1i32; nvf];
        let mut vsrc2 = vec![-1i32; nvf];
        let mut raw_u: Vec<Run> = Vec::new();
        let mut raw_v: Vec<Run> = Vec::new();
        let mut fix_u: Vec<u32> = Vec::new();
        let mut fix_v: Vec<u32> = Vec::new();
        let mut cw_u: Vec<u32> = Vec::new();
        let mut cw_v: Vec<u32> = Vec::new();
        let mut oz_u: Vec<u32> = Vec::new();
        let mut oz_v: Vec<u32> = Vec::new();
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
                    usrc[k] = self.fu(wi, wj) as i32;
                    continue;
                }
                let a = self.cell(i - 1, j);
                let b = self.cell(i, j);
                let (kind, s1, s2) = self.classify(a, b, (i, j), true);
                self.ukind[k] = kind;
                usrc[k] = s1;
                usrc2[k] = s2;
                match kind {
                    F_INT | F_OUTP => {
                        if kind == F_OUTP {
                            self.n_outp += 1;
                        }
                        push_face(&mut raw_u, k, a.1, b.1);
                    }
                    F_OUTZ => oz_u.push(k as u32),
                    F_FIX | F_BCV => fix_u.push(k as u32),
                    F_COPY => cw_u.push(k as u32),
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
                    vsrc[k] = self.fv(wi, wj) as i32;
                    continue;
                }
                let a = self.cell(i, j - 1);
                let b = self.cell(i, j);
                let (kind, s1, s2) = self.classify(a, b, (i, j), false);
                self.vkind[k] = kind;
                vsrc[k] = s1;
                vsrc2[k] = s2;
                match kind {
                    F_INT | F_OUTP => {
                        if kind == F_OUTP {
                            self.n_outp += 1;
                        }
                        push_face(&mut raw_v, k, a.1, b.1);
                    }
                    F_OUTZ => oz_v.push(k as u32),
                    F_FIX | F_BCV => fix_v.push(k as u32),
                    F_COPY => cw_v.push(k as u32),
                    _ => {}
                }
            }
        }
        // Wrapped faces copy their source; a wrapped ghost reflection stays a reflection.
        for k in 0..nuf {
            if self.ukind[k] == F_WRAP {
                let sk = self.ukind[usrc[k] as usize];
                if sk == F_REFLECT || sk == F_MIRROR {
                    self.ukind[k] = sk;
                } else {
                    cw_u.push(k as u32);
                }
            }
        }
        for k in 0..nvf {
            if self.vkind[k] == F_WRAP {
                let sk = self.vkind[vsrc[k] as usize];
                if sk == F_REFLECT || sk == F_MIRROR {
                    self.vkind[k] = sk;
                } else {
                    cw_v.push(k as u32);
                }
            }
        }
        // A copy whose source lies off the grid reads as a reflection.
        for k in 0..nuf {
            if (self.ukind[k] == F_COPY || self.ukind[k] == F_OUTZ) && usrc[k] < 0 {
                self.ukind[k] = if self.ukind[k] == F_OUTZ { F_FIX } else { F_REFLECT };
            }
        }
        for k in 0..nvf {
            if (self.vkind[k] == F_COPY || self.vkind[k] == F_OUTZ) && vsrc[k] < 0 {
                self.vkind[k] = if self.vkind[k] == F_OUTZ { F_FIX } else { F_REFLECT };
            }
        }

        // The lists the time step reads.
        self.fix_u = fix_u.iter().map(|&k| (k, usrc[k as usize], usrc2[k as usize])).collect();
        self.fix_v = fix_v.iter().map(|&k| (k, vsrc[k as usize], vsrc2[k as usize])).collect();
        self.cw_u = cw_u.iter().filter(|&&k| usrc[k as usize] >= 0 && real(self.ukind[k as usize])).map(|&k| (k, usrc[k as usize] as u32)).collect();
        self.cw_v = cw_v.iter().filter(|&&k| vsrc[k as usize] >= 0 && real(self.vkind[k as usize])).map(|&k| (k, vsrc[k as usize] as u32)).collect();
        let w = self.w;
        self.outz_u = oz_u
            .iter()
            .filter(|&&k| self.ukind[k as usize] == F_OUTZ)
            .map(|&k| {
                let (i, j) = ((k as i32) % (w + 1) - HALO, (k as i32) / (w + 1) - HALO);
                let (ta, _) = self.cell(i - 1, j);
                (k, usrc[k as usize] as u32, if ta == C_FLUID { 1.0 } else { -1.0 })
            })
            .collect();
        self.outz_v = oz_v
            .iter()
            .filter(|&&k| self.vkind[k as usize] == F_OUTZ)
            .map(|&k| {
                let (i, j) = ((k as i32) % w - HALO, (k as i32) / w - HALO);
                let (ta, _) = self.cell(i, j - 1);
                (k, vsrc[k as usize] as u32, if ta == C_FLUID { 1.0 } else { -1.0 })
            })
            .collect();
        drop((usrc, usrc2, vsrc, vsrc2));

        let (ws, vs) = ((w + 1) as usize, w as usize);
        {
            let kind = &self.ukind;
            self.runs_u = split_runs(&raw_u, -1, ws, nuf, &|k| {
                real(kind[k + 1]) && real(kind[k - 1]) && real(kind[k + 2]) && real(kind[k - 2]) && real(kind[k + ws]) && real(kind[k - ws]) && real(kind[k + 2 * ws]) && real(kind[k - 2 * ws])
            });
        }
        {
            let kind = &self.vkind;
            self.runs_v = split_runs(&raw_v, -nx, vs, nvf, &|k| {
                real(kind[k + 1]) && real(kind[k - 1]) && real(kind[k + 2]) && real(kind[k - 2]) && real(kind[k + vs]) && real(kind[k - vs]) && real(kind[k + 2 * vs]) && real(kind[k - 2 * vs])
            });
        }
        drop((raw_u, raw_v));

        self.build_pressure();
        self.build_objects();
        self.n_fluid as i32
    }

    fn build_pressure(&mut self) {
        let (nx, n) = (self.nx as usize, self.n);
        for x in self.nb.iter_mut() {
            *x = n as u32;
        }
        for x in self.diag.iter_mut() {
            *x = 0.0;
        }
        self.pres_links.clear();
        let mut dirichlet = vec![false; n];
        {
            let (nb, diag, ctype, links) = (&mut self.nb, &mut self.diag, &self.ctype, &mut self.pres_links);
            // The link of cell a to cell b goes into the slot of its direction (0 west,
            // 1 east, 2 south, 3 north), or into a free one if that slot is taken.
            fn link(nb: &mut [u32], diag: &mut [f64], n: usize, a: usize, slot: usize, b: usize) {
                let k = if nb[4 * a + slot] as usize == n { Some(slot) } else { (0..4).find(|&k| nb[4 * a + k] as usize == n) };
                if let Some(k) = k {
                    nb[4 * a + k] = b as u32;
                }
                diag[a] += 1.0;
            }
            let n_u = self.runs_u.len();
            for (ri, run) in self.runs_u.iter().chain(self.runs_v.iter()).enumerate() {
                let (lo, hi) = if ri < n_u { (0, 1) } else { (2, 3) };
                for t in 0..run.len {
                    let b = (run.b + t) as usize;
                    let a = (b as i32 + run.a_off) as usize;
                    let fa = ctype[a] == C_FLUID;
                    let fb = ctype[b] == C_FLUID;
                    if fa && fb {
                        link(nb, diag, n, a, hi, b);
                        link(nb, diag, n, b, lo, a);
                    } else if fa {
                        diag[a] += 1.0;
                        dirichlet[a] = true;
                        links.push((a as u32, b as u32));
                    } else if fb {
                        diag[b] += 1.0;
                        dirichlet[b] = true;
                        links.push((b as u32, a as u32));
                    }
                }
            }
        }
        // Each connected fluid region without a fixed pressure gets one pinned cell.
        let mut seen = vec![false; n];
        let mut stack: Vec<usize> = Vec::new();
        for c0 in 0..n {
            if self.ctype[c0] != C_FLUID || seen[c0] {
                continue;
            }
            seen[c0] = true;
            stack.push(c0);
            let mut has_d = false;
            while let Some(c) = stack.pop() {
                has_d |= dirichlet[c];
                for k in 0..4 {
                    let b = self.nb[4 * c + k] as usize;
                    if b < n && !seen[b] {
                        seen[b] = true;
                        stack.push(b);
                    }
                }
            }
            if !has_d {
                self.diag[c0] += 1.0;
            }
        }
        drop((seen, stack, dirichlet));
        self.inner.clear();
        for c in nx..n.saturating_sub(nx) {
            let l = &self.nb[4 * c..4 * c + 4];
            if self.diag[c] != 4.0 || l[0] as usize != c - 1 || l[1] as usize != c + 1 || l[2] as usize != c - nx || l[3] as usize != c + nx {
                continue;
            }
            match self.inner.last_mut() {
                Some(s) if (s.0 + s.1) as usize == c => s.1 += 1,
                _ => self.inner.push((c as u32, 1)),
            }
        }
        self.inner.shrink_to_fit();
        self.mic = None;
        self.mg = None; // free the old hierarchy before the new one is built
        self.mg = mg::Mg::build(nx, n, &self.nb, &self.diag);
        if let Some(m) = self.mg.as_mut() {
            m.alpha = self.mg_alpha as f32;
            m.sweeps = self.mg_sweeps;
        }
        if self.precond_kind == 0 {
            self.build_mic();
        }
    }

    fn build_mic(&mut self) {
        let (nx, n) = (self.nx as usize, self.n);
        let mut m = Mic { aplus_i: vec![0.0; n], aplus_j: vec![0.0; n], precon: vec![0.0; n], t: vec![0.0; n] };
        for c in 0..n {
            if self.ctype[c] != C_FLUID {
                continue;
            }
            for k in 0..4 {
                let b = self.nb[4 * c + k] as usize;
                if b >= n {
                    continue;
                }
                if b == c + 1 && c % nx != nx - 1 {
                    m.aplus_i[c] = -1.0;
                }
                if b == c + nx {
                    m.aplus_j[c] = -1.0;
                }
            }
        }
        let tau = 0.97;
        let sigma = 0.25;
        for c in 0..n {
            if self.ctype[c] != C_FLUID {
                continue;
            }
            let mut e = self.diag[c];
            if c >= 1 && c % nx != 0 && self.ctype[c - 1] == C_FLUID {
                let a = m.aplus_i[c - 1] * m.precon[c - 1];
                e -= a * a + tau * m.aplus_i[c - 1] * m.aplus_j[c - 1] * m.precon[c - 1] * m.precon[c - 1];
            }
            if c >= nx && self.ctype[c - nx] == C_FLUID {
                let a = m.aplus_j[c - nx] * m.precon[c - nx];
                e -= a * a + tau * m.aplus_j[c - nx] * m.aplus_i[c - nx] * m.precon[c - nx] * m.precon[c - nx];
            }
            if e < sigma * self.diag[c] {
                e = self.diag[c];
            }
            m.precon[c] = 1.0 / e.sqrt();
        }
        self.mic = Some(m);
    }

    fn build_objects(&mut self) {
        self.obj_faces.clear();
        let (nx, ny) = (self.nx, self.ny);
        for c in 0..self.n {
            if self.ctype[c] != C_FLUID {
                continue;
            }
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
                    self.obj_faces.push(c as u32 * 4 + d as u32);
                }
            }
        }
    }

    // ---- boundary values -------------------------------------------------

    fn fill_fixed(&mut self) {
        let n = self.n;
        let ud = self.u_in * self.drive;
        for &(k, s1, s2) in &self.fix_u {
            self.u[k as usize] = if s1 < 0 {
                0.0
            } else if s2 < 0 {
                ud * self.aux[s1 as usize] as f64
            } else {
                0.5 * ud * (self.aux[s1 as usize] as f64 + self.aux[s2 as usize] as f64)
            };
        }
        for &(k, s1, s2) in &self.fix_v {
            self.v[k as usize] = if s1 < 0 {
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
            for &(k, s) in &self.cw_u {
                self.u[k as usize] = self.u[s as usize];
            }
            for &(k, s) in &self.cw_v {
                self.v[k as usize] = self.v[s as usize];
            }
        }
    }

    /// Sum of the divergence over the fluid cells.
    fn net_divergence(&self) -> f64 {
        let (nx, ny, w) = (self.nx as usize, self.ny as usize, self.w as usize);
        let h = HALO as usize;
        let mut net = 0.0;
        for j in 0..ny {
            let (ku, kv, row) = ((j + h) * (w + 1) + h, (j + h) * w + h, j * nx);
            for i in 0..nx {
                if self.ctype[row + i] == C_FLUID {
                    net += self.u[ku + i + 1] - self.u[ku + i] + self.v[kv + i + w] - self.v[kv + i];
                }
            }
        }
        net
    }

    /// Zero-gradient outflow faces, scaled so the net flux out of the fluid is
    /// zero when no edge has a fixed pressure.
    fn fill_outflow(&mut self) {
        for &(k, s, _) in &self.outz_u {
            self.u[k as usize] = self.u[s as usize];
        }
        for &(k, s, _) in &self.outz_v {
            self.v[k as usize] = self.v[s as usize];
        }
        let nz = self.outz_u.len() + self.outz_v.len();
        if self.n_outp > 0 || nz == 0 {
            return;
        }
        // Spread the excess outflow over the outflow faces (the sign takes each face outward).
        let corr = self.net_divergence() / nz as f64;
        for &(k, _, sg) in &self.outz_u {
            self.u[k as usize] -= sg * corr;
        }
        for &(k, _, sg) in &self.outz_v {
            self.v[k as usize] -= sg * corr;
        }
    }

    fn fill_all(&mut self) {
        self.fill_fixed();
        self.fill_copies();
        self.fill_outflow();
        self.fill_copies();
    }

    // ---- momentum ----------------------------------------------------------

    /// Value of u face k read from face r (reflection rules); the flag says whether it is real.
    #[inline(always)]
    fn gu(&self, k: usize, r: f64) -> (f64, bool) {
        match self.ukind[k] {
            F_REFLECT => (-r, false),
            F_MIRROR => (r, false),
            _ => (self.u[k], true),
        }
    }
    #[inline(always)]
    fn gv(&self, k: usize, r: f64) -> (f64, bool) {
        match self.vkind[k] {
            F_REFLECT => (-r, false),
            F_MIRROR => (r, false),
            _ => (self.v[k], true),
        }
    }

    /// Offsets from a cell of row j to its west u face and its south v face.
    #[inline(always)]
    fn face_offsets(&self, j: usize) -> (usize, usize) {
        let (nx, w, h) = (self.nx as usize, self.w as usize, HALO as usize);
        ((j + h) * (w + 1) + h - j * nx, (j + h) * w + h - j * nx)
    }

    /// The spans are fluid cells of the grid, whose faces and the faces around them are stored.
    fn check_spans(&self) {
        let (n, w, rows) = (self.n, self.w as usize, (self.ny + 2 * HALO) as usize);
        let inside = self.spans.iter().all(|&(s, len)| (s as usize) < n && (s + len) as usize <= n);
        assert!(inside && HALO >= 1 && self.u.len() == (w + 1) * rows && self.v.len() == w * (rows + 1) && self.aux.len() == 3 * n && self.nu_eff.len() == n && self.r.len() > n);
    }

    /// Effective viscosity of every cell; returns the largest one in the fluid.
    #[inline(never)]
    fn compute_nu(&mut self) -> f64 {
        let (nx, n, w) = (self.nx as usize, self.n, self.w as usize);
        let k = NuCoef { nu: self.nu, sponge: self.nu_sponge, cs2: self.cs2 };
        self.check_spans();
        // cells outside the fluid: no eddy viscosity
        let mut c = 0;
        for &(s, len) in self.spans.iter().chain(core::iter::once(&(n as u32, 0))) {
            for g in c..s as usize {
                let t = self.ctype[g];
                self.nu_eff[g] = if t == C_SOLID || t == C_SLIP {
                    k.nu
                } else {
                    let sw = self.aux[2 * n + g] as f64;
                    k.nu + k.sponge * sw * sw
                };
            }
            c = (s + len) as usize;
        }
        let (u, v, sw, out) = (self.u.as_ptr(), self.v.as_ptr(), self.aux[2 * n..].as_ptr(), self.nu_eff.as_mut_ptr());
        let mut wide = WideD::splat(k.nu);
        let mut numax = k.nu;
        for &(s, len) in &self.spans {
            let (c0, end) = (s as usize, (s + len) as usize);
            let (du, dv) = self.face_offsets(c0 / nx);
            // in range by check_spans
            unsafe {
                let done = nu_span::<WideD>(u, v, sw, out, du, dv, w + 1, w, c0, end, &k, &mut wide);
                nu_span::<f64>(u, v, sw, out, du, dv, w + 1, w, done, end, &k, &mut numax);
            }
        }
        numax.max_of(wide.hmax())
    }

    /// Advection and diffusion H on the unknown u faces, written into `out`.
    #[inline(never)]
    fn rhs_u(&self, out: &mut [f64], flux: &mut [f64]) {
        let ws = (self.w + 1) as usize; // u row stride
        let vs = self.w as usize; // v row stride
        let (u, v, nu_eff) = (&self.u[..], &self.v[..], &self.nu_eff[..]);
        for run in &self.runs_u {
            let (k0, b0, len) = (run.k as usize, run.b as usize, run.len as usize);
            // face (i, j) <-> v index of cell column i at the same row
            let kv0 = (k0 / ws) * vs + (k0 % ws);
            if run.plain {
                // every face the stencil reads is a stored value; the flux through the
                // west side of a face is the flux through the east side of the one before
                let aw = 0.5 * (u[k0 - 1] + u[k0]);
                let mut fw = aw * tvd(aw, u[k0 - 2], u[k0 - 1], u[k0], u[k0 + 1], true, true);
                assert!(k0 >= 2 * ws && k0 + len + 2 * ws <= u.len() && kv0 >= 1 && kv0 + len + vs <= v.len() && b0 >= 1 && b0 + len <= nu_eff.len() && out.len() >= k0 + len && k0 % ws + len <= flux.len());
                // in range by the check above
                unsafe {
                    let (pu, pv, pn, po, pf) = (u.as_ptr(), v.as_ptr(), nu_eff.as_ptr(), out.as_mut_ptr(), flux.as_mut_ptr());
                    let done = u_plain::<WideD>(pu, pv, pn, po, pf, ws, vs, k0, kv0, b0, run.south, 0, len, &mut fw);
                    u_plain::<f64>(pu, pv, pn, po, pf, ws, vs, k0, kv0, b0, run.south, done, len, &mut fw);
                }
                continue;
            }
            for t in 0..len {
                let (k, kv, b) = (k0 + t, kv0 + t, b0 + t);
                let a = (b as i32 + run.a_off) as usize;
                let uc = u[k];
                let (ue, oke) = self.gu(k + 1, uc);
                let (uw, okw) = self.gu(k - 1, uc);
                let (uee, okee) = self.gu(k + 2, ue);
                let (uww, okww) = self.gu(k - 2, uw);
                let (un, okn) = self.gu(k + ws, uc);
                let (us, oks) = self.gu(k - ws, uc);
                let (unn, oknn) = self.gu(k + 2 * ws, un);
                let (uss, okss) = self.gu(k - 2 * ws, us);
                let vne = v[kv + vs];
                let vnw = v[kv + vs - 1];
                let vse = v[kv];
                let vsw = v[kv - 1];
                let ae = 0.5 * (uc + ue);
                let aw = 0.5 * (uw + uc);
                let an = 0.5 * (vnw + vne);
                let as_ = 0.5 * (vsw + vse);
                let fe = ae * tvd(ae, uw, uc, ue, uee, okw && oke, oke && okee);
                let fw = aw * tvd(aw, uww, uw, uc, ue, okww && okw, oke);
                let fnn = an * tvd(an, us, uc, un, unn, oks && okn, okn && oknn);
                let fs = as_ * tvd(as_, uss, us, uc, un, okss && oks, okn);
                let nu = 0.5 * (nu_eff[a] + nu_eff[b]);
                out[k] = -(fe - fw + fnn - fs) + nu * (ue + uw + un + us - 4.0 * uc);
            }
        }
    }

    #[inline(never)]
    fn rhs_v(&self, out: &mut [f64], flux: &mut [f64]) {
        let ws = (self.w + 1) as usize;
        let vs = self.w as usize;
        let nx = self.nx as usize;
        let (u, v, nu_eff) = (&self.u[..], &self.v[..], &self.nu_eff[..]);
        for run in &self.runs_v {
            let (k0, b0, len) = (run.k as usize, run.b as usize, run.len as usize);
            // u face at the west side of cell (i, j)
            let ku0 = (k0 / vs) * ws + (k0 % vs);
            if run.plain {
                let aw = 0.5 * (u[ku0 - ws] + u[ku0]);
                let mut fw = aw * tvd(aw, v[k0 - 2], v[k0 - 1], v[k0], v[k0 + 1], true, true);
                assert!(k0 >= 2 * vs && k0 + len + 2 * vs <= v.len() && ku0 >= ws && ku0 + len + 1 <= u.len() && b0 >= nx && b0 + len <= nu_eff.len() && out.len() >= k0 + len && k0 % vs + len <= flux.len());
                // in range by the check above
                unsafe {
                    let (pu, pv, pn, po, pf) = (u.as_ptr(), v.as_ptr(), nu_eff.as_ptr(), out.as_mut_ptr(), flux.as_mut_ptr());
                    let done = v_plain::<WideD>(pu, pv, pn, po, pf, ws, vs, nx, k0, ku0, b0, run.south, 0, len, &mut fw);
                    v_plain::<f64>(pu, pv, pn, po, pf, ws, vs, nx, k0, ku0, b0, run.south, done, len, &mut fw);
                }
                continue;
            }
            for t in 0..len {
                let (k, ku, b) = (k0 + t, ku0 + t, b0 + t);
                let a = (b as i32 + run.a_off) as usize;
                let vc = v[k];
                let (vn, okn) = self.gv(k + vs, vc);
                let (vs_, oks) = self.gv(k - vs, vc);
                let (vnn, oknn) = self.gv(k + 2 * vs, vn);
                let (vss, okss) = self.gv(k - 2 * vs, vs_);
                let (ve, oke) = self.gv(k + 1, vc);
                let (vw, okw) = self.gv(k - 1, vc);
                let (vee, okee) = self.gv(k + 2, ve);
                let (vww, okww) = self.gv(k - 2, vw);
                let uen = u[ku + 1];
                let ues = u[ku + 1 - ws];
                let uwn = u[ku];
                let uws = u[ku - ws];
                let an = 0.5 * (vc + vn);
                let as_ = 0.5 * (vs_ + vc);
                let ae = 0.5 * (ues + uen);
                let aw = 0.5 * (uws + uwn);
                let fnn = an * tvd(an, vs_, vc, vn, vnn, oks && okn, okn && oknn);
                let fs = as_ * tvd(as_, vss, vs_, vc, vn, okss && oks, okn);
                let fe = ae * tvd(ae, vw, vc, ve, vee, okw && oke, oke && okee);
                let fw = aw * tvd(aw, vww, vw, vc, ve, okww && okw, oke);
                let nu = 0.5 * (nu_eff[a] + nu_eff[b]);
                out[k] = -(fe - fw + fnn - fs) + nu * (ve + vw + vn + vs_ - 4.0 * vc);
            }
        }
    }

    // ---- pressure ---------------------------------------------------------

    /// q = M^-1 r. `rmax` is the largest |r|.
    fn apply_precon(&mut self, rmax: f64) {
        if self.precond_kind == 1 || self.mic.is_none() {
            if let Some(m) = self.mg.as_mut() {
                // the hierarchy was built from these links (build_pressure) and they have not changed since
                unsafe { m.apply(&self.nb, &self.r, rmax, &mut self.q) };
                return;
            }
        }
        let (nx, n) = (self.nx as usize, self.n);
        let Some(m) = self.mic.as_mut() else {
            self.q[..n].copy_from_slice(&self.r[..n]);
            return;
        };
        // forward: L t = r
        for c in 0..n {
            if self.ctype[c] != C_FLUID {
                continue;
            }
            let mut t = self.r[c];
            if c >= 1 && c % nx != 0 && self.ctype[c - 1] == C_FLUID {
                t -= m.aplus_i[c - 1] * m.precon[c - 1] * m.t[c - 1];
            }
            if c >= nx && self.ctype[c - nx] == C_FLUID {
                t -= m.aplus_j[c - nx] * m.precon[c - nx] * m.t[c - nx];
            }
            m.t[c] = t * m.precon[c];
        }
        // backward: L^T z = t
        for c in (0..n).rev() {
            if self.ctype[c] != C_FLUID {
                continue;
            }
            let mut t = m.t[c];
            if m.aplus_i[c] != 0.0 {
                t -= m.aplus_i[c] * m.precon[c] * self.q[c + 1];
            }
            if m.aplus_j[c] != 0.0 {
                t -= m.aplus_j[c] * m.precon[c] * self.q[c + nx];
            }
            self.q[c] = t * m.precon[c];
        }
    }

    /// Solve A p = r (warm start from the current p); r holds the right-hand side
    /// on entry and the residual on return. Vectors are zero off the fluid.
    #[inline(never)]
    fn pcg(&mut self, tol: f64) -> u32 {
        let n = self.n;
        if self.n_fluid == 0 {
            return 0;
        }
        let nx = self.nx as usize;
        let mut rmax = residual(n, nx, &self.nb, &self.diag, &self.inner, &self.p, &mut self.r);
        self.last_res = rmax;
        if rmax <= tol {
            return 0;
        }
        self.apply_precon(rmax);
        let mut rho = 0.0;
        for c in 0..n {
            self.d[c] = self.q[c];
            rho += self.r[c] * self.q[c];
        }
        let mut it = 0;
        while it < self.max_iter {
            it += 1;
            let dq = apply_a(n, nx, &self.nb, &self.diag, &self.inner, &self.d, &mut self.q);
            if dq.abs() < 1e-300 {
                break;
            }
            let alpha = rho / dq;
            rmax = {
                let (p, r, d, q) = (&mut self.p[..n], &mut self.r[..n], &self.d[..n], &self.q[..n]);
                let (av, mut top) = (WideD::splat(alpha), WideD::splat(0.0));
                let mut c = 0;
                while c + WideD::LANES <= n {
                    // in range by the loop condition and the four slices
                    unsafe {
                        (WideD::load(p.as_ptr().add(c)) + av * WideD::load(d.as_ptr().add(c))).store(p.as_mut_ptr().add(c));
                        let rc = WideD::load(r.as_ptr().add(c)) - av * WideD::load(q.as_ptr().add(c));
                        rc.store(r.as_mut_ptr().add(c));
                        top = top.max_of(rc.abs());
                    }
                    c += WideD::LANES;
                }
                let mut m = top.hmax();
                for c in c..n {
                    p[c] += alpha * d[c];
                    r[c] -= alpha * q[c];
                    m = m.max(r[c].abs());
                }
                m
            };
            self.last_res = rmax;
            if rmax <= tol {
                break;
            }
            self.apply_precon(rmax);
            let mut rho_new = 0.0;
            for c in 0..n {
                rho_new += self.r[c] * self.q[c];
            }
            let beta = rho_new / rho;
            rho = rho_new;
            {
                let (d, q) = (&mut self.d[..n], &self.q[..n]);
                for c in 0..n {
                    d[c] = q[c] + beta * d[c];
                }
            }
        }
        it
    }

    /// Project the face velocities onto divergence-free fields with time step dt.
    #[inline(never)]
    fn project(&mut self, dt: f64) {
        let (nx, n, w) = (self.nx as usize, self.n, self.w as usize);
        // pressure-cell values
        let pk = self.p_kin * self.drive;
        for &c in &self.pres_cells {
            self.p[c as usize] = pk * self.aux[c as usize] as f64;
        }
        // right-hand side: minus the divergence over dt in the fluid, zero elsewhere
        self.check_spans();
        let mut c = 0;
        for &(s, len) in self.spans.iter().chain(core::iter::once(&(n as u32, 0))) {
            for x in &mut self.r[c..s as usize] {
                *x = 0.0;
            }
            c = (s + len) as usize;
        }
        for &(s, len) in &self.spans {
            let (c0, end) = (s as usize, (s + len) as usize);
            let (du, dv) = self.face_offsets(c0 / nx);
            let (u, v, out) = (self.u.as_ptr(), self.v.as_ptr(), self.r.as_mut_ptr());
            // in range by check_spans
            unsafe {
                let done = div_span::<WideD>(u, v, out, du, dv, w, c0, end, dt);
                div_span::<f64>(u, v, out, du, dv, w, done, end, dt);
            }
        }
        for &(f, pc) in &self.pres_links {
            self.r[f as usize] += self.p[pc as usize];
        }
        // residual tolerance: divergence left after the step below tol * U per cell
        let tol = self.tol * self.u_in.max(1e-6) / dt;
        self.last_iters = self.pcg(tol);
        {
            let (u, p) = (&mut self.u[..], &self.p[..]);
            for run in &self.runs_u {
                let (k0, b0) = (run.k as usize, run.b as usize);
                let a0 = (b0 as i32 + run.a_off) as usize;
                for t in 0..run.len as usize {
                    u[k0 + t] -= dt * (p[b0 + t] - p[a0 + t]);
                }
            }
        }
        {
            let (v, p) = (&mut self.v[..], &self.p[..]);
            for run in &self.runs_v {
                let (k0, b0) = (run.k as usize, run.b as usize);
                let a0 = (b0 as i32 + run.a_off) as usize;
                for t in 0..run.len as usize {
                    v[k0 + t] -= dt * (p[b0 + t] - p[a0 + t]);
                }
            }
        }
        self.fill_copies();
    }

    // ---- time step --------------------------------------------------------

    /// One time step of at most dt_cap; returns the step taken, or -1 if the solution diverged.
    fn step(&mut self, dt_cap: f64) -> f64 {
        let numax = self.compute_nu();
        let mut umax: f64 = 0.0;
        let mut vmax: f64 = 0.0;
        for run in &self.runs_u {
            umax = max_abs(&self.u[run.k as usize..(run.k + run.len) as usize], umax);
        }
        for run in &self.runs_v {
            vmax = max_abs(&self.v[run.k as usize..(run.k + run.len) as usize], vmax);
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
        let mut flux = std::mem::take(&mut self.flux);
        self.rhs_u(&mut hu, &mut flux);
        self.rhs_v(&mut hv, &mut flux);
        self.flux = flux;
        let (c1, c0) = if self.first || self.dt_old <= 0.0 {
            (1.0, 0.0)
        } else {
            let r = dt / self.dt_old;
            (1.0 + 0.5 * r, -0.5 * r)
        };
        for run in &self.runs_u {
            let (k0, k1) = (run.k as usize, (run.k + run.len) as usize);
            let (u, h1, h0) = (&mut self.u[k0..k1], &hu[k0..k1], &self.hu[k0..k1]);
            for t in 0..k1 - k0 {
                u[t] += dt * (c1 * h1[t] + c0 * h0[t]);
            }
        }
        for run in &self.runs_v {
            let (k0, k1) = (run.k as usize, (run.k + run.len) as usize);
            let (v, h1, h0) = (&mut self.v[k0..k1], &hv[k0..k1], &self.hv[k0..k1]);
            for t in 0..k1 - k0 {
                v[t] += dt * (c1 * h1[t] + c0 * h0[t]);
            }
        }
        self.hu_new = std::mem::replace(&mut self.hu, hu);
        self.hv_new = std::mem::replace(&mut self.hv, hv);
        self.fill_all();
        self.project(dt);
        self.dt_old = dt;
        self.first = false;
        self.add_forces(dt);
        // a NaN or an infinity anywhere in the pressure shows in its sum
        let mut acc = [0.0f64; 4];
        for ch in self.p[..self.n].chunks_exact(4) {
            acc[0] += ch[0];
            acc[1] += ch[1];
            acc[2] += ch[2];
            acc[3] += ch[3];
        }
        let mut psum = acc[0] + acc[1] + acc[2] + acc[3];
        for &x in self.p[..self.n].chunks_exact(4).remainder() {
            psum += x;
        }
        if !(umax + vmax).is_finite() || !psum.is_finite() {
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
}

impl Kernel for Fvm {
    fn mask(&mut self) -> &mut [u32] {
        &mut self.mask
    }
    fn aux(&mut self) -> &mut [f32] {
        &mut self.aux
    }
    fn mac(&mut self) -> &mut [f32] {
        &mut self.mac
    }

    /// Build the faces, the pressure matrix and its preconditioner from mask and aux.
    fn set_geometry(&mut self, modes: [u32; 4]) -> i32 {
        self.setup(modes)
    }

    fn set_params(&mut self, p: &[f64]) {
        let u = p[P_UIN];
        self.u_in = u;
        self.drive = p[P_DRIVE];
        self.nu = p[P_NU];
        self.cs2 = p[P_CS2];
        self.p_kin = (1.5 * u * u) / 3.0;
        // The sponge raises the viscosity at outflow edges as in the LB kernel
        // (tau -> spongeTau), capped so it does not set the time step.
        let tau0 = 3.0 * p[P_NU] + 0.5;
        self.nu_sponge = ((p[P_SPONGE_TAU] - tau0) / 3.0).min(p[P_SPONGE_NU_MAX]).max(0.0);
        self.cfl = p[P_CFL];
        self.dt_max = p[P_DT_MAX];
        self.tol = p[P_TOL];
        self.max_iter = (p[P_MAX_ITER] as u32).max(1);
    }

    /// Fluid at rest plus a transverse velocity bump, projected to zero divergence.
    fn reset(&mut self, amp: f64, xb: f64, yb: f64, sig2: f64) {
        for a in [&mut self.u, &mut self.v, &mut self.hu, &mut self.hv, &mut self.p] {
            for x in a.iter_mut() {
                *x = 0.0;
            }
        }
        if amp != 0.0 {
            let w = self.w as usize;
            for run in &self.runs_v {
                for t in 0..run.len as usize {
                    let k = run.k as usize + t;
                    let i = (k % w) as i32 - HALO;
                    let j = (k / w) as i32 - HALO;
                    let (dx, dy) = (i as f64 + 0.5 - xb, j as f64 - yb);
                    self.v[k] = amp * (-(dx * dx + dy * dy) / sig2).exp();
                }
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
        self.clear_forces();
    }

    fn advance(&mut self, amount: f64, max_steps: u32) -> Advance {
        let mut a = Advance { steps: 0, time: 0.0, ok: true };
        self.adv_iters = 0;
        while a.time < amount && a.steps < max_steps {
            let dt = self.step(1e9);
            a.steps += 1;
            if !(dt > 0.0) {
                a.ok = false;
                break;
            }
            a.time += dt;
            self.adv_iters += self.last_iters;
        }
        a
    }

    fn fill_macro(&mut self) {
        let (nx, ny, n, w) = (self.nx as usize, self.ny as usize, self.n, self.w as usize);
        let h = HALO as usize;
        for j in 0..ny {
            let (ku, kv, row) = ((j + h) * (w + 1) + h, (j + h) * w + h, j * nx);
            for i in 0..nx {
                let c = row + i;
                let t = self.ctype[c];
                let (rho, ux, uy) = match t {
                    C_SOLID | C_SLIP => (1.0, 0.0, 0.0),
                    _ => {
                        let pc = if t == C_FLUID || t == C_PRES { self.p[c] } else { 0.0 };
                        (1.0 + 3.0 * pc, 0.5 * (self.u[ku + i] + self.u[ku + i + 1]), 0.5 * (self.v[kv + i] + self.v[kv + i + w]))
                    }
                };
                self.mac[c] = rho as f32;
                self.mac[n + c] = ux as f32;
                self.mac[2 * n + c] = uy as f32;
            }
        }
        // velocity and zero-gradient cells show the pressure of their inner neighbour
        for &(c, inner) in &self.edge_inner {
            if self.ctype[inner as usize] == C_FLUID {
                self.mac[c as usize] = (1.0 + 3.0 * self.p[inner as usize]) as f32;
            }
        }
    }

    /// Time-integrated forces on the objects since the last clear: x, y and the time.
    fn forces(&self) -> [f64; 3] {
        [self.fx, self.fy, self.ftime]
    }

    fn clear_forces(&mut self) {
        self.fx = 0.0;
        self.fy = 0.0;
        self.ftime = 0.0;
    }

    fn stat(&self, id: u32) -> f64 {
        match id {
            0 => self.adv_iters as f64,
            1 => self.last_res,
            2 => self.mg.as_ref().map(|m| m.n_levels() as f64).unwrap_or(0.0),
            3 => self.n_fluid as f64,
            _ => 0.0,
        }
    }

    /// Option 0: pressure preconditioner, 1 aggregation multigrid (default), 0 MIC(0).
    /// Option 1: scale of the coarse correction. Option 2: smoothing sweeps.
    fn set_option(&mut self, id: u32, value: f64) {
        match id {
            0 => {
                self.precond_kind = value as u32;
                if self.precond_kind == 0 && self.mic.is_none() && self.n_fluid > 0 {
                    self.build_mic();
                }
            }
            1 => self.mg_alpha = value,
            2 => self.mg_sweeps = (value as u32).max(1),
            _ => {}
        }
        if let Some(m) = self.mg.as_mut() {
            m.alpha = self.mg_alpha as f32;
            m.sweeps = self.mg_sweeps;
        }
    }
}
