//! CFD-mobile: the CPU solver kernels, compiled to WebAssembly.
//!
//! Two kernels share one interface (`Kernel`) and one set of exports, so the
//! page drives either of them through the same host code (js/kernel-host.js):
//!
//!   kind 0   lattice Boltzmann, D2Q9 BGK                        (lbm.rs)
//!   kind 1   incompressible finite volume, MAC grid projection  (fvm.rs, mg.rs)
//!
//! Both read the case from the app's `mask` and `aux` arrays (js/geometry.js)
//! and write density and velocity per cell into `mac` (rho | ux | uy), in the
//! same lattice units. The host copies mask and aux in through the pointers
//! below, calls `set_geometry`, writes the parameter slots and calls
//! `apply_params`, then `reset` and `advance`.
//!
//! A new kernel implements `Kernel` and gets a number in `init`.

mod fvm;
mod lanes;
mod lbm;
mod mg;

/// Parameter slots (f64) behind `params_ptr`.
pub const P_UIN: usize = 0; // reference speed U
pub const P_DRIVE: usize = 1; // start-up ramp factor, 0 to 1
pub const P_NU: usize = 2; // kinematic viscosity
pub const P_CS2: usize = 3; // Smagorinsky constant squared, 0 for none
pub const P_SPONGE_TAU: usize = 4; // relaxation time reached in the outflow sponge
pub const P_CFL: usize = 5; // finite volume: Courant number
pub const P_DT_MAX: usize = 6; // finite volume: largest time step
pub const P_TOL: usize = 7; // finite volume: divergence tolerance per cell, relative to U
pub const P_MAX_ITER: usize = 8; // finite volume: pressure iterations per step at most
pub const P_SPONGE_NU_MAX: usize = 9; // finite volume: largest sponge viscosity
pub const N_PARAMS: usize = 16;

pub struct Advance {
    pub steps: u32,
    pub time: f64, // lattice time units covered
    pub ok: bool,  // false if the solution diverged
}

pub trait Kernel {
    /// Cell types and inner-neighbour directions, nx * ny (see MASK in js/config.js).
    fn mask(&mut self) -> &mut [u32];
    /// Boundary profiles and sponge weight, 3 * nx * ny.
    fn aux(&mut self) -> &mut [f32];
    /// rho | ux | uy, 3 * nx * ny; valid after `fill_macro`.
    fn mac(&mut self) -> &mut [f32];
    /// Take over mask and aux; `modes` are the grid edges [L, R, B, T]. Returns the number of fluid cells.
    fn set_geometry(&mut self, modes: [u32; 4]) -> i32;
    fn set_params(&mut self, p: &[f64]);
    /// Fluid at rest plus a transverse velocity bump of size `amp` centred at (xb, yb).
    fn reset(&mut self, amp: f64, xb: f64, yb: f64, sig2: f64);
    /// Step until `amount` lattice time units are covered or `max_steps` steps are taken.
    fn advance(&mut self, amount: f64, max_steps: u32) -> Advance;
    fn fill_macro(&mut self);
    /// Force on the objects integrated since the last clear: x, y, and the weight to divide by.
    fn forces(&self) -> [f64; 3];
    fn clear_forces(&mut self);
    /// 0 pressure iterations in the last advance, 1 last residual, 2 multigrid levels, 3 fluid cells.
    fn stat(&self, id: u32) -> f64;
    fn set_option(&mut self, id: u32, value: f64);
}

struct State {
    kernel: Option<Box<dyn Kernel>>,
    params: [f64; N_PARAMS],
    last_steps: u32,
}

static mut STATE: State = State { kernel: None, params: [0.0; N_PARAMS], last_steps: 0 };

// WebAssembly here is single-threaded and the exports are not re-entrant.
#[inline]
fn state() -> &'static mut State {
    unsafe { &mut *core::ptr::addr_of_mut!(STATE) }
}

#[inline]
fn kernel() -> Option<&'static mut Box<dyn Kernel>> {
    state().kernel.as_mut()
}

/// Create a kernel for an nx by ny grid; the one before it is freed first. Returns 1, or 0 for an unknown kind.
#[no_mangle]
pub extern "C" fn init(kind: u32, nx: u32, ny: u32) -> i32 {
    let s = state();
    s.kernel = None;
    s.last_steps = 0;
    if nx < 4 || ny < 4 {
        return 0;
    }
    s.kernel = match kind {
        0 => Some(Box::new(lbm::Lbm::new(nx as usize, ny as usize))),
        1 => Some(Box::new(fvm::Fvm::new(nx as i32, ny as i32))),
        _ => None,
    };
    s.kernel.is_some() as i32
}

#[no_mangle]
pub extern "C" fn mask_ptr() -> *mut u32 {
    kernel().map_or(core::ptr::null_mut(), |k| k.mask().as_mut_ptr())
}

#[no_mangle]
pub extern "C" fn aux_ptr() -> *mut f32 {
    kernel().map_or(core::ptr::null_mut(), |k| k.aux().as_mut_ptr())
}

#[no_mangle]
pub extern "C" fn mac_ptr() -> *mut f32 {
    kernel().map_or(core::ptr::null_mut(), |k| k.mac().as_mut_ptr())
}

#[no_mangle]
pub extern "C" fn params_ptr() -> *mut f64 {
    state().params.as_mut_ptr()
}

#[no_mangle]
pub extern "C" fn set_geometry(m0: u32, m1: u32, m2: u32, m3: u32) -> i32 {
    kernel().map_or(0, |k| k.set_geometry([m0, m1, m2, m3]))
}

#[no_mangle]
pub extern "C" fn apply_params() {
    let s = state();
    if let Some(k) = s.kernel.as_mut() {
        k.set_params(&s.params);
    }
}

#[no_mangle]
pub extern "C" fn reset(amp: f64, xb: f64, yb: f64, sig2: f64) {
    if let Some(k) = kernel() {
        k.reset(amp, xb, yb, sig2);
    }
}

/// Returns the lattice time covered, or -1 if the solution diverged. `last_steps` has the step count.
#[no_mangle]
pub extern "C" fn advance(amount: f64, max_steps: u32) -> f64 {
    let s = state();
    let Some(k) = s.kernel.as_mut() else { return 0.0 };
    let a = k.advance(amount, max_steps);
    s.last_steps = a.steps;
    if a.ok {
        a.time
    } else {
        -1.0
    }
}

#[no_mangle]
pub extern "C" fn last_steps() -> u32 {
    state().last_steps
}

#[no_mangle]
pub extern "C" fn fill_macro() {
    if let Some(k) = kernel() {
        k.fill_macro();
    }
}

#[no_mangle]
pub extern "C" fn force(i: u32) -> f64 {
    kernel().map_or(0.0, |k| k.forces()[(i as usize).min(2)])
}

#[no_mangle]
pub extern "C" fn clear_forces() {
    if let Some(k) = kernel() {
        k.clear_forces();
    }
}

#[no_mangle]
pub extern "C" fn stat(id: u32) -> f64 {
    kernel().map_or(0.0, |k| k.stat(id))
}

#[no_mangle]
pub extern "C" fn set_option(id: u32, value: f64) {
    if let Some(k) = kernel() {
        k.set_option(id, value);
    }
}
