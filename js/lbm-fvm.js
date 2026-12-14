/*
 * Pocket Flow 2D: finite volume solver (WebAssembly).
 *
 * A thin wrapper around the Rust solver in fvm/src/lib.rs, compiled to
 * WebAssembly and embedded as base64 in js/fvm-wasm.js. It takes the same case
 * as the lattice Boltzmann solvers (mask, aux and edge modes from geometry.js),
 * keeps the same solver interface, and fills the same cell arrays
 * (mac = rho | ux | uy, with rho = 1 + 3 p), so the app draws it with the CPU
 * renderer and reads Cd, Cl and Cp the same way.
 *
 * Time: one call of frame(maxTime) advances the flow by about maxTime lattice
 * time units (the time step is set by the CFL and diffusion limits, so it is
 * not 1); `lastElapsed` says how far it went.
 */
'use strict';
(function (L) {
  var M = L.MODEL;
  var modulePromise = null;

  function wasmBytes() {
    var s = atob(L.FVM_WASM), b = new Uint8Array(s.length);
    for (var i = 0; i < s.length; i++) b[i] = s.charCodeAt(i);
    return b;
  }

  function compile() {
    if (!L.FVM_WASM) return Promise.reject(new Error('the finite volume module (js/fvm-wasm.js) did not load'));
    if (typeof WebAssembly !== 'object') return Promise.reject(new Error('this browser has no WebAssembly'));
    if (!modulePromise) modulePromise = WebAssembly.compile(wasmBytes());
    return modulePromise;
  }

  function FvmSolver(instance, canvas, nx, ny) {
    this.backend = 'wasm';
    this.method = 'fvm';
    this.nx = nx; this.ny = ny; this.N = nx * ny;
    this.ex = instance.exports;
    this.ex.init(nx, ny);
    this.mac = new Float32Array(3 * this.N);
    this.mask = new Uint32Array(this.N);
    this.tcell = new Float32Array(this.N);
    this.sp = null; this.geo = null;
    this.probe = 0;
    this.grid = null; this.samples = null; this.sampleVersion = 0;
    this.steps = 0; this.lastElapsed = 0; this.lastIters = 0;
    this.canvas = canvas; this.k = 0;
    if (canvas) { this.ctx = canvas.getContext('2d'); this._setScale(2); }
    this.luts = L.CMAP_IDS.map(function (k) { return L.buildLut(L.COLORMAPS[k]); });
  }

  FvmSolver.create = function (canvas, nx, ny) {
    return compile().then(function (mod) {
      return WebAssembly.instantiate(mod, {});
    }).then(function (inst) { return new FvmSolver(inst, canvas, nx, ny); });
  };

  // Drawing and vector sampling are the CPU solver's (they read mac, mask and tcell).
  ['_setScale', '_fieldCells', 'render', '_sample'].forEach(function (k) { FvmSolver.prototype[k] = L.CpuSolver.prototype[k]; });

  FvmSolver.prototype._view = function (Ctor, ptr, len) { return new Ctor(this.ex.memory.buffer, ptr, len); };

  FvmSolver.prototype.setGeometry = function (geo) {
    this.geo = geo; this.mask = geo.mask; this.probe = geo.probe;
    this._view(Uint32Array, this.ex.mask_ptr(), this.N).set(geo.mask);
    this._view(Float32Array, this.ex.aux_ptr(), 3 * this.N).set(geo.aux);
    var m = geo.modes;
    this.nFluid = this.ex.setup(m[0], m[1], m[2], m[3]);
    if (this.sp) this.setParams(this.sp);
    this._pull();
  };

  FvmSolver.prototype.setParams = function (sp) {
    this.sp = sp;
    var F = M.fvm;
    // The sponge raises the viscosity at outflow edges as in the LB solver (tau -> spongeTau), capped so it does not set the time step.
    var nuSponge = Math.max(0, Math.min((sp.spongeTau - sp.tau0) / 3, F.spongeNuMax));
    this.ex.set_params(sp.uIn, sp.drive, sp.nu, sp.cs2, sp.pScale / 3, nuSponge, F.cfl, F.dtMax, F.tol, F.maxIter);
  };

  FvmSolver.prototype.setSampling = function (grid) {
    this.grid = grid;
    this.samples = grid ? new Float32Array(2 * grid.n) : null;
    this.sampleVersion++;
  };

  /* Fluid at rest with the same small velocity bump as the LB start (f0 is not used). */
  FvmSolver.prototype.reset = function () {
    var geo = this.geo, sp = this.sp;
    var amp = geo.hasBody ? M.perturbAmp * sp.uIn : 0;
    this.ex.reset(amp, geo.cx0 + geo.Lcells, geo.cy0, 2 * geo.Lcells * geo.Lcells);
    this.ex.clear_forces();
    this.steps = 0;
    this._pull();
  };

  FvmSolver.prototype._pull = function () {
    this.ex.fill_macro();
    this.mac.set(this._view(Float32Array, this.ex.mac_ptr(), 3 * this.N));
  };

  /* Advance about maxTime lattice time units (stopping early past the CPU budget), then sample and draw.
   * Returns the number of finite volume steps; lastElapsed holds the time advanced. */
  FvmSolver.prototype.frame = function (maxTime, view) {
    var t0 = performance.now(), n = 0, el = 0, iters = 0;
    while (el < maxTime) {
      var dt = this.ex.step(1e9);
      n++;
      if (!(dt > 0)) { this.mac[this.probe] = NaN; el = maxTime; break; }
      el += dt; iters += this.ex.last_iters();
      if (performance.now() - t0 > M.cpuBudgetMs) break;
    }
    this.lastElapsed = n ? el : 0; this.lastSteps = n;
    this.lastIters = n ? iters / n : 0;
    this.steps += n;
    if (n && isFinite(this.mac[this.probe])) this._pull();
    if (this.grid) this._sample();
    if (view && this.ctx) this.render(view);
    return n;
  };

  /* Time-averaged force on the objects since the last call, plus the density probe. */
  FvmSolver.prototype.pollForces = function () {
    var T = this.ex.force_time();
    var r = {
      fx: T > 0 ? this.ex.force_x() / T : 0,
      fy: T > 0 ? this.ex.force_y() / T : 0,
      n: T > 0 ? 1 : 0, rho: this.mac[this.probe], time: T,
    };
    this.ex.clear_forces();
    return r;
  };

  FvmSolver.prototype.destroy = function () { this.ex = null; };
  FvmSolver.prototype.sync = function () { return Promise.resolve(); };

  L.FvmSolver = FvmSolver;
})(window.LBM);
