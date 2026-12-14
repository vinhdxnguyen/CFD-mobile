/*
 * Pocket Flow 2D: solver registry and device sizing.
 *
 * Every solver, whatever its method and hardware, has the same interface, so
 * the case (sketch, Assign, BCs), the display and the read-outs never depend on
 * which one runs:
 *
 *   method, backend          'lb' | 'fvm', and 'webgpu' | 'cpu' | 'wasm'
 *   nx, ny, N                grid size
 *   setGeometry(geo)         mask, aux and edge modes from geometry.js
 *   setParams(sp)            from LBM.deriveSim (U, nu, Cs, drive, ...)
 *   reset(f0)                restart from rest (f0: LB populations; FVM ignores it)
 *   frame(amount, view)      advance and draw; returns the number of steps.
 *                            LB: amount = steps (one lattice time unit each).
 *                            FVM: amount = lattice time units; lastElapsed = time done.
 *   pollForces()             { fx, fy, n, rho } averaged since the last call
 *   setSampling(grid), grid, samples, sampleVersion   velocity vectors
 *   sync()                   resolves when queued work is done (for timing)
 *   destroy(), lost
 *
 * A new solver (for example FVM on WebGPU, or LB in WebAssembly) is one more
 * entry in LBM.BACKENDS and its method's list in LBM.SOLVERS.
 *
 * Grid sizing: each backend reports how many cells fit (the GPU's real buffer
 * limits, or a memory cap for the CPU and WebAssembly solvers). With the grid
 * on Auto, a short speed test measures cell updates per second and picks the
 * largest grid on which the flow crosses the domain in about
 * MODEL.fitCrossSeconds; the result is kept per browser.
 */
'use strict';
(function (L) {
  var M = L.MODEL;

  L.SOLVERS = {
    lb: { label: 'Lattice Boltzmann', backends: ['webgpu', 'cpu'] },
    fvm: { label: 'Finite volume', backends: ['wasm'] },
  };

  L.BACKENDS = {
    webgpu: {
      label: 'WebGPU', method: 'lb',
      probe: function () { return L.WebGPUSolver.probe().then(function (lim) { return lim.maxCells; }); },
      create: function (canvas, nx, ny) { return L.WebGPUSolver.create(canvas, nx, ny); },
    },
    cpu: {
      label: 'JavaScript', method: 'lb',
      probe: function () { return Promise.resolve(M.maxCells.cpu); },
      create: function (canvas, nx, ny) { return Promise.resolve(new L.CpuSolver(canvas, nx, ny)); },
    },
    wasm: {
      label: 'WebAssembly', method: 'fvm',
      probe: function () {
        return typeof WebAssembly === 'object' ? Promise.resolve(M.maxCells.wasm) : Promise.reject(new Error('this browser has no WebAssembly'));
      },
      create: function (canvas, nx, ny) { return L.FvmSolver.create(canvas, nx, ny); },
    },
  };

  /* Largest grid height on the size list whose cells fit in maxCells. */
  L.nyForCells = function (maxCells) {
    var best = L.GRID_SIZES[0];
    L.GRID_SIZES.forEach(function (ny) { if (Math.round(M.aspect * ny) * ny <= maxCells) best = Math.max(best, ny); });
    return best;
  };

  var FIT_KEY = 'pocketflow2d.fit.v1.', fitMem = {}; // fitMem: the same, for browsers that refuse storage
  L.savedFit = function (backend) {
    var v = 0;
    try { v = +localStorage.getItem(FIT_KEY + backend) || 0; } catch (e) { /* no storage */ }
    return v > 0 ? v : fitMem[backend] || 0;
  };
  L.saveFit = function (backend, ny) {
    fitMem[backend] = ny;
    try { localStorage.setItem(FIT_KEY + backend, String(ny)); } catch (e) { /* kept in memory for this visit */ }
  };

  /* Speed test on a solver that has its geometry and parameters set: runs with the
   * inflow at full strength for about M.fitTestMs, then returns cell updates per
   * second (cells x lattice time units / s). The caller resets the flow afterwards. */
  L.speedTest = async function (s, sp) {
    var drive = sp.drive;
    sp.drive = 1; s.setParams(sp);
    var amount = s.method === 'fvm' ? 20 : (s.backend === 'webgpu' ? 50 : 10);
    s.frame(amount, null); // warm-up (shader compile, first allocations)
    await s.sync();
    var t0 = performance.now(), time = 0, k = 0;
    while (performance.now() - t0 < M.fitTestMs) {
      var n = s.frame(amount, null);
      time += s.method === 'fvm' ? s.lastElapsed : n;
      if (++k % 4 === 0) await s.sync();
    }
    await s.sync();
    sp.drive = drive; s.setParams(sp);
    var sec = (performance.now() - t0) / 1000;
    return sec > 0 ? (time * s.N) / sec : 0;
  };

  /* Grid height for a measured speed: the flow crosses nx = aspect·ny cells at U per
   * lattice time unit, so a crossing takes aspect·ny/U units and the grid needs
   * aspect·ny² · aspect·ny/U cell updates per crossing. */
  L.fitNy = function (cellRate, U, maxCells) {
    var a = M.aspect, ny = Math.cbrt((cellRate * M.fitCrossSeconds * U) / (a * a));
    var best = L.GRID_SIZES[0];
    L.GRID_SIZES.forEach(function (g) { if (g <= ny) best = Math.max(best, g); });
    return Math.min(best, L.nyForCells(maxCells));
  };
})(window.LBM);
