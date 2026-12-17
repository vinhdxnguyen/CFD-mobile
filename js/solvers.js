/*
 * Pocket Flow 2D: solver registry and device sizing.
 *
 * LBM.SOLVERS lists the methods: the backends that can run each (best first),
 * the method to fall back to, and how its read-outs are worded. LBM.BACKENDS
 * lists the backends: how to find out how many cells fit, and how to create
 * the solver. Every solver extends LBM.Solver (solver-base.js), so the case
 * (sketch, Assign, BCs), the display and the read-outs never depend on which
 * one runs. A new solver is one more entry in LBM.BACKENDS and in its
 * method's list in LBM.SOLVERS.
 *
 * Grid sizing: each backend reports how many cells fit (the GPU's real buffer
 * limits, or a memory cap for the CPU solvers). With the grid on Auto, a short
 * speed test measures cell updates per second and picks the largest grid on
 * which the flow crosses the domain in about MODEL.fitCrossSeconds; the
 * result is kept per browser.
 */
'use strict';
(function (L) {
  var M = L.MODEL;

  L.SOLVERS = {
    lb: {
      label: 'Lattice Boltzmann', short: 'LB', backends: ['webgpu', 'wasm-lb', 'js'], fallback: null,
      bcNote: 'Lattice Boltzmann: velocity and pressure are fixed by equilibrium populations; zero gradient copies the inner cell. ',
      // Read-outs: speed line, and the two method-specific numbers.
      speed: function (perf, N) { return Math.round(perf.sps) + ' steps/s · ' + (perf.sps * N / 1e6).toFixed(1) + ' MLUPS'; },
      stats: function (sp) {
        return [{ name: 'τ₀', value: sp.tau0.toFixed(4) }, { name: 'Peak inflow Ma', value: sp.machPeak.toFixed(3) }];
      },
      warnings: function (sp, p) {
        var w = [];
        if (sp.tau0 < M.tauWarn) {
          w.push(p.cs > 0
            ? 'τ = ' + sp.tau0.toFixed(4) + ' is close to ½. The Smagorinsky term carries the stability, so the effective Reynolds number is lower than the set value.'
            : 'τ = ' + sp.tau0.toFixed(4) + ' is close to ½ and Cs is off, so the run may diverge. Raise Cs, the grid or U, or lower Re.');
        }
        if (sp.machPeak > M.machWarn) w.push('Peak inflow Mach number ' + sp.machPeak.toFixed(2) + ': the compressibility error grows with Ma². Lower U or the edge velocity.');
        return w;
      },
    },
    fvm: {
      label: 'Finite volume', short: 'FVM', backends: ['wasm-fvm'], fallback: 'lb',
      bcNote: 'Finite volume: fixed velocity sets the face velocity, fixed pressure sets the pressure in the boundary cells, zero gradient copies the inner face velocity. ',
      speed: function (perf) { return Math.round(perf.sps) + ' steps/s · ' + Math.round(perf.tps || 0) + ' lattice time units/s'; },
      stats: function (sp, solver, started) {
        var i = solver.info;
        return [
          { name: 'Time step Δt · pressure iterations', value: (started ? i.dt.toFixed(2) : '–') + ' · ' + (started && i.iters ? i.iters.toFixed(0) : '–') },
          { name: 'Cell Péclet U·h/ν', value: (sp.uIn / sp.nu).toFixed(2) },
        ];
      },
      warnings: function (sp, p) {
        var pe = sp.uIn / sp.nu;
        return pe > M.pecletWarn && !(p.cs > 0)
          ? ['Cell Péclet number U·h/ν = ' + pe.toFixed(1) + ' with Cs off: the limiter keeps the advection bounded but adds numerical diffusion. Raise the grid or Cs.']
          : [];
      },
    },
  };

  function kernelBackend(id, label, method, kind) {
    return {
      label: label, method: method,
      probe: function () {
        return typeof WebAssembly === 'object' ? Promise.resolve(M.maxCells[id]) : Promise.reject(new Error('this browser has no WebAssembly'));
      },
      create: function (canvas, nx, ny) { return L.KernelSolver.create(id, kind, canvas, nx, ny); },
    };
  }

  L.BACKENDS = {
    webgpu: {
      label: 'WebGPU', method: 'lb', gpu: true,
      probe: function () { return L.WebGPUSolver.probe().then(function (lim) { return lim.maxCells; }); },
      create: function (canvas, nx, ny) { return L.WebGPUSolver.create(canvas, nx, ny); },
    },
    'wasm-lb': kernelBackend('wasm-lb', 'WebAssembly', 'lb', 0),
    'wasm-fvm': kernelBackend('wasm-fvm', 'WebAssembly', 'fvm', 1),
    js: {
      label: 'JavaScript', method: 'lb',
      probe: function () { return Promise.resolve(M.maxCells.js); },
      create: function (canvas, nx, ny) { return Promise.resolve(new L.CpuSolver(canvas, nx, ny)); },
    },
  };

  /* Backends to try, in order, for a method and the user's backend choice
   * ('auto', 'webgpu', 'cpu' or 'js'): the method's own, then its fallback method's. */
  L.backendOrder = function (method, choice) {
    var S = L.SOLVERS[method] || L.SOLVERS.lb, own = S.backends.slice();
    if (choice === 'cpu') own = own.filter(function (b) { return !L.BACKENDS[b].gpu; });
    else if (choice === 'js' && own.indexOf('js') >= 0) own = ['js'];
    return S.fallback ? own.concat(L.SOLVERS[S.fallback].backends) : own;
  };

  /* Largest grid height on the size list whose cells fit in maxCells. */
  L.nyForCells = function (maxCells) {
    var best = L.GRID_SIZES[0];
    L.GRID_SIZES.forEach(function (ny) { if (Math.round(M.aspect * ny) * ny <= maxCells) best = Math.max(best, ny); });
    return best;
  };

  var FIT_KEY = 'pocketflow2d.fit.v2.', fitMem = {}; // fitMem: the same, for browsers that refuse storage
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
    var amount = L.BACKEND_DEFAULTS[s.backend].test;
    s.frame(amount, null); // warm-up (shader compile, first allocations)
    await s.sync();
    s.frame(0, null); // collect the warm-up, so it is not counted
    var t0 = performance.now(), time = 0, k = 0;
    while (performance.now() - t0 < M.fitTestMs) {
      s.frame(amount, null);
      time += s.lastElapsed;
      if (s.lost) break;
      if (++k % 4 === 0 || s.threaded) await s.sync();
    }
    await s.sync();
    s.frame(0, null);
    time += s.lastElapsed;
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
