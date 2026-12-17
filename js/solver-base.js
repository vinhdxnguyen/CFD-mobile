/*
 * Pocket Flow 2D: solver base class.
 *
 * Every solver, whatever its method (lattice Boltzmann, finite volume) and
 * hardware (GPU, WebAssembly, JavaScript), extends LBM.Solver and keeps this
 * contract, so the page never asks which one runs:
 *
 *   method, backend          ids from LBM.SOLVERS and LBM.BACKENDS
 *   nx, ny, N                grid size
 *   setGeometry(geo)         mask, aux and edge modes from geometry.js
 *   setParams(sp)            from LBM.deriveSim (U, nu, Cs, drive, ...)
 *   reset()                  restart from rest on the current geometry and parameters
 *   frame(amount, view)      ask for `amount` lattice time units and draw `view`
 *                            (null: no drawing). Returns the time steps finished
 *                            since the last call; lastElapsed is the lattice time
 *                            they covered (a solver may work in the background,
 *                            so this can be the result of an earlier request).
 *   pollForces()             { fx, fy, n, rho } averaged since the last call, or
 *                            null when there is nothing new
 *   setSampling(grid), grid, samples, sampleVersion   velocity vectors
 *   sync()                   resolves when the requested work is done (for timing)
 *   info, label              read-outs: dt and iters of the last steps, the hardware path
 *   memoryBytes()            solver memory in use (the benchmark reports it)
 *   threaded                 true when the steps run off the page's thread and frames arrive later
 *   destroy(), lost          lost = { message } asks the page to rebuild the solver
 *
 * Drawing is not the solver's business: CPU-side solvers hand their cell
 * fields to LBM.CanvasFieldRenderer (render-canvas.js), the WebGPU solver
 * draws with its own render pass.
 */
'use strict';
(function (L) {
  class Solver {
    constructor(method, backend, nx, ny) {
      this.method = method; this.backend = backend;
      this.nx = nx; this.ny = ny; this.N = nx * ny;
      this.geo = null; this.sp = null;
      this.lost = null; this.threaded = false;
      this.grid = null; this.samples = null; this.sampleVersion = 0;
      this.lastElapsed = 0; this.lastSteps = 0;
      this.info = { dt: 1, iters: 0 };
    }

    /* Name of the hardware path, for the read-outs. */
    get label() { return L.BACKENDS[this.backend].label; }

    setGeometry(geo) { this.geo = geo; }
    setParams(sp) { this.sp = sp; }

    setSampling(grid) {
      this.grid = grid;
      this.samples = grid ? new Float32Array(2 * grid.n) : null;
      this.sampleVersion++;
    }

    /* Start state shared by all solvers: fluid at rest plus a small transverse
     * velocity bump just behind object 1 to break the symmetry. */
    startBump() {
      var geo = this.geo, sp = this.sp;
      return {
        amp: geo.hasBody ? L.MODEL.perturbAmp * sp.uIn : 0,
        xb: geo.cx0 + geo.Lcells, yb: geo.cy0, sig2: 2 * geo.Lcells * geo.Lcells,
      };
    }

    reset() { throw new Error('reset() is not implemented'); }
    frame() { throw new Error('frame() is not implemented'); }
    pollForces() { return null; }
    sync() { return Promise.resolve(); }
    memoryBytes() { return 0; }
    destroy() {}

    /* Velocity at the vector sample points, from cell fields (zero inside solids). */
    sampleCells(mac, mask) {
      var g = this.grid, out = this.samples;
      if (!g || !out) return;
      var nx = this.nx, N = this.N;
      for (var j = 0; j < g.nsy; j++) {
        for (var i = 0; i < g.nsx; i++) {
          var k = j * g.nsx + i, c = (g.offy + j * g.stride) * nx + g.offx + i * g.stride;
          var solid = mask[c] & 1;
          out[2 * k] = solid ? 0 : mac[N + c]; out[2 * k + 1] = solid ? 0 : mac[2 * N + c];
        }
      }
      this.sampleVersion++;
    }
  }

  L.Solver = Solver;
})(window.LBM);
