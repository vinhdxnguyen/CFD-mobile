/*
 * Adapter for tools/bench.js: the solvers as the page runs them, through
 * LBM.BACKENDS and the solver classes, with the kernel on the calling thread
 * (Node has no page worker) and no time budget, so every machine does the same steps.
 *
 *   PF_BACKEND=js      the JavaScript lattice Boltzmann fallback instead of WebAssembly
 *   PF_WASM=plain      the WebAssembly build without SIMD
 *   PF_TOL, PF_DTMAX   override the finite volume pressure tolerance and largest time step
 *   PF_KERNEL=FILE     run this .wasm file instead of the build in js/ (to compare two builds)
 */
'use strict';
const plain = process.env.PF_WASM === 'plain', js = process.env.PF_BACKEND === 'js';
exports.files = ['js/config.js', 'js/sketch.js', 'js/geometry.js', 'js/solver-base.js', 'js/render-canvas.js', 'js/kernel-host.js',
  'js/solver-kernel.js', 'js/lbm-cpu.js', 'js/solvers.js', plain ? 'js/kernel-wasm.js' : 'js/kernel-wasm-simd.js'];
exports.make = async function (L, method, nx, ny) {
  const M = L.MODEL;
  M.cpuBudgetMs = 1e9;
  if (process.env.PF_KERNEL && L.KERNEL_WASM) L.KERNEL_WASM = require('fs').readFileSync(process.env.PF_KERNEL).toString('base64');
  if (process.env.PF_TOL) M.fvm.tol = +process.env.PF_TOL;
  if (process.env.PF_DTMAX) M.fvm.dtMax = +process.env.PF_DTMAX;
  const id = method === 'fvm' ? 'wasm-fvm' : js ? 'js' : 'wasm-lb';
  const s = await L.BACKENDS[id].create(null, nx, ny);
  return {
    solver: s,
    label: L.SOLVERS[method].short + ', ' + (process.env.PF_KERNEL ? 'kernel file ' + require('path').basename(process.env.PF_KERNEL) : plain ? s.label.replace(' SIMD', '') : s.label) + ' (after)',
    setCase(g, p) { s.setGeometry(g); s.setParams(p); },
    setDrive(p) { s.setParams(p); },
    reset() { s.reset(); },
    advance(amount) { const n = s.frame(amount, null); return { steps: n, time: s.lastElapsed }; },
    forces() { return s.pollForces(); },
    mac() { return s.mac; },
    iters() { return s.info.iters; },
    bytes() { return s.memoryBytes(); },
  };
};
