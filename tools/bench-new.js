/* Adapter for tools/bench.js: drives the WebAssembly kernels directly (temporary, until the host class exists). */
'use strict';
const plain = process.env.PF_WASM === 'plain';
exports.files = ['js/config.js', 'js/sketch.js', 'js/geometry.js', plain ? 'js/kernel-wasm.js' : 'js/kernel-wasm-simd.js'];
exports.make = async function (L, method, nx, ny) {
  const N = nx * ny, M = L.MODEL;
  const bytes = Buffer.from(L.KERNEL_WASM, 'base64');
  const ex = (await WebAssembly.instantiate(bytes, {})).instance.exports;
  if (!ex.init(method === 'fvm' ? 1 : 0, nx, ny)) throw new Error('init failed');
  const view = (Ctor, ptr, len) => new Ctor(ex.memory.buffer, ptr, len);
  const mac = new Float32Array(3 * N);
  let geo = null, sp = null;
  const params = (p) => {
    const F = M.fvm;
    view(Float64Array, ex.params_ptr(), 10).set([p.uIn, p.drive, p.nu, p.cs2, p.spongeTau, F.cfl, process.env.PF_DTMAX ? +process.env.PF_DTMAX : F.dtMax, process.env.PF_TOL ? +process.env.PF_TOL : F.tol, F.maxIter, F.spongeNuMax]);
    ex.apply_params();
  };
  const pull = () => { ex.fill_macro(); mac.set(view(Float32Array, ex.mac_ptr(), 3 * N)); };
  let iters = 0;
  return {
    ex,
    label: (method === 'fvm' ? 'FVM' : 'LB') + ', WebAssembly' + (plain ? '' : ' SIMD') + ' (after)',
    setCase(g, p) {
      geo = g; sp = p;
      view(Uint32Array, ex.mask_ptr(), N).set(g.mask);
      view(Float32Array, ex.aux_ptr(), 3 * N).set(g.aux);
      const m = g.modes;
      ex.set_geometry(m[0], m[1], m[2], m[3]);
      params(p);
    },
    setDrive(p) { params(p); },
    reset() {
      const amp = geo.hasBody ? M.perturbAmp * sp.uIn : 0;
      ex.reset(amp, geo.cx0 + geo.Lcells, geo.cy0, 2 * geo.Lcells * geo.Lcells);
      pull();
    },
    advance(amount) {
      const t = ex.advance(amount, 1e9), n = ex.last_steps();
      iters = n ? ex.stat(0) / n : 0;
      if (t < 0) { mac[geo.probe] = NaN; return { steps: n, time: amount }; }
      pull();
      return { steps: n, time: t };
    },
    forces() {
      const w = ex.force(2);
      const r = { fx: w > 0 ? ex.force(0) / w : 0, fy: w > 0 ? ex.force(1) / w : 0, n: w > 0 ? 1 : 0, rho: mac[geo.probe] };
      ex.clear_forces();
      return r;
    },
    mac() { return mac; },
    iters() { return iters; },
    bytes() { return ex.memory.buffer.byteLength + mac.byteLength; },
  };
};
