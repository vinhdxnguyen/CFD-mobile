#!/usr/bin/env node
/*
 * CFD-mobile: run two builds of the solver kernels side by side and compare them.
 *
 *   node tools/compare.js --a OLD.wasm --b NEW.wasm [--ny 96] [--tstar 3] [--only NAME;...] [--method lb|fvm] [--tol 1e-3] [--ptol 0.05] [--tola TOL]
 *
 * Every scene of the app, with both methods, plus sketch-style cases with
 * periodic and zero-gradient edges, is set up the way the page does it (the
 * same geometry code, start-up ramp and parameters) and stepped by both
 * builds on the same schedule. For each case it prints the largest difference
 * in density and in velocity (relative to U) over all cells, the difference in
 * the mean force, the time per step of each build and the kernel memory.
 * Exit code 1 if a run diverges, the step counts differ, the velocity differs by
 * more than --tol (default 1e-3, relative to U), Cd or Cl by more than ten times
 * that, or the pressure coefficient by more than --ptol (default 0.05: the
 * pressure solve stops at a residual, which fixes the pressure level of a duct
 * only to a few hundredths of Cp; compare a run with --tola 1e-7).
 * --only takes scene or case names separated by semicolons.
 * With one build (--a only) it prints the timings alone. --tola sets the pressure
 * tolerance of build A alone (config.js fvm.tol otherwise): a tightly solved A
 * shows how far the normal tolerance lets the fields move.
 */
'use strict';
const fs = require('fs'), path = require('path'), vm = require('vm');
const { performance } = require('perf_hooks');

const args = {};
process.argv.slice(2).forEach((a, i, all) => { if (a.startsWith('--')) args[a.slice(2)] = all[i + 1] && !all[i + 1].startsWith('--') ? all[i + 1] : true; });
const root = path.join(__dirname, '..');
globalThis.window = globalThis; globalThis.self = globalThis;
['js/config.js', 'js/sketch.js', 'js/geometry.js'].forEach((f) => vm.runInThisContext(fs.readFileSync(path.join(root, f), 'utf8'), { filename: f }));
const L = globalThis.LBM, M = L.MODEL;

const ny = +(args.ny || 96), nx = Math.round(M.aspect * ny), N = nx * ny;
const tEnd = +(args.tstar || 3), tol = +(args.tol || 1e-3), ptol = +(args.ptol || 0.05);

/* Cases: every scene, then edge variants on the wind tunnel and the sketch scene. */
const CASES = Object.keys(L.SCENES).map((scene) => ({ name: scene, scene, edges: null }));
CASES.push({ name: 'external, periodic top and bottom', scene: 'external', edges: { B: 'periodic', T: 'periodic' } });
CASES.push({ name: 'external, zero-gradient outflow', scene: 'external', edges: { R: 'zerograd' } });
CASES.push({ name: 'external, no-slip top and bottom', scene: 'external', edges: { B: 'noslip', T: 'noslip' } });
CASES.push({ name: 'tubebank, periodic top and bottom, zero-gradient outflow', scene: 'tubebank', edges: { B: 'periodic', T: 'periodic', R: 'zerograd' } });
CASES.push({ name: 'external, no eddy viscosity', scene: 'external', edges: null, set: { cs: 0 } });

function buildCase(c, method) {
  const p = {};
  L.PARAMS.forEach((d) => { p[d.key] = d.def; });
  const objs = L.applyScene(p, c.scene);
  if (c.edges) Object.keys(c.edges).forEach((id) => { p[L.edgeKeys(id).bc] = c.edges[id]; });
  if (c.set) Object.assign(p, c.set);
  p.method = method;
  const geo = L.buildGeometry(nx, ny, p, objs, null);
  const sp = L.deriveSim(p, geo);
  return { geo, sp };
}

function params(sp, ptol) {
  const F = M.fvm;
  return Float64Array.of(sp.uIn, sp.drive, sp.nu, sp.cs2, sp.spongeTau, F.cfl, F.dtMax, ptol || F.tol, F.maxIter, F.spongeNuMax);
}

async function kernel(file, kind) {
  const { instance } = await WebAssembly.instantiate(fs.readFileSync(file), {});
  const ex = instance.exports;
  if (!ex.init(kind, nx, ny)) throw new Error('init failed');
  return ex;
}

/* Run one build through a case; returns the final fields and the totals. */
async function run(file, c, method, ptol) {
  const kind = method === 'fvm' ? 1 : 0;
  const { geo, sp } = buildCase(c, method);
  const ex = await kernel(file, kind);
  const view = (Ctor, ptr, len) => new Ctor(ex.memory.buffer, ptr, len);
  view(Uint32Array, ex.mask_ptr(), N).set(geo.mask);
  view(Float32Array, ex.aux_ptr(), 3 * N).set(geo.aux);
  let t0 = performance.now();
  ex.set_geometry(geo.modes[0], geo.modes[1], geo.modes[2], geo.modes[3]);
  const setupMs = performance.now() - t0;
  sp.drive = L.rampFactor(0);
  view(Float64Array, ex.params_ptr(), 10).set(params(sp, ptol)); ex.apply_params();
  ex.reset(geo.hasBody ? M.perturbAmp * sp.uIn : 0, geo.cx0 + geo.Lcells, geo.cy0, 2 * geo.Lcells * geo.Lcells);
  ex.clear_forces();
  const amount = kind ? 40 : 10;
  let tStar = 0, steps = 0, ms = 0, iters = 0, fx = 0, fy = 0, fw = 0, ok = true;
  while (tStar < tEnd) {
    if (sp.drive < 1) { sp.drive = L.rampFactor(tStar); view(Float64Array, ex.params_ptr(), 10).set(params(sp, ptol)); ex.apply_params(); }
    t0 = performance.now();
    const t = ex.advance(amount, 1e9);
    ms += performance.now() - t0;
    if (!(t > 0)) { ok = false; break; }
    steps += ex.last_steps(); iters += ex.stat(0);
    tStar += (t * sp.uIn) / geo.Lcells;
    if (tStar > 0.5 * tEnd) { fx += ex.force(0); fy += ex.force(1); fw += ex.force(2); }
    ex.clear_forces();
  }
  ex.fill_macro();
  const mac = new Float32Array(view(Float32Array, ex.mac_ptr(), 3 * N));
  const q = 0.5 * sp.uIn * sp.uIn * geo.Lcells;
  return {
    ok, mac, steps, iters, msPerStep: ms / Math.max(steps, 1), setupMs, bytes: ex.memory.buffer.byteLength, uIn: sp.uIn,
    cd: fw ? fx / fw / q : 0, cl: fw ? fy / fw / q : 0,
  };
}

function diff(a, b, uIn) {
  let dr = 0, du = 0;
  for (let k = 0; k < N; k++) {
    dr = Math.max(dr, Math.abs(a[k] - b[k]));
    du = Math.max(du, Math.abs(a[N + k] - b[N + k]), Math.abs(a[2 * N + k] - b[2 * N + k]));
  }
  // density to pressure coefficient: p = (rho - 1) / 3, Cp = p / (U^2 / 2)
  return { dr, du: du / uIn, dcp: dr / (1.5 * uIn * uIn) };
}

(async () => {
  if (!args.a) { console.error('usage: node tools/compare.js --a OLD.wasm [--b NEW.wasm] [--ny 96] [--tstar 3]'); process.exit(2); }
  const only = args.only ? String(args.only).split(';').map((s) => s.trim()) : null;
  const methods = args.method ? [args.method] : ['lb', 'fvm'];
  let worst = 0, worstCp = 0, worstF = 0, bad = 0;
  console.log('grid ' + nx + 'x' + ny + ', to t* = ' + tEnd);
  for (const c of CASES) {
    if (only && only.indexOf(c.name) < 0 && only.indexOf(c.scene) < 0) continue;
    for (const method of methods) {
      const a = await run(args.a, c, method, +args.tola || 0);
      let line = (method + ' ' + c.name).padEnd(64) + ' steps ' + String(a.steps).padStart(6) + '  ' + a.msPerStep.toFixed(3) + ' ms/step';
      if (method === 'fvm') line += '  it ' + (a.iters / Math.max(a.steps, 1)).toFixed(2);
      if (args.b) {
        const b = await run(args.b, c, method);
        const d = diff(a.mac, b.mac, a.uIn);
        const dc = Math.max(Math.abs(a.cd - b.cd), Math.abs(a.cl - b.cl));
        const fail = !a.ok || !b.ok || a.steps !== b.steps || !(d.du <= tol) || !(d.dcp <= ptol) || !(dc <= 10 * tol);
        worst = Math.max(worst, d.du); worstCp = Math.max(worstCp, d.dcp); worstF = Math.max(worstF, dc); if (fail) bad++;
        line += ' -> ' + b.msPerStep.toFixed(3) + (method === 'fvm' ? '  it ' + (b.iters / Math.max(b.steps, 1)).toFixed(2) : '') + '  steps ' + b.steps
          + '  d rho ' + d.dr.toExponential(1) + '  d Cp ' + d.dcp.toExponential(1) + '  d u/U ' + d.du.toExponential(1) + '  d Cd,Cl ' + dc.toExponential(1)
          + '  MB ' + (a.bytes / 1048576).toFixed(1) + ' -> ' + (b.bytes / 1048576).toFixed(1) + (fail ? '  DIFFERENT' : '');
      } else { line += '  set-up ' + a.setupMs.toFixed(1) + ' ms  MB ' + (a.bytes / 1048576).toFixed(1) + (a.ok ? '' : '  DIVERGED'); if (!a.ok) bad++; }
      console.log(line);
    }
  }
  if (args.b) console.log('largest difference: velocity ' + worst.toExponential(2) + ' U, Cp ' + worstCp.toExponential(2) + ', Cd or Cl ' + worstF.toExponential(2) + (bad ? ', ' + bad + ' case(s) outside the tolerance' : ', all within the tolerance'));
  process.exit(bad ? 1 : 0);
})().catch((e) => { console.error(e); process.exit(1); });
