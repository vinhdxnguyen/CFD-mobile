#!/usr/bin/env node
/*
 * Pocket Flow 2D: solver benchmark and regression numbers, in Node (no browser).
 *
 *   node tools/bench.js [--impl new|legacy] [--root DIR] [--case NAME] [--out FILE]
 *
 * Runs a fixed list of cases the way the page does (the same start-up ramp, the
 * same amount of lattice time per frame) and prints, for each: the time per
 * step, cell updates per second, memory, mean Cd and Cl, the flow rate through
 * a column and a few field values. `--impl legacy --root <checkout of the old
 * main branch>` measures the code before the solver refactor, for comparison.
 */
'use strict';
const fs = require('fs'), path = require('path'), vm = require('vm');
const { performance } = require('perf_hooks');

const args = {};
process.argv.slice(2).forEach((a, i, all) => { if (a.startsWith('--')) args[a.slice(2)] = all[i + 1] && !all[i + 1].startsWith('--') ? all[i + 1] : true; });
const impl = args.impl || 'new';
const root = path.resolve(args.root || path.join(__dirname, '..'));

const CASES = [
  // name, scene, method, ny, run to t·U/L, averaging window start
  { name: 'cyl-lb-96', scene: 'external', method: 'lb', ny: 96, tEnd: 30, tAvg: 15 },
  { name: 'cyl-fvm-96', scene: 'external', method: 'fvm', ny: 96, tEnd: 30, tAvg: 15 },
  { name: 'baffles-lb-96', scene: 'baffles', method: 'lb', ny: 96, tEnd: 4, tAvg: 3 },
  { name: 'baffles-fvm-96', scene: 'baffles', method: 'fvm', ny: 96, tEnd: 4, tAvg: 3 },
  { name: 'ubend-fvm-96', scene: 'ubend', method: 'fvm', ny: 96, tEnd: 6, tAvg: 4 },
  { name: 'cyl-lb-200', scene: 'external', method: 'lb', ny: 200, tEnd: 4, tAvg: 3 },
  { name: 'cyl-fvm-200', scene: 'external', method: 'fvm', ny: 200, tEnd: 4, tAvg: 3 },
];

function loadPage(files) {
  // Loaded into Node's own global scope, as classic scripts are in a page: a separate vm context makes plain JavaScript loops several times slower than a browser runs them.
  globalThis.window = globalThis; globalThis.self = globalThis;
  files.forEach((f) => vm.runInThisContext(fs.readFileSync(path.join(root, f), 'utf8'), { filename: f }));
  return globalThis.LBM;
}

/* Adapters: make(L, method, nx, ny) -> { setCase(geo, sp), setDrive(sp), reset(), advance(amount) -> {steps, time}, forces(), mac(), bytes(), stats() } */
const ADAPTERS = {
  legacy: {
    files: ['js/config.js', 'js/sketch.js', 'js/geometry.js', 'js/lbm-cpu.js', 'js/fvm-wasm.js', 'js/lbm-fvm.js', 'js/solvers.js'],
    async make(L, method, nx, ny) {
      L.MODEL.cpuBudgetMs = 1e9; // no early exit: the same steps on every machine
      const s = method === 'fvm' ? await L.FvmSolver.create(null, nx, ny) : new L.CpuSolver(null, nx, ny);
      let geo = null, sp = null;
      return {
        label: method === 'fvm' ? 'FVM, WebAssembly (before)' : 'LB, JavaScript (before)',
        setCase(g, p) { geo = g; sp = p; s.setGeometry(g); s.setParams(p); },
        setDrive(p) { s.setParams(p); },
        reset() { s.reset(method === 'fvm' ? null : L.initialPopulations(geo, sp)); },
        advance(amount) { const n = s.frame(amount, null); return { steps: n, time: method === 'fvm' ? s.lastElapsed : n }; },
        forces() { return s.pollForces(); },
        mac() { return s.mac; },
        iters() { return s.lastIters || 0; },
        bytes() {
          if (method === 'fvm') return s.ex.memory.buffer.byteLength + s.mac.byteLength + s.tcell.byteLength;
          return s.fa.byteLength + s.fb.byteLength + s.mac.byteLength + s.tcell.byteLength + geo.mask.byteLength + geo.aux.byteLength;
        },
      };
    },
  },
  new: {
    files: null, // filled in by tools/bench-new.js
  },
};
if (impl === 'new') Object.assign(ADAPTERS.new, require('./bench-new.js'));

function sceneCase(L, scene) {
  const p = {};
  L.PARAMS.forEach((d) => { p[d.key] = d.def; });
  const objs = L.applyScene(p, scene);
  return { p, objs };
}

async function runCase(L, A, c) {
  const M = L.MODEL, ny = c.ny, nx = Math.round(M.aspect * ny), N = nx * ny;
  const { p, objs } = sceneCase(L, c.scene);
  p.method = c.method;
  const geo = L.buildGeometry(nx, ny, p, objs, null);
  const sp = L.deriveSim(p, geo);
  const s = await A.make(L, c.method, nx, ny);
  sp.drive = L.rampFactor(0);
  s.setCase(geo, sp); s.reset();
  const amount = c.method === 'fvm' ? 40 : 10; // lattice time units per frame, as the page asked for before the refactor
  let tStar = 0, steps = 0, time = 0, ms = 0, itSum = 0, frames = 0;
  let fx = 0, fy = 0, fn = 0;
  const q = 0.5 * sp.uIn * sp.uIn * geo.Lcells;
  const marks = [];
  while (tStar < c.tEnd) {
    if (sp.drive < 1) { sp.drive = L.rampFactor(tStar); s.setDrive(sp); }
    const t0 = performance.now();
    const r = s.advance(amount);
    ms += performance.now() - t0;
    if (!r.steps) throw new Error('no progress in ' + c.name);
    steps += r.steps; time += r.time; tStar += (r.time * sp.uIn) / geo.Lcells; frames++;
    itSum += s.iters() * r.steps;
    const f = s.forces();
    if (f && !isFinite(f.rho)) throw new Error(c.name + ' diverged at t* = ' + tStar.toFixed(2));
    if (f && f.n && tStar >= c.tAvg) { fx += f.fx; fy += f.fy; fn++; }
    if (marks.length < 2 && tStar >= (marks.length + 1) * c.tEnd / 2 - 1e-9) marks.push({ tStar, ms, steps, time });
  }
  const mac = s.mac();
  // flow rate through the column at 3/4 of the length, relative to U x (fluid cells in that column)
  const xc = Math.floor(0.75 * nx); let qsum = 0, open = 0;
  for (let y = 0; y < ny; y++) { const k = y * nx + xc; if (!(geo.mask[k] & 1)) { qsum += mac[N + k]; open++; } }
  const probes = [[0.3, 0.5], [0.5, 0.5], [0.5, 0.3], [0.7, 0.6], [0.85, 0.5]].map(([a, b]) => {
    const k = Math.floor(b * ny) * nx + Math.floor(a * nx);
    return [mac[k], mac[N + k] / sp.uIn, mac[2 * N + k] / sp.uIn].map((v) => +v.toFixed(5));
  });
  let ke = 0; for (let k = 0; k < N; k++) ke += mac[N + k] * mac[N + k] + mac[2 * N + k] * mac[2 * N + k];
  return {
    name: c.name, label: s.label, grid: nx + 'x' + ny, cells: N, steps, latticeTime: +time.toFixed(1), tStar: +tStar.toFixed(3),
    seconds: +(ms / 1000).toFixed(2), msPerStep: +(ms / steps).toFixed(3),
    cellUpdatesPerSec: Math.round((N * time) / (ms / 1000)), stepsCellsPerSec: Math.round((N * steps) / (ms / 1000)),
    secondsPerCrossing: +((nx / sp.uIn) / (time / (ms / 1000))).toFixed(1),
    itersPerStep: +(itSum / steps).toFixed(2), bytes: s.bytes(), bytesPerCell: Math.round(s.bytes() / N),
    cd: fn ? +(fx / fn / q).toFixed(4) : null, cl: fn ? +(fy / fn / q).toFixed(4) : null,
    flowRate: +(qsum / (sp.uIn * open)).toFixed(4), kineticEnergy: +(ke / (N * sp.uIn * sp.uIn)).toFixed(5), probes,
    half: marks[0] ? { seconds: +(marks[0].ms / 1000).toFixed(2), steps: marks[0].steps } : null,
  };
}

(async () => {
  const A = ADAPTERS[impl];
  const L = loadPage(A.files);
  const only = args.case ? String(args.case).split(',') : null;
  const out = [];
  for (const c of CASES) {
    if (only && only.indexOf(c.name) < 0) continue;
    const r = await runCase(L, A, c);
    out.push(r);
    console.log(JSON.stringify(r));
  }
  if (args.out) fs.writeFileSync(args.out, JSON.stringify({ impl, node: process.version, date: new Date().toISOString(), results: out }, null, 1));
})().catch((e) => { console.error(e); process.exit(1); });
