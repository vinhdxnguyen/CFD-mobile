#!/usr/bin/env node
/*
 * Pocket Flow 2D: page smoke test in Node with jsdom (no browser, no GPU).
 *
 *   npm install jsdom          (once, anywhere on Node's module path)
 *   node tools/smoke.js
 *
 * Loads index.html the way a browser would from file://, with a stand-in
 * canvas, and checks that the page starts, steps, restarts and switches
 * between solvers in each of these settings:
 *   worker      WebAssembly kernels in a background worker (Node worker threads stand in for page workers)
 *   no-worker   the browser has no workers: kernels on the page's thread
 *   deaf        the worker never answers: fall back to the page's thread after the start-up wait
 *   crash       the worker dies mid-run: the page rebuilds the solver
 *   mute        the worker stops answering mid-run: the same, once the wait for a reply runs out
 *   no-wasm     the browser has no WebAssembly: JavaScript lattice Boltzmann
 */
'use strict';
const path = require('path'), threads = require('worker_threads');
const { JSDOM, VirtualConsole } = require('jsdom');
const root = path.join(__dirname, '..');
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

function fakeContext(stats) {
  const base = {
    createImageData: (w, h) => ({ width: w, height: h, data: new Uint8ClampedArray(4 * w * h) }),
    putImageData: (img) => { stats.draws++; stats.last = img; },
    measureText: () => ({ width: 0 }),
    createLinearGradient: () => ({ addColorStop() {} }),
  };
  return new Proxy(base, { get: (t, k) => (k in t ? t[k] : (t[k] = () => {})), set: (t, k, v) => { t[k] = v; return true; } });
}

/* A page Worker made from a Blob URL, run on a Node worker thread. */
function workerClass(window, mode, live) {
  const blobs = new Map();
  window.URL.createObjectURL = (blob) => { const u = 'blob:test/' + blobs.size; blobs.set(u, blob); return u; };
  window.URL.revokeObjectURL = () => {};
  const shim = "const { parentPort } = require('worker_threads'); const performance = require('perf_hooks').performance;" +
    'var onmessage = null; const postMessage = (m, t) => parentPort.postMessage(m, t || []);' +
    "parentPort.on('message', (d) => { if (onmessage) onmessage({ data: d }); });";
  return class FakeWorker {
    constructor(url) {
      this.onmessage = null; this.onerror = null; this.sent = 0; this.got = 0;
      const blob = blobs.get(url);
      this.ready = blob.text().then((src) => {
        if (this.dead) return null;
        const w = new threads.Worker(shim + src, { eval: true });
        w.on('message', (d) => { if (mode === 'deaf' || (mode === 'mute' && ++this.got > 40)) return; if (this.onmessage) this.onmessage({ data: d }); });
        w.on('error', (e) => { if (this.onerror) this.onerror({ message: e.message }); });
        live.add(w);
        return w;
      });
    }
    postMessage(m, t) {
      this.sent++;
      this.ready.then((w) => {
        if (!w) return;
        w.postMessage(m, t || []);
        if (mode === 'crash' && this.sent === 40) { w.terminate(); live.delete(w); if (this.onerror) this.onerror({ message: 'test: the worker was killed' }); }
      });
    }
    terminate() { this.dead = true; this.ready.then((w) => { if (w) { w.terminate(); live.delete(w); } }); }
  };
}

async function runPage(mode) {
  const stats = { draws: 0, last: null }, errors = [], live = new Set();
  const vc = new VirtualConsole();
  vc.on('jsdomError', (e) => errors.push(e.message));
  vc.on('error', (...a) => errors.push(a.join(' ')));
  const dom = await JSDOM.fromFile(path.join(root, 'index.html'), {
    runScripts: 'dangerously', resources: 'usable', pretendToBeVisual: true, virtualConsole: vc,
    beforeParse(window) {
      window.HTMLCanvasElement.prototype.getContext = function (kind) {
        if (kind !== '2d') return null;
        return this._ctx || (this._ctx = fakeContext(stats));
      };
      // The page's typed arrays must be Node's own, so they can cross to a worker thread and into WebAssembly.
      ['Float32Array', 'Float64Array', 'Uint32Array', 'Int32Array', 'Int16Array', 'Uint8Array', 'Uint8ClampedArray', 'ArrayBuffer', 'Promise'].forEach((k) => { window[k] = globalThis[k]; });
      window.WebAssembly = mode === 'no-wasm' ? undefined : WebAssembly;
      window.performance.now = () => require('perf_hooks').performance.now();
      if (mode !== 'no-worker' && mode !== 'no-wasm') { window.Worker = workerClass(window, mode, live); window.Blob = Blob; }
    },
  });
  const window = dom.window;
  const until = async (what, test, ms) => {
    const t0 = Date.now();
    while (!test()) {
      if (Date.now() - t0 > ms) throw new Error(mode + ': timed out waiting for ' + what + (errors.length ? ' (' + errors.join('; ') + ')' : ''));
      await sleep(25);
    }
  };
  await until('the page scripts', () => window.LBM && window.LBM.app && window.LBM.MODEL, 5000);
  const L = window.LBM, S = L.app.state, text = (id) => window.document.getElementById(id).textContent;
  if (mode === 'deaf') L.MODEL.workerStartMs = 300;
  if (mode === 'mute') L.MODEL.workerReplyMs = 2000;
  const log = [];
  const check = (cond, msg) => { if (!cond) throw new Error(mode + ': ' + msg + (errors.length ? ' (' + errors.join('; ') + ')' : '')); };
  const settled = () => S.solver && !S.busy;
  const runTo = async (t, ms) => {
    const steps0 = S.steps;
    await until('t·U/L = ' + t, () => settled() && S.tStar >= t, ms);
    check(S.steps > steps0 || S.tStar >= t, 'no steps were taken');
    check(!S.unstable, 'the run diverged');
  };

  // 1. Default case: lattice Boltzmann, grid on Auto (the speed test runs), cylinder scene.
  await until('the first solver', settled, 15000);
  const first = text('st-backend');
  log.push(first);
  if (mode === 'no-wasm') check(/^LB · JavaScript/.test(first), 'expected the JavaScript solver, got ' + first);
  else check(/^LB · WebAssembly/.test(first), 'expected WebAssembly, got ' + first);
  if (mode === 'worker') check(S.solver.threaded === true, 'expected a background worker');
  if (mode === 'no-worker' || mode === 'deaf') check(S.solver.threaded === false && /page thread/.test(first), 'expected the page thread');
  await runTo(0.3, 20000);
  if (mode === 'crash' || mode === 'mute') { // the stand-in worker is killed after its 40th message, or goes silent after its 40th answer
    await until('the restart after the worker died', () => settled() && /stopped/.test(S.notice || ''), 20000);
    check(S.solver.threaded === false, 'after a crash the solver should run on the page thread');
    log.push('note: ' + S.notice);
    await runTo(S.tStar + 0.2, 20000);
  }
  check(stats.draws > 0, 'nothing was drawn');
  const px = stats.last.data;
  let lit = 0; for (let i = 0; i < px.length; i += 4) if (px[i + 3] === 255 && (px[i] || px[i + 1] || px[i + 2])) lit++;
  check(lit > px.length / 8, 'the picture is mostly empty');

  // 2. A fixed grid, vectors on, a burst of geometry edits, then a restart.
  L.app.setParam('ny', '64');
  await until('the 64-cell grid', () => settled() && S.ny === 64, 10000);
  L.app.setParam('vectors', 'medium');
  await runTo(0.5, 20000);
  check(S.solver.samples && S.solver.samples.some((v) => v !== 0), 'no velocity vectors');
  for (let i = 0; i < 6; i++) { L.app.setParam('Re', 100 + 10 * i); L.app.setParam('profile', i % 2 ? 'uniform' : 'parabolic'); }
  await runTo(S.tStar + 0.2, 20000);
  window.document.getElementById('btn-reset').click();
  check(S.tStar === 0, 'reset did not zero the time');
  await runTo(2.6, 60000);
  check(S.hist.length > 0 && isFinite(S.hist[S.hist.length - 1].cd), 'no force history after the ramp');
  log.push('LB Cd sample ' + S.hist[S.hist.length - 1].cd.toFixed(3));

  // 3. Pause: no steps and no redraws while paused.
  window.document.getElementById('btn-play').click();
  await sleep(300);
  const s0 = S.steps, d0 = stats.draws;
  await sleep(300);
  check(S.steps === s0, 'steps were taken while paused');
  check(stats.draws === d0, 'the field was redrawn while paused (' + (stats.draws - d0) + ' times)');
  window.document.getElementById('btn-play').click();

  // 4. Finite volume on another scene.
  L.app.setParam('scene', 'baffles');
  L.app.setParam('method', 'fvm');
  await until('the finite volume solver', () => settled() && S.method === (mode === 'no-wasm' ? 'lb' : 'fvm'), 15000);
  await runTo(0.5, 60000);
  await sleep(700); // let the read-outs refresh
  log.push(text('st-backend') + ' | ' + text('st-tau-name') + ' ' + text('st-tau') + ' | ' + text('st-speed'));
  if (mode !== 'no-wasm') check(/^FVM · WebAssembly/.test(text('st-backend')), 'expected FVM on WebAssembly, got ' + text('st-backend'));
  else check(/could not start here/.test(text('warnings')), 'no note about the fallback');

  // 5. Back to lattice Boltzmann on the CPU path the user can pick.
  L.app.setParam('method', 'lb');
  L.app.setParam('backend', 'js');
  await until('the JavaScript solver', () => settled() && S.backend === 'js', 15000);
  await runTo(0.2, 60000);
  log.push(text('st-backend'));

  check(!errors.length, 'page errors: ' + errors.join('; '));
  const mem = S.solver.memoryBytes();
  window.close();
  live.forEach((w) => w.terminate());
  return log.concat('memory of the last solver ' + (mem / 1e6).toFixed(1) + ' MB');
}

(async () => {
  const modes = process.argv[2] ? process.argv[2].split(',') : ['worker', 'no-worker', 'deaf', 'crash', 'mute', 'no-wasm'];
  for (const mode of modes) {
    const t0 = Date.now();
    const log = await runPage(mode);
    console.log('ok  ' + mode.padEnd(10) + ((Date.now() - t0) / 1000).toFixed(1) + ' s\n      ' + log.join('\n      '));
  }
  process.exit(0);
})().catch((e) => { console.error('FAIL ' + e.message); process.exit(1); });
