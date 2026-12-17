/*
 * Pocket Flow 2D: host of the WebAssembly solver kernels.
 *
 * LBM.kernelHost(send) wraps one kernel of the Rust library in core/ (lattice
 * Boltzmann or finite volume) behind two messages. It normally runs in a
 * background worker, so time stepping never blocks the page; the same
 * function runs on the page's own thread where workers are not available.
 * It must stay self-contained (no names from outside its body): the worker
 * is built from its source text.
 *
 * Messages in (see LBM.KernelSolver in solver-kernel.js):
 *   { t: 'init', bytes, kind, nx, ny }      kind 0 lattice Boltzmann, 1 finite volume
 *   { t: 'run', id, run, geometry, params, reset, amount, budgetMs, buf }
 *       Every part is optional and they are applied in this order: geometry
 *       { mask, aux, modes }, params (the kernel's parameter slots), reset
 *       { amp, xb, yb, sig2 }, then up to `amount` lattice time units of time
 *       steps, stopping early once `budgetMs` has passed. `buf` hands a cell
 *       buffer back for reuse.
 * Messages out:
 *   { t: 'ready', ok, error, grid }   grid: the kernel loaded but could not set up this grid
 *   { t: 'frame', id, run, steps, time, iters, resid, ok, mac, buf, fx, fy, fw, bytes, levels, fluid }
 *       mac = rho | ux | uy per cell (null when nothing changed, then `buf`
 *       comes back unused); fx, fy are force sums with weight fw since the
 *       last frame; ok is false when the solution diverged.
 *   { t: 'error', id, error }
 */
'use strict';
(function (L) {
  L.kernelHost = function (send) {
    var ex = null, N = 0, kind = 0, fluid = 0;
    var msPerStep = 0; // running estimate, sets how many steps go between clock checks
    var CHUNK_MS = 4;
    var now = typeof performance === 'object' && performance.now ? function () { return performance.now(); } : function () { return Date.now(); };

    function view(Ctor, ptr, len) { return new Ctor(ex.memory.buffer, ptr, len); }

    function init(m) {
      var loaded = false;
      WebAssembly.instantiate(m.bytes, {}).then(function (r) {
        loaded = true;
        ex = r.instance.exports; kind = m.kind; N = m.nx * m.ny;
        if (!ex.init(kind, m.nx, m.ny)) throw new Error('no memory');
        send({ t: 'ready', ok: true });
      }).catch(function (e) {
        ex = null;
        // grid: the module itself loaded, so the failure is this grid's (its memory), not the place the kernel runs in
        send({ t: 'ready', ok: false, grid: loaded, error: loaded ? 'not enough memory for a ' + m.nx + ' × ' + m.ny + ' grid' : e && e.message ? e.message : String(e) });
      });
    }

    function run(m) {
      var changed = false, steps = 0, time = 0, iters = 0, ok = true;
      if (m.geometry) {
        var g = m.geometry;
        view(Uint32Array, ex.mask_ptr(), N).set(g.mask);
        view(Float32Array, ex.aux_ptr(), 3 * N).set(g.aux);
        fluid = ex.set_geometry(g.modes[0], g.modes[1], g.modes[2], g.modes[3]);
        changed = true;
      }
      if (m.params) {
        view(Float64Array, ex.params_ptr(), m.params.length).set(m.params);
        ex.apply_params();
      }
      if (m.reset) {
        ex.reset(m.reset.amp, m.reset.xb, m.reset.yb, m.reset.sig2);
        ex.clear_forces();
        changed = true;
      }
      if (m.amount > 0) {
        var t0 = now(), t1 = t0;
        while (time < m.amount) {
          var maxSteps = msPerStep > 0 ? Math.max(1, Math.floor(CHUNK_MS / msPerStep)) : 1;
          var t = ex.advance(m.amount - time, maxSteps), n = ex.last_steps();
          steps += n; iters += ex.stat(0);
          if (!(t >= 0)) { ok = false; break; }
          time += t;
          var t2 = now();
          if (n) {
            var ms = Math.max(t2 - t1, 0.02) / n;
            msPerStep = msPerStep > 0 ? 0.5 * (msPerStep + ms) : ms;
          } else break;
          t1 = t2;
          if (t2 - t0 >= m.budgetMs) break;
        }
        changed = true;
      }
      var out = {
        t: 'frame', id: m.id, run: m.run, steps: steps, time: time, iters: iters, resid: ex.stat(1), ok: ok, mac: null, buf: null,
        fx: ex.force(0), fy: ex.force(1), fw: ex.force(2),
        bytes: ex.memory.buffer.byteLength, levels: ex.stat(2), fluid: fluid,
      };
      ex.clear_forces();
      var transfer = [];
      if (changed) {
        ex.fill_macro();
        var mac = m.buf && m.buf.byteLength === 12 * N ? new Float32Array(m.buf) : new Float32Array(3 * N);
        mac.set(view(Float32Array, ex.mac_ptr(), 3 * N));
        out.mac = mac; transfer.push(mac.buffer);
      } else if (m.buf) { out.buf = m.buf; transfer.push(m.buf); }
      send(out, transfer);
    }

    return function (m) {
      if (m.t === 'init') { init(m); return; }
      if (!ex) return;
      try { run(m); } catch (e) {
        send({ t: 'error', id: m.id, error: e && e.message ? e.message : String(e) });
      }
    };
  };
})(window.LBM);
