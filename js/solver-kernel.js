/*
 * Pocket Flow 2D: solver that runs a WebAssembly kernel (lattice Boltzmann or
 * finite volume, from the Rust library in core/).
 *
 * The kernel lives behind LBM.kernelHost (kernel-host.js), normally in a
 * background worker, so time stepping does not block drawing or touch input.
 * Where a worker cannot start (some browsers refuse them on file:// pages),
 * the same host runs on the page's thread within the per-frame time budget.
 *
 * One request is in flight at a time. Geometry, parameter and restart changes
 * that arrive meanwhile are merged into the next request, so a burst of edits
 * costs one geometry set-up, and the picture always pairs a field with the
 * mask it was computed on.
 */
'use strict';
(function (L) {
  var M = L.MODEL;
  var BASE = (typeof document === 'object' && document.currentScript && document.currentScript.src || 'js/').replace(/[^/]*$/, '');
  // A module with one 128-bit SIMD instruction: valid only where WebAssembly SIMD is.
  var SIMD_TEST = new Uint8Array([0, 97, 115, 109, 1, 0, 0, 0, 1, 5, 1, 96, 0, 1, 123, 3, 2, 1, 0, 10, 10, 1, 8, 0, 65, 0, 253, 15, 253, 98, 11]);
  var kernelPromise = null;

  function loadScript(src) {
    return new Promise(function (resolve, reject) {
      var el = document.createElement('script');
      el.src = src;
      el.onload = function () { resolve(); };
      el.onerror = function () { reject(new Error(src + ' did not load')); };
      document.head.appendChild(el);
    });
  }

  function takeBytes() {
    var s = atob(L.KERNEL_WASM), b = new Uint8Array(s.length);
    for (var i = 0; i < s.length; i++) b[i] = s.charCodeAt(i);
    L.KERNEL_WASM = null; // the text copy is no longer needed
    if (!WebAssembly.validate(b)) throw new Error('this browser cannot run the solver module');
    return b;
  }

  /* The kernel module's bytes: the SIMD build where the browser has WebAssembly
   * SIMD, the plain build otherwise. Only the chosen build is downloaded. */
  L.loadKernel = function () {
    if (kernelPromise) return kernelPromise;
    if (typeof WebAssembly !== 'object') return Promise.reject(new Error('this browser has no WebAssembly'));
    var simd = false;
    try { simd = WebAssembly.validate(SIMD_TEST); } catch (e) { /* no SIMD */ }
    var get = function (file, isSimd) {
      var ready = L.KERNEL_WASM ? Promise.resolve() : loadScript(BASE + file);
      return ready.then(function () { return { bytes: takeBytes(), simd: isSimd }; });
    };
    kernelPromise = simd
      ? get('kernel-wasm-simd.js', true).catch(function () { return get('kernel-wasm.js', false); })
      : get('kernel-wasm.js', false);
    kernelPromise.catch(function () { kernelPromise = null; });
    return kernelPromise;
  };

  function workerChannel(onMessage, onError) {
    var src = "'use strict';var h=(" + L.kernelHost.toString() + ')(function(m,t){postMessage(m,t||[]);});onmessage=function(e){h(e.data);};';
    var url = URL.createObjectURL(new Blob([src], { type: 'text/javascript' }));
    var w = new Worker(url);
    w.onmessage = function (e) { onMessage(e.data); };
    w.onerror = function (e) {
      if (e && e.preventDefault) e.preventDefault();
      onError(new Error((e && e.message) || 'the background worker stopped'));
    };
    return {
      threaded: true,
      post: function (m, transfer) { w.postMessage(m, transfer || []); },
      close: function () { w.terminate(); URL.revokeObjectURL(url); },
    };
  }

  function localChannel(onMessage) {
    var h = L.kernelHost(function (m) { onMessage(m); });
    return { threaded: false, post: function (m) { h(m); }, close: function () {} };
  }

  class KernelSolver extends L.Solver {
    /* kind: 0 lattice Boltzmann, 1 finite volume. */
    static create(backend, kind, canvas, nx, ny) {
      if (KernelSolver.failures >= 3) return Promise.reject(new Error('the solver stopped repeatedly'));
      return L.loadKernel().then(function (k) {
        var s = new KernelSolver(backend, kind, canvas, nx, ny);
        s.simd = k.simd;
        return s._start(k.bytes).then(function () { return s; }, function (e) { s.destroy(); throw e; });
      });
    }

    constructor(backend, kind, canvas, nx, ny) {
      super(kind === 1 ? 'fvm' : 'lb', backend, nx, ny);
      this.kind = kind; this.simd = false; this.threaded = false;
      this.renderer = canvas ? new L.CanvasFieldRenderer(canvas, nx, ny) : null;
      this.mac = new Float32Array(3 * this.N); // rho | ux | uy of the last frame received
      this.mask = null; this.probe = 0; // the mask that frame was computed on
      this.budgetMs = M.cpuBudgetMs;
      this.ch = null;
      this._dirty = { geometry: null, params: null, reset: null };
      this._want = 0; this._inFlight = null; this._scheduled = false;
      this._id = 0; this._run = 0; this._stamp = 0; this._geoStamp = 0; this._watchTimer = 0;
      this._kernelGeo = null; this._spare = null;
      this._steps = 0; this._time = 0;
      this._fx = 0; this._fy = 0; this._fw = 0; this._fresh = false; this._diverged = false;
      this._waiters = [];
      this.kernelBytes = 0;
    }

    get label() { return 'WebAssembly' + (this.simd ? ' SIMD' : '') + (this.threaded ? '' : ', page thread'); }

    /* Start the kernel in a worker; on any failure there (or no answer in time), on this thread. */
    _start(bytes) {
      var self = this;
      var open = function (threaded) {
        return new Promise(function (resolve, reject) {
          var timer = 0, settled = false;
          var done = function (err) {
            if (settled) return;
            settled = true; clearTimeout(timer);
            if (err) reject(err); else resolve();
          };
          var ch = null; // messages and errors from a channel this solver has already dropped are ignored
          var onMessage = function (m) {
            if (ch && self.ch !== ch) return;
            if (m.t === 'ready') {
              var err = m.ok ? null : new Error(m.error);
              if (err && m.grid) err.grid = true;
              done(err);
            } else self._onMessage(m);
          };
          var onError = function (e) {
            if (ch && self.ch !== ch) return;
            if (settled) self._fail(e, true); else done(e);
          };
          try { ch = self.ch = threaded ? workerChannel(onMessage, onError) : localChannel(onMessage); } catch (e) { done(e); return; }
          self.threaded = threaded;
          self.budgetMs = threaded ? M.workerBudgetMs : M.cpuBudgetMs;
          if (threaded) timer = setTimeout(function () { done(new Error('the background worker did not answer')); }, M.workerStartMs);
          self.ch.post({ t: 'init', bytes: threaded ? bytes.slice().buffer : bytes, kind: self.kind, nx: self.nx, ny: self.ny });
        });
      };
      var canThread = !KernelSolver.noWorker && typeof Worker === 'function' && typeof Blob === 'function' && typeof URL === 'function' && !!URL.createObjectURL;
      if (!canThread) return open(false);
      return open(true).then(function () { self._watch(); }, function (e) {
        self._close();
        if (e && e.grid) throw e; // the worker is fine, this grid is not: the page thread would fail the same way
        KernelSolver.noWorker = true; // do not wait for it again on this visit
        KernelSolver.workerNote = e && e.message ? e.message : String(e);
        return open(false);
      });
    }

    /* A worker that stops answering (the browser dropped it) would leave a request in
     * flight for good. Once a second, while the page is visible: the same request still
     * unanswered after M.workerReplyMs counts as a worker failure. */
    _watch() {
      var self = this, seen = 0, ticks = 0;
      this._watchTimer = setInterval(function () {
        if (typeof document === 'object' && document.hidden) return;
        var id = self._inFlight ? self._inFlight.id : 0;
        if (!id || id !== seen) { seen = id; ticks = 0; return; }
        if (++ticks * 1000 >= M.workerReplyMs) self._fail(new Error('the background worker stopped answering'), true);
      }, 1000);
    }

    _close() {
      if (this._watchTimer) { clearInterval(this._watchTimer); this._watchTimer = 0; }
      if (this.ch) { try { this.ch.close(); } catch (e) { /* already gone */ } }
      this.ch = null; this._inFlight = null;
    }

    /* workerFault: the worker itself failed (not the kernel in it), so later solvers stay on the page thread. */
    _fail(e, workerFault) {
      if (this.lost) return;
      KernelSolver.failures++;
      if (workerFault && this.threaded) KernelSolver.noWorker = true;
      this.lost = { message: e && e.message ? e.message : String(e) };
      this._close();
      this._settle();
    }

    _busy() {
      var d = this._dirty;
      return !!this.ch && !this.lost && (!!this._inFlight || this._scheduled || !!d.geometry || !!d.params || !!d.reset);
    }

    _settle() {
      if (this._busy() || !this._waiters.length) return;
      var w = this._waiters;
      this._waiters = [];
      w.forEach(function (resolve) { resolve(); });
    }

    /* Send the pending changes after the current call stack, so several setters in a row make one request. */
    _schedule() {
      if (this._scheduled) return;
      this._scheduled = true;
      var self = this;
      Promise.resolve().then(function () { self._scheduled = false; self._pump(); self._settle(); });
    }

    _pump() {
      if (this._inFlight || !this.ch || this.lost) return;
      var d = this._dirty, amount = this._want;
      if (!d.geometry && !d.params && !d.reset && !(amount > 0)) return;
      var m = { t: 'run', id: ++this._id, run: this._run, geometry: null, params: d.params, reset: d.reset, amount: amount, budgetMs: this.budgetMs, buf: null };
      var transfer = [];
      if (d.geometry) m.geometry = { mask: d.geometry.mask, aux: d.geometry.aux, modes: d.geometry.modes };
      if (this._spare) { m.buf = this._spare.buffer; transfer.push(m.buf); this._spare = null; }
      this._inFlight = { id: m.id, geo: d.geometry, geoStamp: this._geoStamp };
      this._dirty = { geometry: null, params: null, reset: null };
      this._want = 0;
      this.ch.post(m, transfer);
    }

    _onMessage(m) {
      if (m.t === 'error') { this._fail(new Error(m.error)); return; }
      if (m.t !== 'frame' || !this._inFlight || m.id !== this._inFlight.id) return;
      if (this._inFlight.geo) this._kernelGeo = this._inFlight.geo;
      var oldGeo = this._inFlight.geoStamp !== this._geoStamp; // the geometry changed after this request left
      this._inFlight = null;
      this.kernelBytes = m.bytes;
      if (m.buf) this._spare = new Float32Array(m.buf);
      if (m.run !== this._run) {
        // A restart was asked for after this request left: its steps belong to the old run.
        if (m.mac) this._spare = m.mac;
      } else {
        if (m.mac && this._kernelGeo) {
          this._spare = this.mac; this.mac = m.mac;
          this.mask = this._kernelGeo.mask; this.probe = this._kernelGeo.probe;
          this._stamp++;
          this.sampleCells(this.mac, this.mask);
          this._fresh = true;
        }
        this._steps += m.steps; this._time += m.time;
        if (!oldGeo) { this._fx += m.fx; this._fy += m.fy; this._fw += m.fw; } // forces on the old shape are not the new one's
        if (m.steps && m.time > 0) { this.info.dt = m.time / m.steps; this.info.iters = m.iters / m.steps; }
        this.info.levels = m.levels; this.info.fluid = m.fluid;
        if (!m.ok) { this._diverged = true; this._fresh = true; }
      }
      this._pump();
      this._settle();
    }

    setGeometry(geo) { super.setGeometry(geo); this._dirty.geometry = geo; this._geoStamp++; this._fx = this._fy = this._fw = 0; this._schedule(); }

    setParams(sp) {
      super.setParams(sp);
      var F = M.fvm;
      this._dirty.params = Float64Array.of(sp.uIn, sp.drive, sp.nu, sp.cs2, sp.spongeTau, F.cfl, F.dtMax, F.tol, F.maxIter, F.spongeNuMax);
      this._schedule();
    }

    setSampling(grid) {
      super.setSampling(grid);
      if (this.mask) this.sampleCells(this.mac, this.mask);
    }

    reset() {
      this._run++;
      this._dirty.reset = this.startBump();
      this._want = 0; this._steps = 0; this._time = 0;
      this._fx = this._fy = this._fw = 0; this._fresh = false; this._diverged = false;
      this._schedule();
    }

    /* Ask for `amount` lattice time units (one request at a time) and draw the newest frame. */
    frame(amount, view) {
      if (this.lost) { this.lastSteps = 0; this.lastElapsed = 0; return 0; }
      this._want = amount > 0 ? amount : 0;
      this._pump();
      this.lastSteps = this._steps; this.lastElapsed = this._time;
      this._steps = 0; this._time = 0;
      if (view && this.renderer && this.mask) this.renderer.draw(this.mac, this.mask, view, this._stamp);
      return this.lastSteps;
    }

    /* Average force since the last call (per step for LB, per unit time for FVM), plus a density probe. */
    pollForces() {
      if (!this._fresh) return null;
      this._fresh = false;
      var w = this._fw;
      var r = { fx: w > 0 ? this._fx / w : 0, fy: w > 0 ? this._fy / w : 0, n: w, rho: this._diverged ? NaN : this.mac[this.probe] };
      this._fx = this._fy = this._fw = 0;
      return r;
    }

    sync() {
      if (!this._busy()) return Promise.resolve();
      var self = this;
      return new Promise(function (resolve) { self._waiters.push(resolve); });
    }

    memoryBytes() {
      return this.kernelBytes + 2 * this.mac.byteLength + (this.renderer ? this.renderer.memoryBytes() : 0);
    }

    destroy() { this._close(); this._settle(); }
  }

  KernelSolver.noWorker = false; // set once a worker failed to start or stopped
  KernelSolver.workerNote = '';
  KernelSolver.failures = 0;

  L.KernelSolver = KernelSolver;
})(window.LBM);
