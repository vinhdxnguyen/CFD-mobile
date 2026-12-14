/*
 * Pocket Flow 2D: user interface, main loop and force post-processing.
 * Builds the controls from LBM.PARAMS and LBM.OBJ_PARAMS, keeps the settings
 * and the object list in the URL hash (so a link reproduces a case), draws
 * velocity vectors and the object picker on an overlay canvas, and drives
 * whichever solver is active.
 */
'use strict';
(function (L) {
  var M = L.MODEL;
  var $ = function (id) { return document.getElementById(id); };
  var OPP = { L: 'R', R: 'L', B: 'T', T: 'B' };

  var S = {
    p: null, // user parameters
    objs: [], // objects in the domain: { type, x, y, size, angle, ar, naca }
    sel: -1, // selected object
    editing: false, // Objects panel open: taps on the picture place and drag objects
    geoDirty: false,
    solver: null, geo: null, sp: null, backend: null, nx: 0, ny: 0,
    running: true, busy: false, unstable: null, notice: '',
    tStar: 0, steps: 0, hist: [],
    perf: { t: performance.now(), steps: 0, sps: 0 },
    lastStats: 0, drawnSamples: -1, ovlDirty: true,
  };

  /* ---------- parameters, defaults and URL hash ---------- */

  function param(key) { return L.PARAMS.filter(function (d) { return d.key === key; })[0]; }

  // Defaults for a scene: every parameter's default, then the scene's presets.
  function sceneDefaults(scene) {
    var p = {};
    L.PARAMS.forEach(function (d) { p[d.key] = d.def; });
    var objs = L.applyScene(p, scene || p.scene);
    return { p: p, objs: objs };
  }

  function sigRound(v, n) {
    if (!v) return v;
    var e = Math.pow(10, n - 1 - Math.floor(Math.log10(Math.abs(v))));
    return Math.round(v * e) / e;
  }

  function coerce(d, raw) {
    if (d.type === 'range' || d.type === 'log') {
      var v = Number(raw);
      return isFinite(v) ? Math.min(d.max, Math.max(d.min, v)) : undefined;
    }
    if (d.type === 'check') return raw === true || raw === '1' || raw === 'true';
    if (d.type === 'select') return Object.prototype.hasOwnProperty.call(d.options, raw) ? String(raw) : undefined;
    if (d.type === 'text') return String(raw).replace(/[^0-9]/g, '').slice(0, 4);
    return undefined;
  }

  /* Objects in the hash: type,x,y,size,angle,ar,naca joined by '_' per object, objects by '*'. */
  var OBJ_FIELDS = ['x', 'y', 'size', 'angle', 'ar', 'naca'];
  function encodeObjects(objs) {
    if (!objs.length) return 'none';
    return objs.map(function (o) {
      return [o.type].concat(OBJ_FIELDS.map(function (k) { return k === 'naca' ? o.naca : String(+(+o[k]).toFixed(4)); })).join('_');
    }).join('*');
  }
  function decodeObjects(s) {
    if (s === 'none') return [];
    var out = [];
    s.split(/[*~]/).forEach(function (part) {
      var a = part.split('_');
      if (!L.OBJECTS[a[0]] || out.length >= M.maxObjects) return;
      var o = L.newObject(a[0], 0.3, 0.5);
      L.OBJ_PARAMS.forEach(function (d) {
        var raw = a[1 + OBJ_FIELDS.indexOf(d.key)];
        if (raw == null || raw === '') return;
        var v = coerce(d, raw);
        if (v !== undefined && v !== '') o[d.key] = v;
      });
      out.push(o);
    });
    return out;
  }

  function readHash() {
    var h = location.hash.replace(/^#/, '');
    var q = new URLSearchParams(h || location.search.replace(/^\?/, ''));
    var scene = coerce(param('scene'), q.get('scene')) || param('scene').def;
    var base = sceneDefaults(scene);
    L.PARAMS.forEach(function (d) {
      if (d.key === 'scene' || !q.has(d.key)) return;
      var v = coerce(d, q.get(d.key));
      if (v !== undefined) base.p[d.key] = v;
    });
    if (q.has('obj')) base.objs = decodeObjects(q.get('obj'));
    return base;
  }

  function writeHash() {
    var base = sceneDefaults(S.p.scene), q = new URLSearchParams();
    L.PARAMS.forEach(function (d) {
      var v = S.p[d.key];
      if (d.key !== 'scene' && v === base.p[d.key]) return;
      if (d.key === 'scene' && v === param('scene').def) return;
      q.set(d.key, d.type === 'check' ? (v ? '1' : '0') : String(v));
    });
    var enc = encodeObjects(S.objs);
    if (enc !== encodeObjects(base.objs)) q.set('obj', enc);
    var s = q.toString();
    var h = s ? '#' + s : '';
    if (location.hash === h) return;
    try { history.replaceState(null, '', location.pathname + location.search + h); }
    catch (e) { // some frames and file:// pages refuse; a fragment-only replace keeps the history clean too
      try { if (h) location.replace(h); } catch (e2) { /* the link then keeps the defaults */ }
    }
  }

  /* ---------- controls ---------- */

  function fmt(d, v) {
    if (d.type === 'check') return v ? 'on' : 'off';
    if (d.type === 'select' || d.type === 'text') return '';
    if (d.key === 'spf' && v === 0) return 'auto (' + autoSpf() + ')';
    var s = d.type === 'log' ? String(sigRound(v, d.sig || 3)) : String(+v.toFixed(4));
    return s + (d.unit ? (d.unit === '°' ? '°' : ' ' + d.unit) : '');
  }

  function toSlider(d, v) { return Math.round((1000 * Math.log(v / d.min)) / Math.log(d.max / d.min)); }
  function fromSlider(d, s) { return sigRound(d.min * Math.pow(d.max / d.min, s / 1000), d.sig || 3); }

  function buildControls() {
    var host = $('controls');
    host.innerHTML = '';
    L.GROUPS.forEach(function (g) {
      var det = document.createElement('details');
      det.open = g.open;
      det.id = 'grp-' + g.id;
      var sum = document.createElement('summary');
      sum.textContent = g.label;
      det.appendChild(sum);
      if (g.id === 'objects') {
        buildObjectPanel(det);
        det.addEventListener('toggle', function () { setEditing(det.open); });
      } else {
        L.PARAMS.filter(function (d) { return d.group === g.id; }).forEach(function (d) {
          if (d.edge) { // edge heading before each edge's controls
            var h = document.createElement('div');
            h.className = 'edge-head'; h.id = 'head-' + d.edge;
            det.appendChild(h);
          }
          det.appendChild(makeControl(d, function (v) { setParam(d, v); }));
        });
      }
      if (g.id === 'bc') {
        var n = document.createElement('p');
        n.className = 'note';
        n.textContent = 'Velocity and pressure are fixed by equilibrium populations; zero gradient copies the inner cell. Periodic edges come in pairs: setting one edge periodic sets the opposite edge too.';
        det.appendChild(n);
      }
      host.appendChild(det);
    });
    refreshControls();
  }

  // One control row. idPrefix keeps object controls apart from the global ones.
  function makeControl(d, onSet, idPrefix) {
    var pre = idPrefix || '';
    var row = document.createElement('label');
    row.className = 'param param-' + d.type;
    row.id = pre + 'row-' + d.key;
    var head = document.createElement('span');
    head.className = 'param-head';
    var name = document.createElement('span');
    name.className = 'param-name';
    name.textContent = d.label;
    var val = document.createElement('output');
    val.id = pre + 'val-' + d.key;
    head.appendChild(name); head.appendChild(val);
    row.appendChild(head);
    var el;
    if (d.type === 'select') {
      el = document.createElement('select');
      Object.keys(d.options).forEach(function (k) {
        var o = document.createElement('option');
        o.value = k; o.textContent = d.options[k];
        el.appendChild(o);
      });
      el.addEventListener('change', function () { onSet(el.value); });
    } else if (d.type === 'check') {
      el = document.createElement('input');
      el.type = 'checkbox';
      el.addEventListener('change', function () { onSet(el.checked); });
    } else if (d.type === 'text') {
      el = document.createElement('input');
      el.type = 'text'; el.inputMode = 'numeric'; el.maxLength = 4; el.autocomplete = 'off';
      el.addEventListener('change', function () { onSet(coerce(d, el.value)); });
    } else {
      el = document.createElement('input');
      el.type = 'range';
      if (d.type === 'log') { el.min = 0; el.max = 1000; el.step = 1; } else { el.min = d.min; el.max = d.max; el.step = d.step; }
      el.addEventListener('input', function () { onSet(d.type === 'log' ? fromSlider(d, +el.value) : +el.value); });
    }
    el.id = pre + 'in-' + d.key;
    row.appendChild(el);
    return row;
  }

  function setControl(d, v, pre) {
    pre = pre || '';
    var el = $(pre + 'in-' + d.key);
    if (!el) return;
    if (d.type === 'check') el.checked = !!v;
    else if (d.type === 'log') el.value = toSlider(d, v);
    else if (document.activeElement !== el || d.type !== 'text') el.value = v;
    $(pre + 'val-' + d.key).textContent = fmt(d, v);
  }

  function refreshControls() {
    L.PARAMS.forEach(function (d) {
      setControl(d, S.p[d.key]);
      var row = $('row-' + d.key);
      if (row) row.hidden = d.when ? !d.when(S.p) : false;
      if (d.edge) {
        var h = $('head-' + d.edge);
        h.textContent = L.edgeLabel(d.edge, S.p);
        h.hidden = row.hidden;
        row.querySelector('.param-name').textContent = 'Condition';
      }
    });
    refreshObjectPanel();
  }

  // Changing one edge to periodic makes its partner periodic; leaving periodic
  // gives the partner back the scene's own condition (or a no-slip wall).
  function pairPeriodic(edge, v, old) {
    var o = OPP[edge];
    if (!o) return;
    var k = 'bc' + o;
    if (v === 'periodic') S.p[k] = 'periodic';
    else if (old === 'periodic' && S.p[k] === 'periodic') {
      var e = L.SCENES[S.p.scene].edges[o];
      S.p[k] = e && e[0] !== 'periodic' ? e[0] : 'noslip';
    }
  }

  function setParam(d, v) {
    if (v === undefined || v === S.p[d.key]) { refreshControls(); return; }
    var old = S.p[d.key];
    S.p[d.key] = v;
    if (d.edge && d.key === 'bc' + d.edge) pairPeriodic(d.edge, v, old);
    switch (d.apply) {
      case 'scene':
        S.objs = L.applyScene(S.p, v);
        S.sel = S.objs.length ? 0 : -1;
        if (S.solver) { rebuildGeometry(); resetFlow(); }
        break;
      case 'geometry': if (S.solver) { rebuildGeometry(); applySim(); clearHistory(); } break;
      case 'live': if (S.solver) { applySim(); clearHistory(); } break;
      case 'reset': createSolver(); break;
      case 'display': if (d.key === 'vectors') updateSampling(); S.ovlDirty = true; break;
      default: break;
    }
    refreshControls();
    updateLegend();
    updateStats(true);
    writeHash();
  }

  /* ---------- objects panel ---------- */

  function buildObjectPanel(det) {
    var add = document.createElement('div');
    add.className = 'obj-add';
    var sel = document.createElement('select');
    sel.id = 'obj-type';
    sel.setAttribute('aria-label', 'Object type');
    Object.keys(L.OBJECTS).forEach(function (k) {
      var o = document.createElement('option');
      o.value = k; o.textContent = L.OBJECTS[k].label;
      sel.appendChild(o);
    });
    var btn = document.createElement('button');
    btn.type = 'button'; btn.id = 'obj-add'; btn.textContent = 'Add';
    btn.addEventListener('click', function () { addObject(sel.value); });
    add.appendChild(sel); add.appendChild(btn);
    det.appendChild(add);

    var list = document.createElement('div');
    list.className = 'obj-list'; list.id = 'obj-list';
    det.appendChild(list);

    var edit = document.createElement('div');
    edit.id = 'obj-edit';
    L.OBJ_PARAMS.forEach(function (d) {
      edit.appendChild(makeControl(d, function (v) { setObjectParam(d, v); }, 'o-'));
    });
    var tools = document.createElement('div');
    tools.className = 'toolbar';
    var dup = document.createElement('button');
    dup.type = 'button'; dup.id = 'obj-dup'; dup.textContent = 'Duplicate';
    dup.addEventListener('click', duplicateObject);
    var rm = document.createElement('button');
    rm.type = 'button'; rm.id = 'obj-remove'; rm.textContent = 'Remove';
    rm.addEventListener('click', removeObject);
    tools.appendChild(dup); tools.appendChild(rm);
    edit.appendChild(tools);
    det.appendChild(edit);

    var note = document.createElement('p');
    note.className = 'note';
    note.textContent = 'While this panel is open, tap an object on the flow picture to select it and drag it to move it. Re, Cd, Cl and St use object 1\'s length; Cd and Cl add up the force on all objects. A sphere is shown by its 2D section, a cylinder.';
    det.appendChild(note);
  }

  function refreshObjectPanel() {
    var list = $('obj-list');
    if (!list) return;
    if (S.sel >= S.objs.length) S.sel = S.objs.length - 1;
    var html = '';
    S.objs.forEach(function (o, i) {
      html += '<button type="button" class="chip' + (i === S.sel ? ' on' : '') + '" data-i="' + i + '">' +
        (i + 1) + ' · ' + L.OBJECTS[o.type].short + '</button>';
    });
    if (!S.objs.length) html = '<p class="note">No objects. Pick a shape above and press Add.</p>';
    if (list.innerHTML !== html) {
      list.innerHTML = html;
      Array.prototype.forEach.call(list.querySelectorAll('.chip'), function (b) {
        b.addEventListener('click', function () { S.sel = +b.getAttribute('data-i'); S.ovlDirty = true; refreshObjectPanel(); });
      });
    }
    $('obj-add').disabled = S.objs.length >= M.maxObjects;
    $('obj-dup').disabled = S.objs.length >= M.maxObjects;
    var o = S.objs[S.sel];
    $('obj-edit').hidden = !o;
    if (!o) return;
    var def = L.OBJECTS[o.type];
    L.OBJ_PARAMS.forEach(function (d) {
      var row = $('o-row-' + d.key);
      var shown = ['x', 'y', 'size'].indexOf(d.key) >= 0 || def.has.indexOf(d.key) >= 0;
      row.hidden = !shown;
      if (!shown) return;
      setControl(d, o[d.key], 'o-');
      if (d.key === 'size') {
        row.querySelector('.param-name').textContent = cap(def.lengthName) + ' / H';
        $('o-val-size').textContent = fmt(d, o.size) + '  (' + L.objectCells(o, S.ny || 1) + ' cells)';
      }
    });
  }

  function cap(s) { return s.charAt(0).toUpperCase() + s.slice(1); }

  // A free spot for a new object: the first point of a coarse grid that is far from the others.
  function freeSpot(size) {
    var best = { x: 0.3, y: 0.5 }, bestD = -1;
    for (var gx = 0.15; gx <= 0.6; gx += 0.05) {
      for (var gy = 0.25; gy <= 0.75; gy += 0.125) {
        var d = Infinity;
        S.objs.forEach(function (o) {
          var dx = (gx - o.x) * M.aspect, dy = gy - o.y; // in units of H
          d = Math.min(d, Math.sqrt(dx * dx + dy * dy) - 0.5 * (o.size + size));
        });
        if (d > bestD + 1e-9) { bestD = d; best = { x: gx, y: gy }; }
        if (d === Infinity) return { x: 0.3, y: 0.5 };
      }
    }
    return best;
  }

  function addObject(type) {
    if (S.objs.length >= M.maxObjects) return;
    var spot = freeSpot(L.OBJECTS[type].size);
    S.objs.push(L.newObject(type, +spot.x.toFixed(3), +spot.y.toFixed(3)));
    S.sel = S.objs.length - 1;
    objectsChanged();
  }

  function duplicateObject() {
    var o = S.objs[S.sel];
    if (!o || S.objs.length >= M.maxObjects) return;
    var n = JSON.parse(JSON.stringify(o));
    n.y = Math.min(0.95, o.y + Math.max(0.1, o.size * 0.8));
    if (n.y >= 0.95) n.y = Math.max(0.05, o.y - Math.max(0.1, o.size * 0.8));
    S.objs.push(n);
    S.sel = S.objs.length - 1;
    objectsChanged();
  }

  function removeObject() {
    if (S.sel < 0) return;
    S.objs.splice(S.sel, 1);
    S.sel = Math.min(S.sel, S.objs.length - 1);
    objectsChanged();
  }

  function setObjectParam(d, v) {
    var o = S.objs[S.sel];
    if (!o || v === undefined || v === '' || v === o[d.key]) { refreshObjectPanel(); return; }
    o[d.key] = v;
    objectsChanged();
  }

  // Geometry follows the objects; the flow is kept (freed cells start at rest).
  function objectsChanged(deferred) {
    S.ovlDirty = true;
    if (deferred) { S.geoDirty = true; return; }
    S.geoDirty = false;
    if (S.solver) { rebuildGeometry(); applySim(); clearHistory(); }
    refreshObjectPanel();
    updateStats(true);
    writeHash();
  }

  /* ---------- overlay: velocity vectors, object picking and dragging ---------- */

  function setEditing(on) {
    S.editing = on;
    $('ovl').classList.toggle('editing', on);
    S.ovlDirty = true;
  }

  function overlaySize() {
    var c = $('ovl'), dpr = window.devicePixelRatio || 1;
    var w = c.clientWidth || 1, h = c.clientHeight || 1;
    if (c.width !== Math.round(w * dpr) || c.height !== Math.round(h * dpr)) {
      c.width = Math.round(w * dpr); c.height = Math.round(h * dpr); S.ovlDirty = true;
    }
    return { c: c, w: w, h: h, dpr: dpr };
  }

  function drawOverlay() {
    var s = S.solver;
    var vecOn = S.p.vectors !== 'off' && s && s.grid && s.samples;
    if (!S.ovlDirty && (!vecOn || s.sampleVersion === S.drawnSamples)) return;
    var o = overlaySize(), ctx = o.c.getContext('2d');
    ctx.setTransform(o.dpr, 0, 0, o.dpr, 0, 0);
    ctx.clearRect(0, 0, o.w, o.h);
    S.ovlDirty = false;
    if (!s) return;
    var nx = S.nx, ny = S.ny, sx = o.w / nx, sy = o.h / ny;
    if (vecOn) {
      S.drawnSamples = s.sampleVersion;
      var g = s.grid, U = S.sp.uIn, sp = g.stride * Math.min(sx, sy), v = s.samples;
      var lenU = M.vectorScale * sp, maxLen = M.vectorMaxLen * sp, minU = M.vectorMinSpeed * U;
      var paths = [];
      for (var j = 0; j < g.nsy; j++) {
        for (var i = 0; i < g.nsx; i++) {
          var k = j * g.nsx + i, ux = v[2 * k], uy = v[2 * k + 1], mag = Math.sqrt(ux * ux + uy * uy);
          if (!(mag > minU)) continue;
          var len = Math.min(maxLen, (lenU * mag) / U), ex = ux / mag, ey = -uy / mag;
          var X = (g.offx + i * g.stride + 0.5) * sx, Y = o.h - (g.offy + j * g.stride + 0.5) * sy;
          var x0 = X - 0.5 * len * ex, y0 = Y - 0.5 * len * ey, x1 = X + 0.5 * len * ex, y1 = Y + 0.5 * len * ey;
          var hd = Math.min(0.35 * len, 0.3 * sp);
          paths.push([x0, y0, x1, y1, x1 - hd * (ex + 0.5 * ey), y1 - hd * (ey - 0.5 * ex), x1 - hd * (ex - 0.5 * ey), y1 - hd * (ey + 0.5 * ex)]);
        }
      }
      // Strokes from L.OVERLAY.vector: a dark halo, then a light core, so arrows read on every colour.
      L.OVERLAY.vector.forEach(function (st) {
        ctx.strokeStyle = st[0]; ctx.lineWidth = st[1]; ctx.lineCap = 'round'; ctx.lineJoin = 'round';
        ctx.beginPath();
        paths.forEach(function (a) {
          ctx.moveTo(a[0], a[1]); ctx.lineTo(a[2], a[3]);
          ctx.moveTo(a[4], a[5]); ctx.lineTo(a[2], a[3]); ctx.lineTo(a[6], a[7]);
        });
        ctx.stroke();
      });
    }
    if (S.editing) {
      ctx.font = '600 12px system-ui, sans-serif';
      var pick = getComputedStyle(document.documentElement).getPropertyValue('--pick').trim() || '#e11d74';
      S.objs.forEach(function (ob, i) {
        var X = ob.x * o.w, Y = (1 - ob.y) * o.h, r = Math.max(10, 0.5 * ob.size * o.h * Math.max(1, ob.ar) * 0.9);
        var col = i === S.sel ? pick : L.OVERLAY.markerOther, halo = L.OVERLAY.markerHalo;
        ctx.setLineDash(i === S.sel ? [5, 4] : [2, 4]);
        ctx.lineWidth = i === S.sel ? 2.5 : 1.2;
        ctx.strokeStyle = halo[0]; ctx.lineWidth += halo[1]; // halo
        ctx.beginPath(); ctx.arc(X, Y, r, 0, 2 * Math.PI); ctx.stroke();
        ctx.lineWidth -= halo[1]; ctx.strokeStyle = col;
        ctx.beginPath(); ctx.arc(X, Y, r, 0, 2 * Math.PI); ctx.stroke();
        ctx.setLineDash([]);
        ctx.fillStyle = col;
        ctx.fillText(String(i + 1), X + r * 0.72 + 2, Y - r * 0.72 - 2);
      });
    }
  }

  var drag = null;
  function pointerPos(e) {
    var r = $('ovl').getBoundingClientRect();
    return { x: (e.clientX - r.left) / r.width, y: 1 - (e.clientY - r.top) / r.height, r: r };
  }
  // Nearest object within its own radius (or a finger's width).
  function pick(pt) {
    var best = -1, bestD = Infinity;
    S.objs.forEach(function (o, i) {
      var dx = (pt.x - o.x) * pt.r.width, dy = (pt.y - o.y) * pt.r.height;
      var d = Math.sqrt(dx * dx + dy * dy), reach = Math.max(22, 0.6 * o.size * pt.r.height * Math.max(1, o.ar));
      if (d < reach && d < bestD) { bestD = d; best = i; }
    });
    return best;
  }
  function clampPos(v) { return Math.min(1, Math.max(0, +v.toFixed(3))); }

  function bindOverlay() {
    var c = $('ovl');
    c.addEventListener('pointerdown', function (e) {
      if (!S.editing) return;
      var pt = pointerPos(e), i = pick(pt);
      if (i >= 0) S.sel = i;
      var o = S.objs[S.sel];
      if (!o) return;
      e.preventDefault();
      try { c.setPointerCapture(e.pointerId); } catch (err) { /* older browsers */ }
      // Grabbing an object keeps the grab offset; tapping elsewhere moves the selected object there.
      drag = { id: e.pointerId, dx: i >= 0 ? o.x - pt.x : 0, dy: i >= 0 ? o.y - pt.y : 0 };
      if (i < 0) { o.x = clampPos(pt.x); o.y = clampPos(pt.y); objectsChanged(true); }
      refreshObjectPanel();
      S.ovlDirty = true;
    });
    c.addEventListener('pointermove', function (e) {
      if (!drag || e.pointerId !== drag.id) return;
      var pt = pointerPos(e), o = S.objs[S.sel];
      if (!o) return;
      o.x = clampPos(pt.x + drag.dx); o.y = clampPos(pt.y + drag.dy);
      objectsChanged(true);
      setControl(L.OBJ_PARAMS[0], o.x, 'o-'); setControl(L.OBJ_PARAMS[1], o.y, 'o-');
    });
    var end = function (e) {
      if (!drag || e.pointerId !== drag.id) return;
      drag = null;
      objectsChanged();
    };
    c.addEventListener('pointerup', end);
    c.addEventListener('pointercancel', end);
  }

  /* ---------- solver lifecycle ---------- */

  function autoSpf() { return L.BACKEND_DEFAULTS[S.backend || 'cpu'].spf; }
  function spf() { return S.p.spf || autoSpf(); }

  function freshCanvas() {
    var old = $('view');
    var c = document.createElement('canvas');
    c.id = 'view';
    c.setAttribute('aria-label', 'Flow field');
    old.parentNode.replaceChild(c, old);
    return c;
  }

  async function createSolver() {
    if (S.busy) return;
    S.busy = true;
    if (S.solver) { try { S.solver.destroy(); } catch (err) { console.warn(err); } S.solver = null; }
    var want = S.p.backend, notice = '';
    var backend = want === 'cpu' ? 'cpu' : 'webgpu';
    var nyFor = function (b) { return S.p.ny === 'auto' ? L.BACKEND_DEFAULTS[b].ny : +S.p.ny; };
    var solver = null, nx, ny;
    if (backend === 'webgpu') {
      ny = nyFor('webgpu'); nx = Math.round(M.aspect * ny);
      try {
        solver = await L.WebGPUSolver.create(freshCanvas(), nx, ny);
      } catch (e) {
        notice = 'WebGPU is not available here (' + e.message + '), so the JavaScript solver is running on a smaller grid.';
        backend = 'cpu';
      }
    }
    if (!solver) {
      ny = nyFor('cpu'); nx = Math.round(M.aspect * ny);
      solver = new L.CpuSolver(freshCanvas(), nx, ny);
    }
    S.solver = solver; S.backend = backend; S.nx = nx; S.ny = ny; S.notice = notice;
    rebuildGeometry();
    updateSampling();
    resetFlow();
    S.busy = false;
    refreshControls();
    updateLegend();
    updateStats(true);
  }

  function rebuildGeometry() {
    S.geo = L.buildGeometry(S.nx, S.ny, S.p, S.objs);
    S.solver.setGeometry(S.geo);
  }

  function updateSampling() {
    if (!S.solver) return;
    S.solver.setSampling(L.sampleGrid(S.nx, S.ny, L.VECTORS[S.p.vectors]));
    S.drawnSamples = -1; S.ovlDirty = true;
  }

  function applySim() {
    S.sp = L.deriveSim(S.p, S.geo);
    S.sp.drive = L.rampFactor(S.tStar);
    S.solver.setParams(S.sp);
  }

  function resetFlow() {
    S.tStar = 0; S.steps = 0; S.unstable = null;
    applySim();
    S.solver.reset(L.initialPopulations(S.geo, S.sp));
    clearHistory();
    showOverlay('');
    updatePlayButton();
  }

  function clearHistory() { S.hist = []; drawChart(); }

  /* ---------- main loop ---------- */

  // Bands for a field. A signed field gets an odd count, so zero sits in the middle
  // of a band and no contour line traces the noise around zero.
  function bandsFor(F) {
    if (S.p.style === 'smooth') return 0;
    var n = S.p.levels;
    return F.kind === 'div' && n % 2 === 0 ? n + 1 : n;
  }

  // Index (into LBM.CMAP_IDS) of the colour map the chosen scheme uses for this field.
  function cmapId(F) { return L.CMAP_IDS.indexOf(L.CMAPS[S.p.cmap][F.kind]); }

  function viewParams() {
    var F = L.FIELDS[S.p.field];
    return {
      field: F.id, kind: F.kind, cmap: cmapId(F), style: L.STYLES[S.p.style].id, levels: bandsFor(F) || S.p.levels,
      uRef: S.sp.uIn, lRef: S.geo.Lcells, range: F.max / S.p.contrast, scale: renderScale(),
    };
  }

  // Canvas pixels per cell: enough that the canvas covers the displayed width at the device's pixel
  // ratio (no browser upscaling, so no blur), capped by renderScaleMax and the backend's pixel budget.
  function renderScale() {
    var nx = S.geo.nx, ny = S.geo.ny, w = $('view').clientWidth * (window.devicePixelRatio || 1);
    var cap = Math.floor(Math.sqrt(L.BACKEND_DEFAULTS[S.backend || 'cpu'].maxRenderPixels / (nx * ny)));
    var k = w > 0 ? Math.ceil(w / nx) : 2;
    return Math.max(1, Math.min(k, L.MODEL.renderScaleMax, cap));
  }

  function tick() {
    requestAnimationFrame(tick);
    var s = S.solver;
    if (!s || S.busy) return;
    if (s.lost) { recoverLost(s.lost); return; }
    if (S.geoDirty) objectsChanged();
    var want = S.running && !S.unstable ? spf() : 0;
    if (want && S.sp.drive < 1) { // start-up ramp
      S.sp.drive = L.rampFactor(S.tStar);
      s.setParams(S.sp);
    }
    var n = 0;
    try { n = s.frame(want, viewParams()); } catch (e) { fail(e); return; }
    if (n) {
      S.steps += n; S.perf.steps += n;
      S.tStar += (n * S.sp.uIn) / S.geo.Lcells;
    }
    var fr = s.pollForces();
    if (fr) onForces(fr);
    drawOverlay();
    var now = performance.now();
    if (now - S.lastStats > 300) updateStats(false);
  }

  function recoverLost(info) {
    S.notice = 'The GPU device was reset (' + (info.message || 'device lost') + '); restarting.';
    S.solver = null;
    createSolver();
  }

  function fail(e) {
    S.running = false;
    showOverlay('Error: ' + e.message);
    updatePlayButton();
    console.error(e);
  }

  function onForces(fr) {
    if (!isFinite(fr.rho) || fr.rho < M.rhoMin || fr.rho > M.rhoMax || !isFinite(fr.fx) || !isFinite(fr.fy)) {
      if (!S.unstable) {
        S.unstable = { t: S.tStar };
        showOverlay('The solution diverged at t·U/L = ' + S.tStar.toFixed(1) + '. Lower Re or U, raise Cs or the grid, check the boundary conditions, then press Reset.');
        updatePlayButton();
      }
      return;
    }
    if (!fr.n || !S.geo.hasBody || S.tStar < M.rampTime) return;
    var q = 0.5 * S.sp.uIn * S.sp.uIn * S.geo.Lcells; // ½ ρ0 U² L, ρ0 = 1
    S.hist.push({ t: S.tStar, cd: fr.fx / q, cl: fr.fy / q });
    var t0 = S.tStar - M.historyWindow;
    while (S.hist.length && S.hist[0].t < t0) S.hist.shift();
  }

  /* Mean Cd and Cl and Cl rms over the averaging window. The Strouhal number
   * comes from upward zero crossings of the lift, smoothed over M.stSmooth L/U and
   * counted with hysteresis (±½ rms), so acoustic noise does not count as shedding. */
  function forceStats() {
    var t0 = S.tStar - M.avgWindow;
    var w = S.hist.filter(function (h) { return h.t >= t0; });
    if (w.length < 5) return null;
    var cd = 0, cl = 0;
    w.forEach(function (h) { cd += h.cd; cl += h.cl; });
    cd /= w.length; cl /= w.length;
    var v = 0;
    w.forEach(function (h) { v += (h.cl - cl) * (h.cl - cl); });
    var rms = Math.sqrt(v / w.length);
    var sm = [], a = 0, b = 0, sum = 0, half = 0.5 * M.stSmooth;
    for (var i = 0; i < w.length; i++) { // moving average over ±half
      while (b < w.length && w[b].t <= w[i].t + half) sum += w[b++].cl;
      while (w[a].t < w[i].t - half) sum -= w[a++].cl;
      sm.push(sum / (b - a) - cl);
    }
    var srms = Math.sqrt(sm.reduce(function (s2, x) { return s2 + x * x; }, 0) / sm.length);
    var hy = 0.5 * srms, low = false, ups = [];
    sm.forEach(function (x, k) {
      if (x < -hy) low = true;
      else if (low && x > hy) { ups.push(w[k].t); low = false; }
    });
    var st = ups.length >= 3 && srms > M.stMinRms ? (ups.length - 1) / (ups[ups.length - 1] - ups[0]) : null;
    return { cd: cd, cl: cl, rms: rms, st: st, span: w[w.length - 1].t - w[0].t };
  }

  /* ---------- read-outs ---------- */

  function siFmt(v, unit) {
    var a = Math.abs(v), pre = [[1, ''], [1e-3, 'm'], [1e-6, 'µ'], [1e-9, 'n']];
    if (a >= 1e4) return v.toExponential(2) + ' ' + unit;
    for (var i = 0; i < pre.length; i++) if (a >= pre[i][0] || i === pre.length - 1) return sigRound(v / pre[i][0], 3) + ' ' + pre[i][1] + unit;
  }

  function setText(id, s) { var el = $(id); if (el && el.textContent !== s) el.textContent = s; }

  function updateStats(force) {
    var now = performance.now();
    if (!S.solver || !S.sp) return;
    var dt = (now - S.perf.t) / 1000;
    if (dt > 0.25) { S.perf.sps = S.perf.steps / dt; S.perf.steps = 0; S.perf.t = now; }
    S.lastStats = now;
    var sp = S.sp, geo = S.geo, N = S.nx * S.ny;

    setText('st-backend', (S.backend === 'webgpu' ? 'WebGPU' : 'JavaScript') + ' · ' + S.nx + '×' + S.ny);
    setText('st-speed', Math.round(S.perf.sps) + ' steps/s · ' + (S.perf.sps * N / 1e6).toFixed(1) + ' MLUPS');
    setText('st-time', S.tStar.toFixed(1));
    setText('st-tau', sp.tau0.toFixed(4));
    setText('st-mach', sp.machPeak.toFixed(3));
    setText('st-L', geo.Lcells + ' cells');
    var lab = $('st-L-name');
    if (lab) setText('st-L-name', 'L = ' + geo.lrefName);

    var fs = geo.hasBody ? forceStats() : null;
    var dash = '–';
    setText('st-cd', fs ? fs.cd.toFixed(3) : dash);
    setText('st-cl', fs ? fs.cl.toFixed(3) + ' ± ' + fs.rms.toFixed(3) : dash);
    setText('st-st', fs && fs.st ? fs.st.toFixed(3) : dash);
    var many = S.objs.length > 1 ? ', summed over ' + S.objs.length + ' objects' : '';
    setText('st-avg', fs ? 'Mean over the last ' + fs.span.toFixed(0) + ' L/U' + many + '.'
      : (geo.hasBody ? 'Collecting forces after the start-up ramp…' : 'No objects, so no forces. L is the ' + geo.lrefName + '.'));

    // Physical units: same Re with the chosen fluid and reference length.
    var fl = L.FLUIDS[S.p.fluid], Lp = S.p.Lphys;
    var Up = (S.p.Re * fl.nu) / Lp, dx = Lp / geo.Lcells, dtp = (sp.uIn * dx) / Up;
    setText('ph-U', siFmt(Up, 'm/s'));
    setText('ph-dx', siFmt(dx, 'm'));
    setText('ph-dt', siFmt(dtp, 's'));
    setText('ph-t', siFmt(S.steps * dtp, 's'));

    updateWarnings();
    if (force || now - (S.lastChart || 0) > 300) { drawChart(); S.lastChart = now; }
  }

  function updateWarnings() {
    var w = [], sp = S.sp, geo = S.geo;
    if (S.notice) w.push(S.notice);
    if (!geo.flow.driven) w.push('Nothing drives the flow: set an edge to fixed velocity, or two edges to fixed pressure with different Cp.');
    else if (geo.flow.inflow && !geo.flow.outflow) w.push('Fluid flows in but has no way out. Set an outlet edge to fixed pressure or zero gradient.');
    if (sp.tau0 < M.tauWarn) {
      w.push(S.p.cs > 0
        ? 'τ = ' + sp.tau0.toFixed(4) + ' is close to ½. The Smagorinsky term carries the stability, so the effective Reynolds number is lower than the set value.'
        : 'τ = ' + sp.tau0.toFixed(4) + ' is close to ½ and Cs is off, so the run may diverge. Raise Cs, the grid or U, or lower Re.');
    }
    if (sp.machPeak > M.machWarn) w.push('Peak inflow Mach number ' + sp.machPeak.toFixed(2) + ': the compressibility error grows with Ma². Lower U or the edge velocity.');
    if (geo.Lcells < M.minBodyCellsWarn) w.push('L is only ' + geo.Lcells + ' cells, so the boundary layers are under-resolved. Raise the grid or the object size.');
    var host = $('warnings'), html = w.map(function (s) { return '<li>' + s.replace(/</g, '&lt;') + '</li>'; }).join('');
    if (host.innerHTML !== html) host.innerHTML = html;
    host.hidden = !w.length;
  }

  function showOverlay(msg) {
    var o = $('overlay');
    o.textContent = msg;
    o.hidden = !msg;
  }

  function updateLegend() {
    var F = L.FIELDS[S.p.field], c = $('legend-bar'), ctx = c.getContext('2d');
    var lut = L.buildLut(L.COLORMAPS[L.CMAP_IDS[cmapId(F)]], c.width), img = ctx.createImageData(c.width, 1);
    var bands = bandsFor(F);
    for (var i = 0; i < c.width; i++) {
      var j = i;
      if (bands) j = Math.round(((Math.min(Math.floor((i / c.width) * bands), bands - 1) + 0.5) / bands) * (c.width - 1));
      img.data[4 * i] = lut[3 * j]; img.data[4 * i + 1] = lut[3 * j + 1]; img.data[4 * i + 2] = lut[3 * j + 2]; img.data[4 * i + 3] = 255;
    }
    for (var y = 0; y < c.height; y++) ctx.putImageData(img, 0, y);
    var r = sigRound(F.max / S.p.contrast, 2);
    setText('legend-min', F.kind === 'seq' ? '0' : String(-r));
    setText('legend-max', String(r));
    setText('legend-label', F.label + (bands ? ', ' + bands + ' levels' : ''));
  }

  function drawChart() {
    var c = $('chart'), dpr = window.devicePixelRatio || 1;
    var wCss = c.clientWidth || 300, hCss = c.clientHeight || 110;
    if (c.width !== Math.round(wCss * dpr)) { c.width = Math.round(wCss * dpr); c.height = Math.round(hCss * dpr); }
    var ctx = c.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, wCss, hCss);
    var styles = getComputedStyle(document.documentElement);
    var colCd = styles.getPropertyValue('--cd').trim(), colCl = styles.getPropertyValue('--cl').trim(), colAx = styles.getPropertyValue('--muted').trim();
    var h = S.hist;
    ctx.font = '11px system-ui, sans-serif';
    ctx.fillStyle = colAx;
    if (h.length < 2) {
      ctx.fillText(S.geo && !S.geo.hasBody ? 'No objects: no forces to plot.' : 'Cd and Cl appear here after the start-up ramp.', 8, hCss / 2);
      return;
    }
    var t1 = h[h.length - 1].t, t0 = Math.max(h[0].t, t1 - M.historyWindow);
    var lo = Infinity, hi = -Infinity;
    h.forEach(function (p) { lo = Math.min(lo, p.cd, p.cl); hi = Math.max(hi, p.cd, p.cl); });
    if (hi - lo < 0.1) { hi += 0.05; lo -= 0.05; }
    var pad = 0.08 * (hi - lo); lo -= pad; hi += pad;
    var X = function (t) { return 34 + ((wCss - 40) * (t - t0)) / Math.max(1e-9, t1 - t0); };
    var Y = function (v) { return 6 + ((hCss - 22) * (hi - v)) / (hi - lo); };
    ctx.strokeStyle = colAx; ctx.globalAlpha = 0.35; ctx.lineWidth = 1;
    if (lo < 0 && hi > 0) { ctx.beginPath(); ctx.moveTo(34, Y(0)); ctx.lineTo(wCss - 6, Y(0)); ctx.stroke(); }
    ctx.globalAlpha = 1;
    ctx.fillText(hi.toFixed(2), 2, Y(hi) + 8);
    ctx.fillText(lo.toFixed(2), 2, Y(lo));
    ctx.fillText('t·U/L ' + t0.toFixed(0) + '–' + t1.toFixed(0), 34, hCss - 3);
    [['cd', colCd], ['cl', colCl]].forEach(function (k) {
      ctx.strokeStyle = k[1]; ctx.lineWidth = 1.5; ctx.beginPath();
      h.forEach(function (p, i) { var x = X(p.t), y = Y(p[k[0]]); if (i) ctx.lineTo(x, y); else ctx.moveTo(x, y); });
      ctx.stroke();
    });
    ctx.fillStyle = colCd; ctx.fillText('Cd', wCss - 44, hCss - 3);
    ctx.fillStyle = colCl; ctx.fillText('Cl', wCss - 22, hCss - 3);
  }

  function updatePlayButton() {
    var b = $('btn-play');
    b.textContent = S.running && !S.unstable ? 'Pause' : 'Run';
    b.setAttribute('aria-pressed', S.running ? 'true' : 'false');
  }

  /* ---------- start ---------- */

  function init() {
    var h = readHash();
    S.p = h.p; S.objs = h.objs; S.sel = S.objs.length ? 0 : -1;
    var q = new URLSearchParams(location.search);
    var b = coerce(param('backend'), q.get('backend'));
    if (b) S.p.backend = b;
    buildControls();
    setEditing($('grp-objects').open);
    bindOverlay();
    $('btn-play').addEventListener('click', function () {
      if (S.unstable) { resetFlow(); S.running = true; } else S.running = !S.running;
      updatePlayButton();
    });
    $('btn-reset').addEventListener('click', function () { resetFlow(); S.running = true; updatePlayButton(); });
    $('btn-defaults').addEventListener('click', function () {
      var keep = S.p.backend, d = sceneDefaults(S.p.scene);
      S.p = d.p; S.p.backend = keep; S.objs = d.objs; S.sel = S.objs.length ? 0 : -1;
      writeHash(); updateSampling(); createSolver();
    });
    $('btn-link').addEventListener('click', function () {
      writeHash();
      var btn = $('btn-link');
      var say = function (t) { btn.textContent = t; setTimeout(function () { btn.textContent = 'Copy link'; }, 1800); };
      if (navigator.clipboard && navigator.clipboard.writeText) {
        navigator.clipboard.writeText(location.href).then(function () { say('Link copied'); }, function () { say('Copy the address bar'); });
      } else say('Copy the address bar');
    });
    window.addEventListener('resize', function () { drawChart(); S.ovlDirty = true; });
    updatePlayButton();
    createSolver().then(function () { requestAnimationFrame(tick); });
  }

  // Exposed for testing in the browser console.
  L.app = {
    state: S,
    setParam: function (k, v) { setParam(param(k), v); },
    addObject: addObject,
    removeObject: removeObject,
    select: function (i) { S.sel = i; refreshObjectPanel(); S.ovlDirty = true; },
    setObject: function (k, v) { setObjectParam(L.OBJ_PARAMS.filter(function (d) { return d.key === k; })[0], v); },
    encodeObjects: encodeObjects, decodeObjects: decodeObjects,
  };

  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', init);
  else init();
})(window.LBM);
