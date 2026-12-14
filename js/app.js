/*
 * Pocket Flow 2D: user interface, main loop and force post-processing.
 * Builds the controls from LBM.PARAMS and LBM.OBJ_PARAMS, keeps the settings,
 * the object list and a sketched domain in the URL hash (so a link reproduces
 * a case), draws velocity vectors and the sketch on an overlay canvas, turns
 * freehand strokes into shapes (sketch.js), keeps an undo stack, and drives
 * whichever solver is active.
 *
 * A case goes through four steps, shown under the picture: Sketch (draw shapes),
 * Assign (say what each shape is), BCs (a condition per domain edge) and Solve.
 * In the first three the solver is stopped and the picture shows the lattice
 * cells as the solver will see them; the flow starts from rest when Solve passes
 * its checks, and going back to a set-up step stops it and clears the field.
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
    dom: null, // sketched domain { kind, pts | cx, cy, a, b, ang, bcs }, used by the custom scene
    domPicked: false, domEdge: -1, // domain selected, and which of its edge groups
    stage: 'solve', // step of the case: sketch, assign, bcs (set-up, flow off) or solve (flow on)
    mode: 'view', // picture mode from the step: draw (sketch), select (assign, bcs) or view (solve)
    editing: false, // a set-up step: the overlay takes the touches and shows the cells, the solver is stopped
    maskImg: null, // canvas with one pixel per cell for the set-up view, rebuilt with the geometry
    stroke: null, // stroke being drawn { id, pts } in units of H
    last: null, // last recognised stroke { fit, raw, obj } (obj: the object made from it, or 'dom')
    undo: [], // snapshots of { p, objs, dom, sel }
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
    return { p: p, objs: objs, dom: null };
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

  /* Objects in the hash: type,x,y,size,angle,ar,naca joined by '_' per object, objects by '*'.
   * Sketched objects add 'w' for a wall and their outline points, comma separated. */
  var OBJ_FIELDS = ['x', 'y', 'size', 'angle', 'ar', 'naca'];
  function encodeObjects(objs) {
    if (!objs.length) return 'none';
    return objs.map(function (o) {
      var a = [o.type].concat(OBJ_FIELDS.map(function (k) { return k === 'naca' ? o.naca : String(+(+o[k]).toFixed(4)); }));
      if (o.wall || o.pts) a.push(o.wall ? 'w' : '');
      if (o.pts) a.push([].concat.apply([], o.pts).map(function (v) { return String(+v.toFixed(4)); }).join(','));
      return a.join('_');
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
      o.wall = a[7] === 'w';
      if (o.type === 'polygon' || o.type === 'polyline') {
        var nums = String(a[8] || '').split(',').map(Number), pts = [];
        for (var j = 0; j + 1 < nums.length && pts.length < L.SKETCH.maxDomainPoints; j += 2) {
          if (isFinite(nums[j]) && isFinite(nums[j + 1])) pts.push([Math.max(-1, Math.min(1, nums[j])), Math.max(-1, Math.min(1, nums[j + 1]))]);
        }
        if (pts.length < (o.type === 'polygon' ? 3 : 2)) return;
        o.pts = pts;
      }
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
    if (scene === 'custom' && q.has('dom')) base.dom = L.decodeDomain(q.get('dom'));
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
    if (domainOn()) q.set('dom', L.encodeDomain(S.dom));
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
        var dh = document.createElement('div');
        dh.id = 'dom-bcs'; dh.hidden = true;
        det.appendChild(dh);
        var n = document.createElement('p');
        n.className = 'note'; n.id = 'bc-note';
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
    var dom = domainOn();
    L.PARAMS.forEach(function (d) {
      setControl(d, S.p[d.key]);
      var row = $('row-' + d.key);
      if (row) row.hidden = (d.edge && dom) || (d.when ? !d.when(S.p) : false);
      if (d.edge) {
        var h = $('head-' + d.edge);
        h.textContent = L.edgeLabel(d.edge, S.p);
        h.hidden = row.hidden;
        row.querySelector('.param-name').textContent = 'Condition';
      }
    });
    var note = $('bc-note');
    if (note) {
      note.textContent = dom
        ? 'These are the edges of the sketched domain. Pick an edge here, or in the BCs step tap it on the picture. Slanted and curved edges are followed by a staircase of cells; fixed velocity points along each edge\'s inward normal. Delete the domain to go back to the four box edges.'
        : 'Velocity and pressure are fixed by equilibrium populations; zero gradient copies the inner cell. Periodic edges come in pairs: setting one edge periodic sets the opposite edge too.';
    }
    refreshDomainBcs();
    refreshObjectPanel();
    refreshSketchItem();
    updateSketchBar();
  }

  function domainOn() { return S.p.scene === 'custom' && !!S.dom; }

  /* ---------- sketched domain: one condition per edge group ---------- */

  var DOM_BC = [
    { key: 'type', type: 'select', label: 'Condition', options: lbmPick(['velocity', 'pressure', 'zerograd', 'noslip']) },
    { key: 'u', type: 'range', label: 'Velocity into the domain / U', min: 0, max: 2, step: 0.05 },
    { key: 'cp', type: 'range', label: 'Pressure coefficient Cp', min: -2, max: 2, step: 0.05 },
  ];
  function lbmPick(keys) { var o = {}; keys.forEach(function (k) { o[k] = L.BC_TYPES[k].label; }); return o; }

  // Controls for edge group g, with ids prefixed by pre.
  function domainEdgeControls(host, g, pre) {
    DOM_BC.forEach(function (d) {
      host.appendChild(makeControl(d, function (v) { setDomainBc(g, d.key, v); }, pre));
    });
  }
  function showDomainEdgeControls(g, pre) {
    var bc = S.dom.bcs[g];
    DOM_BC.forEach(function (d) {
      setControl(d, bc[d.key], pre);
      $(pre + 'row-' + d.key).hidden = (d.key === 'u' && bc.type !== 'velocity') || (d.key === 'cp' && bc.type !== 'pressure');
    });
  }

  function refreshDomainBcs() {
    var host = $('dom-bcs');
    if (!host) return;
    var on = domainOn();
    host.hidden = !on;
    if (!on) { if (host.innerHTML) { host.innerHTML = ''; host.removeAttribute('data-key'); } return; }
    var groups = L.domainOutline(S.dom).groups;
    var key = groups.map(function (gr) { return gr.name; }).join('|');
    if (host.getAttribute('data-key') !== key) {
      host.innerHTML = '';
      host.setAttribute('data-key', key);
      groups.forEach(function (gr, g) {
        var box = document.createElement('div');
        box.className = 'dom-edge'; box.id = 'dedge-' + g;
        var h = document.createElement('div');
        h.className = 'edge-head';
        h.innerHTML = '<span class="swatch" id="dsw-' + g + '"></span>';
        h.appendChild(document.createTextNode(gr.name));
        box.appendChild(h);
        domainEdgeControls(box, g, 'd' + g + '-');
        host.appendChild(box);
      });
    }
    groups.forEach(function (gr, g) {
      showDomainEdgeControls(g, 'd' + g + '-');
      $('dsw-' + g).style.background = L.OVERLAY.bc[S.dom.bcs[g].type];
      $('dedge-' + g).classList.toggle('on', S.domPicked && S.domEdge === g);
    });
  }

  function setDomainBc(g, key, v) {
    var bc = S.dom && S.dom.bcs[g];
    if (!bc || v === undefined || v === bc[key]) { refreshControls(); return; }
    pushUndo('d' + g + key);
    bc[key] = v;
    objectsChanged();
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
    if (['scene', 'geometry', 'live', 'reset'].indexOf(d.apply) >= 0) pushUndo('p' + d.key);
    S.p[d.key] = v;
    if (d.edge && d.key === 'bc' + d.edge) pairPeriodic(d.edge, v, old);
    switch (d.apply) {
      case 'scene':
        S.objs = L.applyScene(S.p, v);
        S.dom = null; S.last = null; S.domPicked = false; S.domEdge = -1;
        S.sel = S.objs.length ? 0 : -1;
        if (S.solver) { rebuildGeometry(); resetFlow(); }
        if (v === 'custom') { S.sel = -1; setStage('sketch'); }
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
      if (L.OBJECTS[k].sketchOnly) return;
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
    note.textContent = 'Use Draw under the picture to sketch shapes with a finger, and Select to pick and drag them. Re, Cd, Cl and St use the first solid object\'s length; Cd and Cl add up the force on all solid objects (walls carry none). A sphere is shown by its 2D section, a cylinder.';
    det.appendChild(note);
  }

  function refreshObjectPanel() {
    var list = $('obj-list');
    if (!list) return;
    if (S.sel >= S.objs.length) S.sel = S.objs.length - 1;
    var html = '';
    if (domainOn()) html += '<button type="button" class="chip' + (S.domPicked ? ' on' : '') + '" data-i="dom">Domain</button>';
    S.objs.forEach(function (o, i) {
      html += '<button type="button" class="chip' + (i === S.sel ? ' on' : '') + '" data-i="' + i + '">' +
        (i + 1) + ' · ' + L.OBJECTS[o.type].short + (o.wall ? ' (wall)' : '') + '</button>';
    });
    if (!html) html = '<p class="note">No objects. Pick a shape above and press Add, or draw one on the picture.</p>';
    if (list.innerHTML !== html) {
      list.innerHTML = html;
      Array.prototype.forEach.call(list.querySelectorAll('.chip'), function (b) {
        b.addEventListener('click', function () {
          var v = b.getAttribute('data-i');
          if (v === 'dom') selectDomain(S.domEdge >= 0 ? S.domEdge : -1); else selectObject(+v);
        });
      });
    }
    $('obj-add').disabled = S.objs.length >= M.maxObjects;
    $('obj-dup').disabled = S.objs.length >= M.maxObjects;
    var o = S.domPicked ? null : S.objs[S.sel];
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
    pushUndo();
    var spot = freeSpot(L.OBJECTS[type].size);
    S.objs.push(L.newObject(type, +spot.x.toFixed(3), +spot.y.toFixed(3)));
    S.sel = S.objs.length - 1; S.domPicked = false;
    objectsChanged();
  }

  function duplicateObject() {
    var o = S.objs[S.sel];
    if (!o || S.objs.length >= M.maxObjects) return;
    pushUndo();
    var n = JSON.parse(JSON.stringify(o));
    n.y = Math.min(0.95, o.y + Math.max(0.1, o.size * 0.8));
    if (n.y >= 0.95) n.y = Math.max(0.05, o.y - Math.max(0.1, o.size * 0.8));
    S.objs.push(n);
    S.sel = S.objs.length - 1;
    objectsChanged();
  }

  function removeObject() {
    if (S.sel < 0) return;
    pushUndo();
    S.objs.splice(S.sel, 1);
    S.sel = Math.min(S.sel, S.objs.length - 1);
    objectsChanged();
  }

  // Delete: the selected object, or the sketched domain (the box edges come back).
  function deleteSelected() {
    if (S.domPicked && S.dom) {
      pushUndo();
      S.dom = null; S.domPicked = false; S.domEdge = -1;
      objectsChanged();
    } else if (S.sel >= 0 && !S.domPicked) {
      removeObject();
      S.sel = -1;
      refreshControls();
    }
  }

  function setObjectParam(d, v) {
    var o = S.objs[S.sel];
    if (!o || v === undefined || v === '' || v === o[d.key]) { refreshObjectPanel(); return; }
    pushUndo('o' + S.sel + d.key);
    o[d.key] = v;
    objectsChanged();
  }

  function selectObject(i) { S.sel = i; S.domPicked = false; S.domEdge = -1; S.ovlDirty = true; refreshControls(); }
  function selectDomain(g) { S.sel = -1; S.domPicked = true; S.domEdge = g; S.ovlDirty = true; refreshControls(); }

  // Geometry follows the objects and the domain; the flow is kept (freed cells start at rest).
  function objectsChanged(deferred) {
    S.ovlDirty = true;
    if (deferred) { S.geoDirty = true; return; }
    S.geoDirty = false;
    if (S.solver) { rebuildGeometry(); applySim(); clearHistory(); }
    refreshControls();
    updateStats(true);
    writeHash();
  }

  /* ---------- undo ---------- */

  // A snapshot before each change. Changes with the same tag within a short time (a slider being
  // dragged) share one snapshot.
  function pushUndo(tag) {
    var now = Date.now(), top = S.undo[S.undo.length - 1];
    if (tag && top && top.tag === tag && now - top.t < 1500) { top.t = now; return; }
    S.undo.push({ s: JSON.stringify({ p: S.p, objs: S.objs, dom: S.dom, sel: S.sel, domPicked: S.domPicked }), tag: tag || '', t: now });
    if (S.undo.length > L.SKETCH.undoDepth) S.undo.shift();
    updateSketchBar();
  }

  function undo() {
    var u = S.undo.pop();
    if (!u) return;
    var st = JSON.parse(u.s), reset = st.p.ny !== S.p.ny || st.p.backend !== S.p.backend;
    S.p = st.p; S.objs = st.objs; S.dom = st.dom; S.sel = st.sel; S.domPicked = st.domPicked;
    S.domEdge = -1; S.last = null; S.ovlDirty = true;
    if (reset) createSolver();
    else if (S.solver) { rebuildGeometry(); applySim(); clearHistory(); updateSampling(); }
    refreshControls(); updateLegend(); updateStats(true); writeHash();
  }

  /* ---------- sketching ---------- */

  var SK = L.SKETCH;
  var STAGES = ['sketch', 'assign', 'bcs', 'solve'];
  var STAGE_MODE = { sketch: 'draw', assign: 'select', bcs: 'select', solve: 'view' };
  var STAGE_HINT = {
    sketch: 'Draw one shape per stroke; each snaps to a line, circle, ellipse, rectangle or polygon. Draw the flow domain as one large closed shape, then obstacles inside it. The flow is off until you press Solve.',
    assign: 'Tap a shape, then choose below whether it is a solid obstacle, a wall or the flow domain. Drag a shape to move it.',
    bcs: 'Tap a domain edge, or pick it below, and set its condition. The case needs an inlet and an outlet.',
    bcsBox: 'This case uses the four box edges. Set them under Boundary conditions below, then press Solve.',
    solve: '',
  };

  // Picture mode: what a touch on the picture does.
  function setMode(m) {
    S.mode = m; S.editing = m !== 'view';
    var c = $('ovl');
    c.classList.toggle('editing', S.editing);
    c.classList.toggle('drawing', m === 'draw');
    S.stroke = null; S.ovlDirty = true;
  }

  /* What stops a sketched case from solving: [{ msg, stage }] (the step that fixes it), empty when ready.
   * A preset scene brings its own conditions and is not checked. */
  function caseProblems() {
    if (S.p.scene !== 'custom') return [];
    if (!S.dom) {
      var closed = S.objs.some(function (o) { return CLOSED_TYPES.indexOf(o.type) >= 0; });
      return [{ stage: closed ? 'assign' : 'sketch', msg: 'There is no flow domain yet. ' + (closed
        ? 'Tap a closed shape and set Use as to Flow domain boundary, or draw a large closed shape in Sketch.'
        : 'Draw the domain as one large closed shape.') }];
    }
    var inlet = false, outlet = false;
    S.dom.bcs.forEach(function (bc) {
      if (bc.type === 'velocity' && bc.u > 0) inlet = true;
      if (bc.type === 'pressure' || bc.type === 'zerograd') outlet = true;
    });
    var out = [];
    if (!inlet) out.push({ stage: 'bcs', msg: 'No inlet yet: set one domain edge to Fixed velocity with a speed above 0.' });
    if (!outlet) out.push({ stage: 'bcs', msg: 'No outlet yet: set one domain edge to Fixed pressure or Zero gradient so the flow can leave.' });
    return out;
  }

  // Go to a step. Solve runs only when the case passes its checks; otherwise the step that fixes the
  // first problem opens with the reason. Leaving Solve stops the solver and clears the field.
  function setStage(st) {
    if (STAGES.indexOf(st) < 0) return false;
    if (st === 'solve') {
      var bad = caseProblems();
      if (bad.length) {
        setStage(bad[0].stage);
        setHint(bad.map(function (b) { return b.msg; }).join(' '), true);
        return false;
      }
    }
    var was = S.stage;
    S.stage = st;
    setMode(STAGE_MODE[st]);
    if (st === 'solve') {
      S.sel = -1; S.domPicked = false; S.domEdge = -1; S.last = null;
      if (S.solver && was !== 'solve') { if (S.geoDirty) objectsChanged(); rebuildGeometry(); resetFlow(); }
      S.running = true;
    } else {
      if (was === 'solve') { S.running = false; if (S.solver) resetFlow(); }
      if (st === 'bcs') {
        S.sel = -1; S.last = null;
        if (domainOn()) { S.domPicked = true; if (S.domEdge < 0) S.domEdge = 0; }
        else { S.domPicked = false; S.domEdge = -1; var g = $('grp-bc'); if (g) g.open = true; }
      }
    }
    setHint(st === 'bcs' && !domainOn() ? STAGE_HINT.bcsBox : STAGE_HINT[st]);
    refreshControls();
    updatePlayButton();
    updateStats(true);
    return true;
  }

  // Start again from an empty picture: custom scene, no shapes, no domain, Sketch step.
  function newSketch() {
    pushUndo();
    S.p.scene = 'custom';
    S.objs = L.applyScene(S.p, 'custom');
    S.dom = null; S.last = null; S.sel = -1; S.domPicked = false; S.domEdge = -1;
    if (S.solver) { rebuildGeometry(); resetFlow(); }
    setStage('sketch');
    objectsChanged();
  }

  function updateSteps() {
    if (!$('steps')) return;
    var custom = S.p.scene === 'custom', bad = caseProblems();
    var done = {
      sketch: !custom || S.objs.length > 0 || !!S.dom,
      assign: !custom || !!S.dom,
      bcs: !custom || (!!S.dom && !bad.length),
      solve: S.stage === 'solve',
    };
    STAGES.forEach(function (k, i) {
      var b = $('step-' + k);
      if (k === S.stage) b.setAttribute('aria-current', 'step'); else b.removeAttribute('aria-current');
      b.classList.toggle('done', done[k]);
      b.querySelector('.n').textContent = done[k] && k !== S.stage ? '✓' : String(i + 1);
    });
  }

  function setHint(t, bad) { var h = $('sketch-hint'); h.textContent = t; h.hidden = !t; h.classList.toggle('bad', !!bad); }

  function updateSketchBar() {
    var u = $('btn-undo'), d = $('btn-delete');
    if (!u) return;
    u.hidden = d.hidden = !S.editing;
    u.disabled = !S.undo.length;
    d.disabled = !((S.domPicked && S.dom && S.stage !== 'bcs') || (!S.domPicked && S.objs[S.sel]));
    updateSteps();
  }

  var SHAPE_LABEL = { line: 'Straight line', polyline: 'Polyline', circle: 'Circle', ellipse: 'Ellipse', rect: 'Rectangle', polygon: 'Polygon' };
  var ROLE_LABEL = { solid: 'Solid object (forces counted)', wall: 'Wall (no force read-out)', domain: 'Flow domain boundary' };
  var CLOSED_TYPES = ['circle', 'ellipse', 'rect', 'polygon', 'triangle'];

  // The row under the picture: shape and role of the selection, or the condition of a picked domain edge.
  function buildSketchItem() {
    var host = $('sketch-item');
    var shape = makeControl({ key: 'shape', type: 'select', label: 'Recognised as', options: {} }, function (v) { convertLast(v); }, 'k-');
    var role = makeControl({ key: 'role', type: 'select', label: 'Use as', options: ROLE_LABEL }, function (v) { setRole(v); }, 'k-');
    host.appendChild(shape); host.appendChild(role);
    var chips = document.createElement('div');
    chips.className = 'edge-chips'; chips.id = 'k-chips';
    host.appendChild(chips);
    var edge = document.createElement('div');
    edge.id = 'k-edge';
    var h = document.createElement('div');
    h.className = 'edge-head'; h.id = 'k-edge-head';
    edge.appendChild(h);
    DOM_BC.forEach(function (d) {
      edge.appendChild(makeControl(d, function (v) { setDomainBc(S.domEdge, d.key, v); }, 'k-'));
    });
    host.appendChild(edge);
  }

  // Under the picture, by step. Sketch and Assign: shape and role of the selection. BCs: a chip per
  // domain edge group and the condition of the picked one.
  function refreshSketchItem() {
    var host = $('sketch-item');
    if (!host) return;
    var o = S.domPicked ? null : S.objs[S.sel], dom = S.domPicked && domainOn(), bcs = S.stage === 'bcs';
    host.hidden = !S.editing || (bcs ? !domainOn() : !(o || dom));
    if (host.hidden) return;
    var lastHere = !bcs && S.last && (dom ? S.last.obj === 'dom' : S.last.obj === o);
    var shapeRow = $('k-row-shape'), sel = $('k-in-shape');
    shapeRow.hidden = !lastHere;
    if (lastHere) {
      var opts = S.last.fit.options.filter(function (k) { return !(dom && (k === 'line' || k === 'polyline')); });
      var html = opts.map(function (k) { return '<option value="' + k + '">' + SHAPE_LABEL[k] + '</option>'; }).join('');
      if (sel.innerHTML !== html) sel.innerHTML = html;
      sel.value = S.last.fit.kind;
    }
    $('k-row-role').hidden = bcs;
    if (!bcs) {
      var role = dom ? 'domain' : o.wall ? 'wall' : 'solid', rs = $('k-in-role');
      rs.value = role;
      rs.querySelector('option[value="domain"]').disabled = !dom && CLOSED_TYPES.indexOf(o.type) < 0;
    }
    var chips = $('k-chips');
    chips.hidden = !bcs;
    if (bcs) {
      var groups = L.domainOutline(S.dom).groups, ch = '';
      groups.forEach(function (gr, g) {
        ch += '<button type="button" class="chip' + (g === S.domEdge ? ' on' : '') + '" data-g="' + g + '">' +
          '<span class="swatch" style="background:' + L.OVERLAY.bc[S.dom.bcs[g].type] + '"></span>' + gr.name + '</button>';
      });
      if (chips.innerHTML !== ch) {
        chips.innerHTML = ch;
        Array.prototype.forEach.call(chips.querySelectorAll('.chip'), function (b) {
          b.addEventListener('click', function () { selectDomain(+b.getAttribute('data-g')); });
        });
      }
    }
    var showEdge = bcs && dom && S.domEdge >= 0 && S.dom.bcs[S.domEdge];
    $('k-edge').hidden = !showEdge;
    if (showEdge) {
      $('k-edge-head').textContent = L.domainOutline(S.dom).groups[S.domEdge].name;
      showDomainEdgeControls(S.domEdge, 'k-');
    }
  }

  function strokeBox(raw) {
    var b = { x0: Infinity, x1: -Infinity, y0: Infinity, y1: -Infinity };
    raw.forEach(function (q) { b.x0 = Math.min(b.x0, q[0]); b.x1 = Math.max(b.x1, q[0]); b.y0 = Math.min(b.y0, q[1]); b.y1 = Math.max(b.y1, q[1]); });
    return b;
  }

  // Default role of a new stroke: a closed shape that covers much of the picture or touches two of
  // its sides is the domain, other closed shapes are solid objects, open strokes are walls.
  function defaultRole(fit, raw) {
    if (!fit.closed) return 'wall';
    var b = strokeBox(raw), A = M.aspect, t = 2 * SK.edgeSnap;
    var touches = (b.x0 < t) + (b.x1 > A - t) + (b.y0 < t) + (b.y1 > 1 - t);
    return (b.x1 - b.x0) * (b.y1 - b.y0) >= SK.domainMinFraction * A || touches >= 2 ? 'domain' : 'solid';
  }

  // Put a fitted stroke into the case as the given role, in place of the current target if replace.
  function placeFit(fit, role, raw, replace) {
    var at = S.objs.length;
    if (replace) {
      if (S.last && S.last.obj === 'dom') S.dom = null;
      else if (S.last) { var i = S.objs.indexOf(S.last.obj); if (i >= 0) { S.objs.splice(i, 1); at = i; } }
    }
    if (role === 'domain' && fit.closed) {
      S.dom = L.domainFromFit(fit);
      S.p.scene = 'custom';
      S.sel = -1; S.domPicked = true; S.domEdge = -1;
      S.last = { fit: fit, raw: raw, obj: 'dom' };
    } else {
      if (S.objs.length >= M.maxObjects) { setHint('Up to ' + M.maxObjects + ' shapes. Delete one first.'); return false; }
      var o = L.objectFromFit(fit, role === 'wall');
      S.objs.splice(at, 0, o);
      S.sel = at; S.domPicked = false; S.domEdge = -1;
      S.last = { fit: fit, raw: raw, obj: o };
    }
    return true;
  }

  // A finished stroke (points in units of H).
  function finishStroke(raw) {
    var fit = L.recognizeStroke(raw);
    if (!fit) { // a tap: select what is under it
      var q = raw[0], hit = pickAt(q[0], q[1], 22 / ($('ovl').clientHeight || 300));
      if (hit) { if (hit.dom) selectDomain(hit.edge); else selectObject(hit.obj); }
      return;
    }
    pushUndo();
    var role = defaultRole(fit, raw);
    if (!placeFit(fit, role, raw, false)) { S.undo.pop(); return; }
    var name = SHAPE_LABEL[fit.kind].toLowerCase();
    setHint('Recognised ' + (/^[aeiou]/.test(name) ? 'an ' : 'a ') + name + ', used as ' + (role === 'domain' ? 'the flow domain' : role === 'wall' ? 'a wall' : 'a solid object') + '. Change either below if that is wrong.');
    objectsChanged();
  }

  // The last stroke, fitted again as another shape.
  function convertLast(kind) {
    if (!S.last || kind === S.last.fit.kind || S.last.fit.options.indexOf(kind) < 0) { refreshSketchItem(); return; }
    var fit = L.fitStroke(S.last.raw, kind);
    if (!fit) { refreshSketchItem(); return; }
    fit.options = S.last.fit.options;
    var role = S.last.obj === 'dom' ? 'domain' : S.last.obj.wall ? 'wall' : 'solid';
    pushUndo();
    placeFit(fit, role, S.last.raw, true);
    objectsChanged();
  }

  // Change what the selection is: solid object, wall, or the flow domain.
  function setRole(role) {
    var o = S.domPicked ? null : S.objs[S.sel], dom = S.domPicked && S.dom;
    var cur = dom ? 'domain' : o ? (o.wall ? 'wall' : 'solid') : null;
    if (!cur || role === cur) return;
    var lastHere = S.last && (dom ? S.last.obj === 'dom' : S.last.obj === o);
    pushUndo();
    if (lastHere && (role !== 'domain' || S.last.fit.closed)) { placeFit(S.last.fit, role, S.last.raw, true); objectsChanged(); return; }
    if (o && role !== 'domain') { o.wall = role === 'wall'; objectsChanged(); return; }
    if (o) { // object to domain
      var d = L.domainFromObject(o);
      if (!d) { S.undo.pop(); refreshSketchItem(); return; }
      S.objs.splice(S.sel, 1);
      S.dom = L.defaultDomainBcs(L.snapDomain(d));
      S.p.scene = 'custom'; S.sel = -1; S.domPicked = true; S.domEdge = -1;
    } else { // domain to object
      if (S.objs.length >= M.maxObjects) { S.undo.pop(); setHint('Up to ' + M.maxObjects + ' shapes. Delete one first.'); refreshSketchItem(); return; }
      S.objs.push(L.objectFromDomain(S.dom, role === 'wall'));
      S.dom = null; S.domPicked = false; S.domEdge = -1; S.sel = S.objs.length - 1;
    }
    S.last = null;
    objectsChanged();
  }

  /* Outline of an object in units of H, for drawing and picking: { pts, closed }. */
  function objectOutline(o) {
    var A = M.aspect, X = o.x * A, Y = o.y, Lh = o.size, a = (-o.angle * Math.PI) / 180, ca = Math.cos(a), sa = Math.sin(a);
    var tw = function (loc, closed) { return { closed: closed, pts: loc.map(function (q) { return [X + q[0] * ca - q[1] * sa, Y + q[0] * sa + q[1] * ca]; }) }; };
    var ring = function (rx, ry) { var out = []; for (var k = 0; k < 40; k++) { var t = (k * 2 * Math.PI) / 40; out.push([rx * Math.cos(t), ry * Math.sin(t)]); } return out; };
    var box = function (hx, hy) { return [[-hx, -hy], [hx, -hy], [hx, hy], [-hx, hy]]; };
    switch (o.type) {
      case 'circle': return tw(ring(Lh / 2, Lh / 2), true);
      case 'ellipse': return tw(ring(Lh / 2, (Lh * o.ar) / 2), true);
      case 'rect': return tw(box(Lh / 2, (Lh * o.ar) / 2), true);
      case 'plate': return tw([[-Lh / 2, 0], [Lh / 2, 0]], false);
      case 'triangle': var d = o.ar * Lh; return tw([[-d / 2, 0], [d / 2, -Lh / 2], [d / 2, Lh / 2]], true);
      case 'polygon': return { closed: true, pts: L.objectPoints(o) };
      case 'polyline': return { closed: false, pts: L.objectPoints(o) };
      case 'naca':
        var af = L.parseNaca(o.naca) || L.parseNaca('0012'), up = [], lo = [];
        for (var k2 = 0; k2 <= 24; k2++) {
          var xc = 0.5 * (1 - Math.cos((Math.PI * k2) / 24));
          var yt = 5 * af.t * (0.2969 * Math.sqrt(xc) - 0.126 * xc - 0.3516 * xc * xc + 0.2843 * xc * xc * xc - 0.1036 * xc * xc * xc * xc);
          var yc = af.m > 0 ? (xc < af.p ? (af.m / (af.p * af.p)) * (2 * af.p * xc - xc * xc) : (af.m / ((1 - af.p) * (1 - af.p))) * (1 - 2 * af.p + 2 * af.p * xc - xc * xc)) : 0;
          up.push([(xc - 0.25) * Lh, (yc + yt) * Lh]); lo.push([(xc - 0.25) * Lh, (yc - yt) * Lh]);
        }
        return tw(up.concat(lo.reverse()), true);
    }
    return tw(ring(Lh / 2, Lh / 2), true);
  }

  function distToPath(X, Y, pts, closed) {
    var d = Infinity, n = pts.length;
    for (var i = 0; i < (closed ? n : n - 1); i++) d = Math.min(d, L.segDist([X, Y], pts[i], pts[(i + 1) % n]));
    if (n === 1) d = Math.hypot(X - pts[0][0], Y - pts[0][1]);
    return d;
  }

  /* What is under (X, Y), in units of H: { obj: i } or { dom: true, edge: g } or null. reach in H. */
  function pickAt(X, Y, reach, edgesOnly) {
    reach = Math.max(reach || 0, SK.pickRadius);
    var best = null, bestD = Infinity;
    if (!edgesOnly) S.objs.forEach(function (o, i) {
      var ol = objectOutline(o);
      var d = ol.closed && L.pointInPolygon(X, Y, ol.pts) ? 0 : distToPath(X, Y, ol.pts, ol.closed);
      if (d <= reach && d < bestD) { bestD = d; best = { obj: i }; }
    });
    if (domainOn() && bestD > 0) {
      var out = L.domainOutline(S.dom), n = out.pts.length;
      for (var e = 0; e < n; e++) {
        var dd = L.segDist([X, Y], out.pts[e], out.pts[(e + 1) % n]);
        if (dd <= reach && dd < bestD) { bestD = dd; best = { dom: true, edge: out.edgeGroup[e] }; }
      }
    }
    return best;
  }

  /* ---------- overlay: velocity vectors, sketch, picking and dragging ---------- */

  function overlaySize() {
    var c = $('ovl'), dpr = window.devicePixelRatio || 1;
    var w = c.clientWidth || 1, h = c.clientHeight || 1;
    if (c.width !== Math.round(w * dpr) || c.height !== Math.round(h * dpr)) {
      c.width = Math.round(w * dpr); c.height = Math.round(h * dpr); S.ovlDirty = true;
    }
    return { c: c, w: w, h: h, dpr: dpr };
  }

  // A path in units of H, stroked with a halo then the colour.
  function strokePath(ctx, o, pts, closed, col, width, dash) {
    if (!pts.length) return;
    var A = M.aspect, halo = L.OVERLAY.markerHalo;
    ctx.beginPath();
    pts.forEach(function (q, i) {
      var X = (q[0] / A) * o.w, Y = (1 - q[1]) * o.h;
      if (i) ctx.lineTo(X, Y); else ctx.moveTo(X, Y);
    });
    if (closed) ctx.closePath();
    ctx.lineCap = 'round'; ctx.lineJoin = 'round';
    ctx.setLineDash(dash || []);
    ctx.strokeStyle = halo[0]; ctx.lineWidth = width + halo[1]; ctx.stroke();
    ctx.strokeStyle = col; ctx.lineWidth = width; ctx.stroke();
    ctx.setLineDash([]);
  }

  // One pixel per lattice cell, coloured by what the solver will do there (LBM.OVERLAY.pre and .bc).
  function buildMaskImage() {
    var g = S.geo, MK = L.MASK, P = L.OVERLAY.pre, hex = function (h) { return [1, 3, 5].map(function (i) { return parseInt(h.substr(i, 2), 16); }); };
    var col = {};
    col[MK.FLUID] = P.fluid; col[MK.WALL] = P.outside; col[MK.OBJECT] = P.solid; col[MK.SKETCH_WALL] = P.solid;
    col[MK.VELOCITY] = hex(L.OVERLAY.bc.velocity); col[MK.PRESSURE] = hex(L.OVERLAY.bc.pressure); col[MK.ZEROGRAD] = hex(L.OVERLAY.bc.zerograd);
    var c = S.maskImg || document.createElement('canvas');
    c.width = g.nx; c.height = g.ny;
    var cx = c.getContext('2d'), im = cx.createImageData(g.nx, g.ny), d = im.data, low = (1 << MK.DIR_SHIFT) - 1;
    for (var y = 0; y < g.ny; y++) {
      for (var x = 0; x < g.nx; x++) {
        var k = col[g.mask[y * g.nx + x] & low] || P.outside, q = 4 * ((g.ny - 1 - y) * g.nx + x); // row 0 is the bottom
        d[q] = k[0]; d[q + 1] = k[1]; d[q + 2] = k[2]; d[q + 3] = 255;
      }
    }
    cx.putImageData(im, 0, 0);
    S.maskImg = c; S.maskFor = g;
  }

  // Set-up view: the cells, opaque over the (stopped) flow field, and a note that the flow is off.
  function drawSetup(ctx, o) {
    if (!S.geo) return;
    if (S.maskFor !== S.geo) buildMaskImage();
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(S.maskImg, 0, 0, o.w, o.h);
    ctx.font = '600 12px system-ui, sans-serif';
    ctx.fillStyle = L.OVERLAY.preLabel;
    ctx.fillText('Set-up view · flow off · ' + S.nx + ' × ' + S.ny + ' cells', 8, 16);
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
    if (S.editing) drawSetup(ctx, o);
    else if (vecOn) {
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
    if (!S.editing) return;
    if (!domainOn() && S.geo) { // box edges of a preset, coloured by condition
      S.geo.segs.forEach(function (sg) {
        var A = M.aspect, a0 = sg.a / (sg.edge === 'B' || sg.edge === 'T' ? nx : ny), a1 = sg.b / (sg.edge === 'B' || sg.edge === 'T' ? nx : ny);
        var pts = sg.edge === 'L' ? [[0, a0], [0, a1]] : sg.edge === 'R' ? [[A, a0], [A, a1]] : sg.edge === 'B' ? [[a0 * A, 0], [a1 * A, 0]] : sg.edge === 'T' ? [[a0 * A, 1], [a1 * A, 1]] : null;
        if (pts) strokePath(ctx, o, pts, false, L.OVERLAY.bc[sg.type] || L.OVERLAY.markerOther, 3);
      });
    }
    var pick = getComputedStyle(document.documentElement).getPropertyValue('--pick').trim() || '#ff3da8';
    // Domain edges, coloured by condition; the picked edge group is thicker.
    if (domainOn()) {
      var out = L.domainOutline(S.dom), n = out.pts.length;
      for (var e = 0; e < n; e++) {
        var gi = out.edgeGroup[e], on = S.domPicked && (S.domEdge < 0 || S.domEdge === gi);
        var thick = S.stage === 'bcs' ? S.domEdge === gi : on;
        strokePath(ctx, o, [out.pts[e], out.pts[(e + 1) % n]], false, L.OVERLAY.bc[S.dom.bcs[gi].type], thick ? 4.5 : 2.5, thick || S.stage === 'bcs' ? null : [6, 4]);
      }
    }
    ctx.font = '600 12px system-ui, sans-serif';
    S.objs.forEach(function (ob, i) {
      var ol = objectOutline(ob), on = i === S.sel && !S.domPicked, col = on ? pick : L.OVERLAY.markerOther;
      strokePath(ctx, o, ol.pts, ol.closed, col, on ? 2.5 : 1.2, on ? [5, 4] : [2, 4]);
      var top = ol.pts.reduce(function (b, q) { return q[1] > b[1] ? q : b; }, ol.pts[0]);
      ctx.fillStyle = col;
      ctx.fillText(String(i + 1), (top[0] / M.aspect) * o.w + 4, (1 - top[1]) * o.h - 4);
    });
    if (S.stroke && S.stroke.pts.length > 1) {
      strokePath(ctx, o, S.stroke.pts, false, L.OVERLAY.stroke[1], 2.5);
    }
  }

  var drag = null;
  // Pointer position as fractions of the picture (x of Lx, y of H, y up) and in units of H.
  function pointerPos(e) {
    var r = $('ovl').getBoundingClientRect();
    var x = (e.clientX - r.left) / r.width, y = 1 - (e.clientY - r.top) / r.height;
    return { x: x, y: y, X: x * M.aspect, Y: y, r: r };
  }
  function clampPos(v) { return Math.min(1, Math.max(0, +v.toFixed(3))); }

  function bindOverlay() {
    var c = $('ovl');
    c.addEventListener('pointerdown', function (e) {
      if (!S.editing) return;
      e.preventDefault();
      try { c.setPointerCapture(e.pointerId); } catch (err) { /* older browsers */ }
      var pt = pointerPos(e);
      if (S.mode === 'draw') { S.stroke = { id: e.pointerId, pts: [[pt.X, pt.Y]] }; S.ovlDirty = true; return; }
      var hit = pickAt(pt.X, pt.Y, 22 / pt.r.height, S.stage === 'bcs');
      if (S.stage === 'bcs') { if (hit) selectDomain(hit.edge); return; } // BCs: edges only, the pick stays
      if (!hit) { S.sel = -1; S.domPicked = false; S.domEdge = -1; S.ovlDirty = true; refreshControls(); return; }
      if (hit.dom) { selectDomain(hit.edge); return; }
      selectObject(hit.obj);
      var o = S.objs[S.sel];
      drag = { id: e.pointerId, dx: o.x - pt.x, dy: o.y - pt.y, moved: false };
    });
    c.addEventListener('pointermove', function (e) {
      if (S.stroke && e.pointerId === S.stroke.id) {
        var q = pointerPos(e), last = S.stroke.pts[S.stroke.pts.length - 1];
        if (Math.hypot(q.X - last[0], q.Y - last[1]) > 0.004) { S.stroke.pts.push([q.X, q.Y]); S.ovlDirty = true; }
        return;
      }
      if (!drag || e.pointerId !== drag.id) return;
      var pt = pointerPos(e), o = S.objs[S.sel];
      if (!o) return;
      if (!drag.moved) { pushUndo(); drag.moved = true; }
      o.x = clampPos(pt.x + drag.dx); o.y = clampPos(pt.y + drag.dy);
      objectsChanged(true);
      setControl(L.OBJ_PARAMS[0], o.x, 'o-'); setControl(L.OBJ_PARAMS[1], o.y, 'o-');
    });
    var end = function (e) {
      if (S.stroke && e.pointerId === S.stroke.id) {
        var pts = S.stroke.pts;
        S.stroke = null; S.ovlDirty = true;
        if (e.type === 'pointerup') finishStroke(pts);
        return;
      }
      if (!drag || e.pointerId !== drag.id) return;
      var moved = drag.moved;
      drag = null;
      if (moved) objectsChanged();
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
    S.geo = L.buildGeometry(S.nx, S.ny, S.p, S.objs, S.dom);
    S.solver.setGeometry(S.geo);
    S.ovlDirty = true;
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
    var want = S.stage === 'solve' && S.running && !S.unstable ? spf() : 0;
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
    var b = $('btn-play'), solving = S.stage === 'solve';
    b.textContent = !solving ? 'Solve' : S.running && !S.unstable ? 'Pause' : 'Run';
    b.setAttribute('aria-pressed', solving && S.running ? 'true' : 'false');
    $('btn-reset').disabled = !solving;
  }

  /* ---------- start ---------- */

  function init() {
    var h = readHash();
    S.p = h.p; S.objs = h.objs; S.dom = h.dom; S.sel = S.objs.length ? 0 : -1;
    var q = new URLSearchParams(location.search);
    var b = coerce(param('backend'), q.get('backend'));
    if (b) S.p.backend = b;
    buildSketchItem();
    buildControls();
    bindOverlay();
    STAGES.forEach(function (k) { $('step-' + k).addEventListener('click', function () { setStage(k); }); });
    setStage(S.p.scene === 'custom' && !S.dom ? 'sketch' : 'solve');
    $('btn-new').addEventListener('click', newSketch);
    $('btn-undo').addEventListener('click', undo);
    $('btn-delete').addEventListener('click', deleteSelected);
    $('btn-play').addEventListener('click', function () {
      if (S.stage !== 'solve') { setStage('solve'); return; }
      if (S.unstable) { resetFlow(); S.running = true; } else S.running = !S.running;
      updatePlayButton();
    });
    $('btn-reset').addEventListener('click', function () { resetFlow(); S.running = true; updatePlayButton(); });
    $('btn-defaults').addEventListener('click', function () {
      pushUndo();
      var keep = S.p.backend, d = sceneDefaults(S.p.scene);
      S.p = d.p; S.p.backend = keep; S.objs = d.objs; S.dom = null; S.domPicked = false; S.last = null; S.sel = S.objs.length ? 0 : -1;
      writeHash(); updateSampling();
      createSolver().then(function () { setStage(S.p.scene === 'custom' ? 'sketch' : S.stage); });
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
    select: function (i) { selectObject(i); },
    selectDomain: selectDomain,
    setStage: setStage,
    newSketch: newSketch,
    problems: caseProblems,
    undo: undo,
    deleteSelected: deleteSelected,
    // A stroke in units of H (X 0..aspect, Y 0..1, Y up), as if drawn in the Sketch step.
    stroke: function (pts) { finishStroke(pts); },
    convertLast: convertLast,
    setRole: setRole,
    setDomainBc: setDomainBc,
    setObject: function (k, v) { setObjectParam(L.OBJ_PARAMS.filter(function (d) { return d.key === k; })[0], v); },
    encodeObjects: encodeObjects, decodeObjects: decodeObjects,
  };

  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', init);
  else init();
})(window.LBM);
