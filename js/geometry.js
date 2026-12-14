/*
 * Pocket Flow 2D: geometry and boundary data.
 *
 * Builds, for the current scene, objects and edge conditions:
 *   mask   one code per cell (LBM.MASK): fluid, solid object, solid wall,
 *          or an edge boundary cell with the direction of its inner neighbour
 *   aux    three floats per cell, stored as aux[c], aux[N + c], aux[2N + c]:
 *            fixed-velocity cells: the target velocity / U (x, y), with the profile
 *            fixed-pressure cells: the pressure coefficient Cp in aux[c]
 *            fluid cells: the sponge weight s (0..1) in aux[2N + c]
 *   modes  how streaming treats each wall edge [L, R, B, T]: 0 slip, 1 no-slip, 2 periodic
 * A cell is solid when its centre lies inside a shape, so curved surfaces are
 * stair-stepped at the grid resolution.
 */
'use strict';
(function (L) {
  var MASK = L.MASK, M = L.MODEL;

  /* Parse a NACA 4-digit code "MPTT": max camber M %, its position P/10, thickness TT %. */
  L.parseNaca = function (code) {
    var s = String(code == null ? '' : code).trim();
    if (!/^\d{4}$/.test(s)) return null;
    var af = { code: s, m: +s[0] / 100, p: +s[1] / 10, t: +s.slice(2) / 100 };
    if (af.t <= 0 || (af.m > 0 && (af.p <= 0 || af.p >= 1))) return null;
    return af;
  };

  /* Is the point (xc, yc), in chord units with the leading edge at the origin,
   * inside the airfoil? Thickness is applied vertically to the camber line
   * (not normal to it), which differs by less than a cell at these resolutions. */
  L.nacaInside = function (xc, yc, af) {
    if (xc < 0 || xc > 1) return false;
    var yt = 5 * af.t * (0.2969 * Math.sqrt(xc) - 0.126 * xc - 0.3516 * xc * xc + 0.2843 * xc * xc * xc - 0.1036 * xc * xc * xc * xc);
    var ycam = 0;
    if (af.m > 0) {
      ycam = xc < af.p
        ? (af.m / (af.p * af.p)) * (2 * af.p * xc - xc * xc)
        : (af.m / ((1 - af.p) * (1 - af.p))) * (1 - 2 * af.p + 2 * af.p * xc - xc * xc);
    }
    return Math.abs(yc - ycam) <= yt;
  };

  /* Fixed wall layouts of the scenes, in units of H: X = x / H (0..2.5), Y = y / H (0..1). */
  var STRUCTURES = {
    // Step of height h = H/2 along the first H/2 of the channel (expansion ratio 2).
    step: function (X, Y) { return X < 0.5 && Y < 0.5; },
    // U-bend: two legs of width 0.32 H joined by a half annulus; everything else is wall.
    ubend: function (X, Y) {
      var xb = 2.0, lo = Y >= 0.08 && Y <= 0.4, hi = Y >= 0.6 && Y <= 0.92;
      if (X <= xb) return !(lo || hi);
      var r = Math.hypot(X - xb, Y - 0.5);
      return !(r >= 0.1 && r <= 0.42);
    },
    // Three segmental baffles, 0.08 H thick, each closing 62 % of the height.
    baffles: function (X, Y) {
      return (X >= 0.7 && X <= 0.78 && Y <= 0.62) || (X >= 1.3 && X <= 1.38 && Y >= 0.38) || (X >= 1.9 && X <= 1.98 && Y <= 0.62);
    },
  };

  /* Inside test for an object, in cells relative to its pivot (dx, dy). */
  function objectShape(o, Lc) {
    var a = (o.angle * Math.PI) / 180, ca = Math.cos(a), sa = Math.sin(a);
    var h = Lc / 2, t = Math.max(M.minThicknessCells / 2, (o.ar * Lc) / 2);
    // local = R(α) (world - pivot), with R(α)(x, y) = (x cosα - y sinα, x sinα + y cosα): + α turns the leading edge up
    var loc = function (dx, dy, f) { return f(dx * ca - dy * sa, dx * sa + dy * ca); };
    switch (o.type) {
      case 'circle': return function (dx, dy) { return dx * dx + dy * dy <= h * h; };
      case 'ellipse': return function (dx, dy) { return loc(dx, dy, function (u, v) { return (u * u) / (h * h) + (v * v) / (t * t) <= 1; }); };
      case 'rect': return function (dx, dy) { return loc(dx, dy, function (u, v) { return Math.abs(u) <= h && Math.abs(v) <= t; }); };
      case 'plate':
        var tp = Math.max(M.minThicknessCells, M.plateThickness * Lc) / 2;
        return function (dx, dy) { return loc(dx, dy, function (u, v) { return Math.abs(u) <= h && Math.abs(v) <= tp; }); };
      case 'triangle': // base of length Lc across the flow at the back, apex o.ar·Lc upstream
        var d = Math.max(M.minThicknessCells, o.ar * Lc);
        return function (dx, dy) {
          return loc(dx, dy, function (u, v) { return u >= -d / 2 && u <= d / 2 && Math.abs(v) <= (h * (u + d / 2)) / d; });
        };
      case 'naca':
        var af = L.parseNaca(o.naca) || L.parseNaca('0012');
        return function (dx, dy) { return loc(dx, dy, function (u, v) { return L.nacaInside(u / Lc + 0.25, v / Lc, af); }); };
    }
    return null;
  }

  L.objectCells = function (o, ny) { return Math.max(M.minObjectCells, Math.round(o.size * ny)); };

  /* Segments of the domain edges: which edge, the tangential cell range and the condition. */
  L.edgeSegments = function (nx, ny, p) {
    var sc = L.SCENES[p.scene], segs = [];
    var seg = function (id, edge, a, b) {
      var k = L.edgeKeys(id);
      return { id: id, edge: edge, a: a, b: b, type: p[k.bc], u: p[k.u], cp: p[k.p] };
    };
    if (sc.split != null) {
      var ys = Math.round(sc.split * ny);
      segs.push(seg('L', 'L', 0, ys), seg('L2', 'L', ys, ny));
    } else segs.push(seg('L', 'L', 0, ny));
    segs.push(seg('R', 'R', 0, ny), seg('B', 'B', 0, nx), seg('T', 'T', 0, nx));
    // Periodic only works in pairs; a lone periodic edge acts as a no-slip wall.
    var typeOf = function (e) { return segs.filter(function (s) { return s.edge === e; })[0].type; };
    segs.forEach(function (s) {
      var opp = { L: 'R', R: 'L', B: 'T', T: 'B' }[s.edge];
      if (s.type === 'periodic' && (typeOf(opp) !== 'periodic' || sc.split != null && s.edge !== 'B' && s.edge !== 'T')) s.type = 'noslip';
    });
    return segs;
  };

  /*
   * Returns { nx, ny, mask, aux, modes, Lcells, lrefName, cx0, cy0, wallCells,
   *           solidCount, hasBody, peakInflow, probe, flow }.
   * Lcells is the reference length L in cells used for Re, Cd, Cl and St:
   * object 1's length if there is an object, otherwise the scene's reference length.
   */
  L.buildGeometry = function (nx, ny, p, objs) {
    var N = nx * ny, sc = L.SCENES[p.scene];
    var mask = new Uint32Array(N), aux = new Float32Array(3 * N);
    var x, y, c, i, k;

    // 1. Scene walls.
    var wallFn = sc.structure ? STRUCTURES[sc.structure] : null;
    if (wallFn) {
      for (y = 0; y < ny; y++) for (x = 0; x < nx; x++) if (wallFn((x + 0.5) / ny, (y + 0.5) / ny)) mask[y * nx + x] = MASK.WALL;
    }

    // 2. Objects, kept off the outermost row of cells so the edge conditions stay intact.
    var solidCount = 0;
    objs.forEach(function (o) {
      var Lc = L.objectCells(o, ny), inside = objectShape(o, Lc);
      if (!inside) return;
      var px = o.x * nx, py = o.y * ny, R = Lc * Math.max(1, o.ar) * 0.8 + 2;
      var x0 = Math.max(1, Math.floor(px - R)), x1 = Math.min(nx - 2, Math.ceil(px + R));
      var y0 = Math.max(1, Math.floor(py - R)), y1 = Math.min(ny - 2, Math.ceil(py + R));
      for (var yy = y0; yy <= y1; yy++) {
        for (var xx = x0; xx <= x1; xx++) {
          var cc = yy * nx + xx;
          if (mask[cc] !== MASK.OBJECT && inside(xx + 0.5 - px, yy + 0.5 - py)) { mask[cc] = MASK.OBJECT; solidCount++; }
        }
      }
    });

    // 3. Edge conditions: open edges become rows of boundary cells, wall edges set a streaming mode.
    var segs = L.edgeSegments(nx, ny, p);
    var modes = { L: 1, R: 1, B: 1, T: 1 };
    ['L', 'R', 'B', 'T'].forEach(function (e) {
      var walls = segs.filter(function (s) { return s.edge === e && !L.BC_TYPES[s.type].cell; });
      if (walls.length) modes[e] = L.BC_TYPES[walls[0].type].mode;
    });
    var normal = { L: [1, 0], R: [-1, 0], B: [0, 1], T: [0, -1] };
    var dirOf = { L: 0, R: 1, B: 2, T: 3 };
    var cellAt = function (e, t) {
      if (e === 'L') return t * nx;
      if (e === 'R') return t * nx + nx - 1;
      if (e === 'B') return t;
      return (ny - 1) * nx + t;
    };
    var peak = 0, flow = { inflow: false, outflow: false, cps: [] };
    // x edges first, so they own the corners.
    segs.slice().sort(function (s1, s2) { return (s1.edge === 'L' || s1.edge === 'R' ? 0 : 1) - (s2.edge === 'L' || s2.edge === 'R' ? 0 : 1); })
      .forEach(function (s) {
        var bt = L.BC_TYPES[s.type];
        if (!bt.cell) return;
        var code = bt.cell | (dirOf[s.edge] << MASK.DIR_SHIFT), n = normal[s.edge];
        var t = s.a;
        while (t < s.b) { // runs of consecutive free cells along the edge
          while (t < s.b && mask[cellAt(s.edge, t)] !== MASK.FLUID) t++;
          var r0 = t;
          while (t < s.b && mask[cellAt(s.edge, t)] === MASK.FLUID) t++;
          var len = t - r0;
          for (var j = 0; j < len; j++) {
            c = cellAt(s.edge, r0 + j);
            mask[c] = code;
            if (s.type === 'velocity') {
              var q = (j + 0.5) / len, prof = p.profile === 'parabolic' ? 6 * q * (1 - q) : 1;
              aux[c] = s.u * prof * n[0]; aux[N + c] = s.u * prof * n[1];
            } else if (s.type === 'pressure') aux[c] = s.cp;
          }
          if (len && s.type === 'velocity' && s.u > 0) { flow.inflow = true; peak = Math.max(peak, s.u * (p.profile === 'parabolic' ? 1.5 : 1)); }
          if (len && (s.type === 'pressure' || s.type === 'zerograd')) flow.outflow = true;
          if (len && s.type === 'pressure') flow.cps.push(s.cp);
        }
      });

    // 4. Sponge: τ rises towards every outflow edge (fixed pressure or zero gradient).
    if (p.sponge) {
      segs.forEach(function (s) {
        if (s.type !== 'pressure' && s.type !== 'zerograd') return;
        var across = s.edge === 'L' || s.edge === 'R' ? nx : ny;
        var len = Math.max(2, Math.min(M.spongeLength * nx, M.spongeMaxFraction * across));
        for (var tt = s.a; tt < s.b; tt++) {
          for (var d = 0; d < len; d++) {
            var cc;
            if (s.edge === 'L') cc = tt * nx + d; else if (s.edge === 'R') cc = tt * nx + nx - 1 - d;
            else if (s.edge === 'B') cc = d * nx + tt; else cc = (ny - 1 - d) * nx + tt;
            if (mask[cc] !== MASK.FLUID) continue;
            aux[2 * N + cc] = Math.max(aux[2 * N + cc], 1 - d / len);
          }
        }
      });
    }

    // 5. Fluid cells next to an object carry the momentum-exchange force.
    var D = L.D2Q9, walls = [];
    if (solidCount) {
      for (y = 0; y < ny; y++) {
        for (x = 0; x < nx; x++) {
          c = y * nx + x;
          if (mask[c] !== MASK.FLUID) continue;
          for (i = 1; i < 9; i++) {
            var sx = x - D.cx[i], sy = y - D.cy[i];
            if (sx < 0 || sx >= nx || sy < 0 || sy >= ny) continue;
            if (mask[sy * nx + sx] === MASK.OBJECT) { walls.push(c); break; }
          }
        }
      }
    }

    // 6. Density probe for divergence checks: the fluid cell nearest the domain's centre-right.
    var probe = 0, best = Infinity;
    for (c = 0; c < N; c++) {
      if (mask[c] !== MASK.FLUID) continue;
      x = c % nx; y = (c - x) / nx;
      var dd = Math.pow(x - 0.75 * nx, 2) + Math.pow(y - 0.5 * ny, 2);
      if (dd < best) { best = dd; probe = c; }
    }

    var o1 = objs[0];
    var Lc1 = o1 ? L.objectCells(o1, ny) : Math.max(M.minObjectCells, Math.round(sc.lref * ny));
    k = flow.cps.length ? Math.max.apply(null, flow.cps) - Math.min.apply(null, flow.cps) : 0;
    flow.driven = flow.inflow || k > 0;
    return {
      nx: nx, ny: ny, mask: mask, aux: aux, modes: [modes.L, modes.R, modes.B, modes.T], segs: segs,
      Lcells: Lc1, lrefName: o1 ? 'object 1 ' + L.OBJECTS[o1.type].lengthName : sc.lrefName,
      cx0: o1 ? o1.x * nx : 0, cy0: o1 ? o1.y * ny : 0,
      wallCells: new Uint32Array(walls), solidCount: solidCount, hasBody: solidCount > 0,
      peakInflow: Math.max(1, peak), probe: probe, flow: flow,
    };
  };
})(window.LBM);
