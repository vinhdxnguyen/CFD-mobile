/*
 * Mobile App CFD: freehand sketch recognition and sketched geometry.
 *
 * A stroke is a list of points [X, Y] in units of the domain height H
 * (X from 0 to MODEL.aspect, Y from 0 to 1, Y up). recognizeStroke fits it as
 *   line      least-squares line (principal axis), ends projected onto it
 *   polyline  Ramer–Douglas–Peucker corners of an open stroke
 *   circle    algebraic (Kasa) fit: min Σ (x² + y² + Dx + Ey + F)²
 *   ellipse   direct least-squares ellipse fit (Fitzgibbon, Pilu and Fisher 1999,
 *             in the numerically stable form of Halíř and Flusser 1998)
 *   rect      four RDP corners with near-right angles; orientation from the
 *             circular mean of 4θ over the edges, sides from the corner positions
 *   polygon   RDP corners of a closed stroke
 * and picks the simplest model whose residual is small (thresholds in LBM.SKETCH).
 * Residuals are rms point-to-shape distances divided by the stroke's equivalent
 * radius P / 2π (P = path length), so all models are compared on one scale.
 *
 * The domain boundary is { kind: 'poly', pts } or { kind: 'circle' | 'ellipse', ... };
 * domainOutline turns it into a closed polygon whose edges carry a group index,
 * one group per boundary condition (each polygon edge, or the four quarter arcs
 * of a circle or ellipse).
 */
'use strict';
(function (L) {
  var K = L.SKETCH, M = L.MODEL;

  function dist(a, b) { return Math.hypot(a[0] - b[0], a[1] - b[1]); }
  function pathLength(p) { var s = 0; for (var i = 1; i < p.length; i++) s += dist(p[i - 1], p[i]); return s; }

  /* Resample to n points equally spaced along the path. */
  function resample(p, n) {
    var P = pathLength(p);
    if (P <= 0) return [p[0]];
    var step = P / (n - 1), out = [p[0].slice()], acc = 0, prev = p[0];
    for (var i = 1; i < p.length; i++) {
      var cur = p[i], d = dist(prev, cur);
      while (acc + d >= step && out.length < n) {
        var t = (step - acc) / d, q = [prev[0] + t * (cur[0] - prev[0]), prev[1] + t * (cur[1] - prev[1])];
        out.push(q); d -= step - acc; acc = 0; prev = q;
      }
      acc += d; prev = cur;
    }
    while (out.length < n) out.push(p[p.length - 1].slice());
    return out;
  }

  function segDist(q, a, b) {
    var vx = b[0] - a[0], vy = b[1] - a[1], l2 = vx * vx + vy * vy;
    var t = l2 > 0 ? Math.max(0, Math.min(1, ((q[0] - a[0]) * vx + (q[1] - a[1]) * vy) / l2)) : 0;
    return Math.hypot(q[0] - a[0] - t * vx, q[1] - a[1] - t * vy);
  }
  L.segDist = segDist;

  /* Ramer–Douglas–Peucker: indices of the kept points of an open path. */
  function rdp(p, eps) {
    var keep = [0, p.length - 1];
    (function rec(i0, i1) {
      var dmax = 0, im = -1;
      for (var i = i0 + 1; i < i1; i++) { var d = segDist(p[i], p[i0], p[i1]); if (d > dmax) { dmax = d; im = i; } }
      if (dmax > eps) { keep.push(im); rec(i0, im); rec(im, i1); }
    })(0, p.length - 1);
    return keep.sort(function (a, b) { return a - b; });
  }

  // Turning angle at b on the way a -> b -> c, in degrees (0 = straight on).
  function turn(a, b, c) {
    var t1 = Math.atan2(b[1] - a[1], b[0] - a[0]), t2 = Math.atan2(c[1] - b[1], c[0] - b[0]);
    var d = Math.abs(t2 - t1) % (2 * Math.PI);
    return (Math.min(d, 2 * Math.PI - d) * 180) / Math.PI;
  }

  /* Drop vertices where a closed (or open) polyline turns by less than minTurn degrees. */
  function mergeStraight(v, closed, minTurn) {
    var changed = true;
    while (changed && v.length > (closed ? 3 : 2)) {
      changed = false;
      var n = v.length, best = -1, bestT = minTurn;
      for (var i = closed ? 0 : 1; i < (closed ? n : n - 1); i++) {
        var t = turn(v[(i - 1 + n) % n], v[i], v[(i + 1) % n]);
        if (t < bestT) { bestT = t; best = i; }
      }
      if (best >= 0) { v.splice(best, 1); changed = true; }
    }
    return v;
  }

  function rmsDist(pts, fn) {
    var s = 0;
    pts.forEach(function (q) { var d = fn(q); s += d * d; });
    return Math.sqrt(s / pts.length);
  }
  function polyDist(v, closed) {
    return function (q) {
      var d = Infinity, n = v.length;
      for (var i = 0; i < (closed ? n : n - 1); i++) d = Math.min(d, segDist(q, v[i], v[(i + 1) % n]));
      return d;
    };
  }
  function polyArea(v) {
    var a = 0;
    for (var i = 0; i < v.length; i++) { var j = (i + 1) % v.length; a += v[i][0] * v[j][1] - v[j][0] * v[i][1]; }
    return a / 2;
  }
  L.polyArea = polyArea;

  /* ---------- fits ---------- */

  // Small dense solve A x = b (Gaussian elimination with partial pivoting).
  function solve(A, b) {
    var n = b.length, a = A.map(function (r, i) { return r.concat([b[i]]); });
    for (var c = 0; c < n; c++) {
      var p = c;
      for (var r = c + 1; r < n; r++) if (Math.abs(a[r][c]) > Math.abs(a[p][c])) p = r;
      var t = a[c]; a[c] = a[p]; a[p] = t;
      if (Math.abs(a[c][c]) < 1e-14) return null;
      for (r = 0; r < n; r++) {
        if (r === c) continue;
        var f = a[r][c] / a[c][c];
        for (var k = c; k <= n; k++) a[r][k] -= f * a[c][k];
      }
    }
    return a.map(function (r, i) { return r[n] / r[i]; });
  }

  function fitLine(pts) {
    var n = pts.length, mx = 0, my = 0;
    pts.forEach(function (q) { mx += q[0]; my += q[1]; });
    mx /= n; my /= n;
    var sxx = 0, sxy = 0, syy = 0;
    pts.forEach(function (q) { var dx = q[0] - mx, dy = q[1] - my; sxx += dx * dx; sxy += dx * dy; syy += dy * dy; });
    var th = 0.5 * Math.atan2(2 * sxy, sxx - syy), ex = Math.cos(th), ey = Math.sin(th);
    var t0 = Infinity, t1 = -Infinity;
    pts.forEach(function (q) { var t = (q[0] - mx) * ex + (q[1] - my) * ey; t0 = Math.min(t0, t); t1 = Math.max(t1, t); });
    var a = [mx + t0 * ex, my + t0 * ey], b = [mx + t1 * ex, my + t1 * ey];
    return { a: a, b: b, res: rmsDist(pts, function (q) { return Math.abs(-(q[0] - mx) * ey + (q[1] - my) * ex); }) };
  }

  function fitCircle(pts) {
    var A = [[0, 0, 0], [0, 0, 0], [0, 0, 0]], b = [0, 0, 0];
    pts.forEach(function (q) {
      var r = [q[0], q[1], 1], z = -(q[0] * q[0] + q[1] * q[1]);
      for (var i = 0; i < 3; i++) { b[i] += r[i] * z; for (var j = 0; j < 3; j++) A[i][j] += r[i] * r[j]; }
    });
    var s = solve(A, b);
    if (!s) return null;
    var cx = -s[0] / 2, cy = -s[1] / 2, r2 = cx * cx + cy * cy - s[2];
    if (!(r2 > 0)) return null;
    var r = Math.sqrt(r2);
    return { cx: cx, cy: cy, r: r, res: rmsDist(pts, function (q) { return Math.abs(Math.hypot(q[0] - cx, q[1] - cy) - r); }) };
  }

  // Real roots of x³ + a x² + b x + c = 0.
  function cubicRoots(a, b, c) {
    var q = (a * a - 3 * b) / 9, r = (2 * a * a * a - 9 * a * b + 27 * c) / 54, q3 = q * q * q;
    if (r * r < q3) {
      var th = Math.acos(Math.max(-1, Math.min(1, r / Math.sqrt(q3)))), sq = -2 * Math.sqrt(q);
      return [sq * Math.cos(th / 3) - a / 3, sq * Math.cos((th + 2 * Math.PI) / 3) - a / 3, sq * Math.cos((th - 2 * Math.PI) / 3) - a / 3];
    }
    var A = -Math.sign(r) * Math.cbrt(Math.abs(r) + Math.sqrt(r * r - q3)), B = A !== 0 ? q / A : 0;
    return [A + B - a / 3];
  }

  // Ellipse in the conic form A x² + B xy + C y² + D x + E y + F = 0 (Halíř–Flusser).
  function fitEllipse(pts) {
    var n = pts.length, mx = 0, my = 0, sc = 0;
    pts.forEach(function (q) { mx += q[0]; my += q[1]; });
    mx /= n; my /= n;
    pts.forEach(function (q) { sc += Math.hypot(q[0] - mx, q[1] - my); });
    sc = sc / n || 1;
    var S1 = [[0, 0, 0], [0, 0, 0], [0, 0, 0]], S2 = [[0, 0, 0], [0, 0, 0], [0, 0, 0]], S3 = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    pts.forEach(function (q) {
      var x = (q[0] - mx) / sc, y = (q[1] - my) / sc, d1 = [x * x, x * y, y * y], d2 = [x, y, 1];
      for (var i = 0; i < 3; i++) for (var j = 0; j < 3; j++) { S1[i][j] += d1[i] * d1[j]; S2[i][j] += d1[i] * d2[j]; S3[i][j] += d2[i] * d2[j]; }
    });
    // T = -S3⁻¹ S2ᵀ (column by column)
    var T = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    for (var j = 0; j < 3; j++) {
      var col = solve(S3, [-S2[j][0], -S2[j][1], -S2[j][2]]);
      if (!col) return null;
      for (var i = 0; i < 3; i++) T[i][j] = col[i];
    }
    var Mx = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    for (i = 0; i < 3; i++) for (j = 0; j < 3; j++) { var s = S1[i][j]; for (var k = 0; k < 3; k++) s += S2[i][k] * T[k][j]; Mx[i][j] = s; }
    var Mm = [[Mx[2][0] / 2, Mx[2][1] / 2, Mx[2][2] / 2], [-Mx[1][0], -Mx[1][1], -Mx[1][2]], [Mx[0][0] / 2, Mx[0][1] / 2, Mx[0][2] / 2]];
    var tr = Mm[0][0] + Mm[1][1] + Mm[2][2];
    var c1 = Mm[0][0] * Mm[1][1] - Mm[0][1] * Mm[1][0] + Mm[0][0] * Mm[2][2] - Mm[0][2] * Mm[2][0] + Mm[1][1] * Mm[2][2] - Mm[1][2] * Mm[2][1];
    var det = Mm[0][0] * (Mm[1][1] * Mm[2][2] - Mm[1][2] * Mm[2][1]) - Mm[0][1] * (Mm[1][0] * Mm[2][2] - Mm[1][2] * Mm[2][0]) + Mm[0][2] * (Mm[1][0] * Mm[2][1] - Mm[1][1] * Mm[2][0]);
    var best = null;
    cubicRoots(-tr, c1, -det).forEach(function (lam) {
      var r0 = [Mm[0][0] - lam, Mm[0][1], Mm[0][2]], r1 = [Mm[1][0], Mm[1][1] - lam, Mm[1][2]], r2 = [Mm[2][0], Mm[2][1], Mm[2][2] - lam];
      var cr = function (u, v) { return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]; };
      var cands = [cr(r0, r1), cr(r0, r2), cr(r1, r2)], v = cands[0], nv = 0;
      cands.forEach(function (w) { var m = Math.hypot(w[0], w[1], w[2]); if (m > nv) { nv = m; v = w; } });
      if (!(nv > 0)) return;
      var cond = 4 * v[0] * v[2] - v[1] * v[1];
      if (cond > 0 && (!best || cond / (nv * nv) > best.c)) best = { v: v, c: cond / (nv * nv) };
    });
    if (!best) return null;
    var a1 = best.v, a2 = [0, 1, 2].map(function (r) { return T[r][0] * a1[0] + T[r][1] * a1[1] + T[r][2] * a1[2]; });
    var A = a1[0], B = a1[1], C = a1[2], D = a2[0], E = a2[1], F = a2[2];
    var c = solve([[2 * A, B], [B, 2 * C]], [-D, -E]);
    if (!c) return null;
    var F0 = A * c[0] * c[0] + B * c[0] * c[1] + C * c[1] * c[1] + D * c[0] + E * c[1] + F;
    var h = Math.hypot(A - C, B), l1 = (A + C - h) / 2, l2 = (A + C + h) / 2; // eigenvalues of [[A, B/2], [B/2, C]]
    if (!(-F0 / l1 > 0 && -F0 / l2 > 0)) return null;
    var semiA = Math.sqrt(-F0 / l1) * sc, semiB = Math.sqrt(-F0 / l2) * sc; // l1 <= l2, so semiA >= semiB
    var ang = Math.abs(B) < 1e-14 ? (A <= C ? 0 : Math.PI / 2) : Math.atan2(l1 - A, B / 2); // eigenvector of l1
    var e = { cx: mx + c[0] * sc, cy: my + c[1] * sc, a: semiA, b: semiB, ang: ang };
    e.res = rmsDist(pts, function (q) { return ellipseRadialDist(e, q); });
    return e;
  }

  // Distance from q to the ellipse along the ray from its centre (close to the normal distance for b/a > 0.3).
  function ellipseRadialDist(e, q) {
    var dx = q[0] - e.cx, dy = q[1] - e.cy, ca = Math.cos(e.ang), sa = Math.sin(e.ang);
    var u = dx * ca + dy * sa, v = -dx * sa + dy * ca, rr = Math.hypot(u, v);
    if (!(rr > 0)) return e.b;
    var cu = u / rr, sv = v / rr, re = 1 / Math.sqrt((cu * cu) / (e.a * e.a) + (sv * sv) / (e.b * e.b));
    return Math.abs(rr - re);
  }

  /* Rectangle from four corner estimates: centre, sides w ≥ h and angle (radians). */
  function fitRect(pts, v) {
    var s = 0, c = 0;
    for (var i = 0; i < 4; i++) {
      var th = Math.atan2(v[(i + 1) % 4][1] - v[i][1], v[(i + 1) % 4][0] - v[i][0]);
      s += Math.sin(4 * th); c += Math.cos(4 * th);
    }
    var ang = Math.atan2(s, c) / 4, ca = Math.cos(ang), sa = Math.sin(ang);
    var loc = v.map(function (q) { return [q[0] * ca + q[1] * sa, -q[0] * sa + q[1] * ca]; });
    var xs = loc.map(function (q) { return q[0]; }).sort(function (a, b) { return a - b; });
    var ys = loc.map(function (q) { return q[1]; }).sort(function (a, b) { return a - b; });
    var x0 = (xs[0] + xs[1]) / 2, x1 = (xs[2] + xs[3]) / 2, y0 = (ys[0] + ys[1]) / 2, y1 = (ys[2] + ys[3]) / 2;
    var uc = (x0 + x1) / 2, vc = (y0 + y1) / 2;
    var r = { cx: uc * ca - vc * sa, cy: uc * sa + vc * ca, w: x1 - x0, h: y1 - y0, ang: ang };
    if (r.h > r.w) { var t = r.w; r.w = r.h; r.h = t; r.ang += Math.PI / 2; }
    r.ang = snapAngle(wrapPi(r.ang));
    r.res = rmsDist(pts, polyDist(rectCorners(r), true));
    return r;
  }

  function wrapPi(a) { while (a > Math.PI / 2) a -= Math.PI; while (a <= -Math.PI / 2) a += Math.PI; return a; }
  // Snap a direction to the nearest multiple of 90° when it is within K.snapDeg of it.
  function snapAngle(a) {
    var q = Math.round(a / (Math.PI / 2)) * (Math.PI / 2);
    return Math.abs(a - q) <= (K.snapDeg * Math.PI) / 180 ? q : a;
  }

  function rectCorners(r) {
    var ca = Math.cos(r.ang), sa = Math.sin(r.ang), out = [];
    [[-1, -1], [1, -1], [1, 1], [-1, 1]].forEach(function (s) {
      var u = (s[0] * r.w) / 2, v = (s[1] * r.h) / 2;
      out.push([r.cx + u * ca - v * sa, r.cy + u * sa + v * ca]);
    });
    return out;
  }
  L.rectCorners = rectCorners;

  function closedCorners(q) {
    // Start at the point farthest from the centroid, so that start and end lie on a corner if there is one.
    var mx = 0, my = 0;
    q.forEach(function (p) { mx += p[0]; my += p[1]; });
    mx /= q.length; my /= q.length;
    var i0 = 0, dm = -1;
    q.forEach(function (p, i) { var d = Math.hypot(p[0] - mx, p[1] - my); if (d > dm) { dm = d; i0 = i; } });
    var loop = q.slice(i0).concat(q.slice(0, i0)).concat([q[i0]]);
    var P = pathLength(loop);
    var v = rdp(loop, K.rdpClosed * P).map(function (i) { return loop[i]; });
    v.pop(); // the last point repeats the first
    return mergeStraight(v, true, K.minCornerDeg);
  }

  /*
   * Fit one model to a stroke. kind: line, polyline, circle, ellipse, rect, polygon.
   * Returns { kind, closed, res, ...params } or null.
   */
  L.fitStroke = function (raw, kind) {
    var q = resample(raw, K.samples), P = pathLength(q), s = P / (2 * Math.PI) || 1;
    var closed = kind === 'circle' || kind === 'ellipse' || kind === 'rect' || kind === 'polygon';
    if (closed) { // drop the tail that overlaps the start
      var gapEnd = q.length;
      while (gapEnd > 8 && dist(q[gapEnd - 1], q[0]) < 0.5 * dist(q[gapEnd - 2], q[0]) - 1e-12) gapEnd--;
      q = q.slice(0, gapEnd);
    }
    var out = null;
    if (kind === 'line') {
      var ln = fitLine(q), th = snapAngle(wrapPi(Math.atan2(ln.b[1] - ln.a[1], ln.b[0] - ln.a[0])));
      var mx = (ln.a[0] + ln.b[0]) / 2, my = (ln.a[1] + ln.b[1]) / 2, len = dist(ln.a, ln.b);
      out = { kind: 'line', a: [mx - (len / 2) * Math.cos(th), my - (len / 2) * Math.sin(th)], b: [mx + (len / 2) * Math.cos(th), my + (len / 2) * Math.sin(th)], res: ln.res };
    } else if (kind === 'polyline') {
      var v = mergeStraight(rdp(q, K.rdpOpen * P).map(function (i) { return q[i]; }), false, K.minCornerDeg);
      out = { kind: 'polyline', pts: v, res: rmsDist(q, polyDist(v, false)) };
    } else if (kind === 'circle') {
      var c = fitCircle(q);
      if (c) out = { kind: 'circle', cx: c.cx, cy: c.cy, r: c.r, res: c.res };
    } else if (kind === 'ellipse') {
      var e = fitEllipse(q);
      if (e) { e.ang = snapAngle(wrapPi(e.ang)); out = { kind: 'ellipse', cx: e.cx, cy: e.cy, a: e.a, b: e.b, ang: e.ang, res: e.res }; }
    } else if (kind === 'rect' || kind === 'polygon') {
      var cv = closedCorners(q);
      if (kind === 'rect') {
        if (cv.length < 4) return null;
        if (cv.length > 4) { // keep the four sharpest corners
          var n = cv.length, tv = cv.map(function (p, i) { return { p: p, i: i, t: turn(cv[(i - 1 + n) % n], p, cv[(i + 1) % n]) }; });
          cv = tv.sort(function (a, b) { return b.t - a.t; }).slice(0, 4).sort(function (a, b) { return a.i - b.i; }).map(function (o) { return o.p; });
        }
        var r = fitRect(q, cv);
        out = { kind: 'rect', cx: r.cx, cy: r.cy, w: r.w, h: r.h, ang: r.ang, res: r.res };
      } else {
        if (cv.length < 3) return null;
        out = { kind: 'polygon', pts: cv, res: rmsDist(q, polyDist(cv, true)), corners: cv.length };
      }
    }
    if (out) { out.closed = closed; out.relRes = out.res / s; }
    return out;
  };

  /* Recognise a stroke. Returns the chosen fit plus the list of kinds it could be converted to. */
  L.recognizeStroke = function (raw) {
    if (raw.length < 2) return null;
    var P = pathLength(raw);
    if (P < K.minLength) return null;
    var closed = dist(raw[0], raw[raw.length - 1]) < K.closeGap * P;
    if (!closed) {
      var ln = L.fitStroke(raw, 'line');
      if (ln.res / P < K.lineTol) { ln.options = ['line', 'polyline']; return ln; }
      var pl = L.fitStroke(raw, 'polyline');
      pl.options = ['line', 'polyline'];
      return pl.pts.length > 2 ? pl : (ln.options = ['line', 'polyline'], ln);
    }
    var fits = {};
    ['circle', 'ellipse', 'rect', 'polygon'].forEach(function (k) { fits[k] = L.fitStroke(raw, k); });
    var c = fits.circle, e = fits.ellipse, r = fits.rect, pg = fits.polygon, choice = null;
    var ok = function (f) { return f && f.relRes < K.closedTol; };
    var corners = pg ? pg.corners : 0;
    var rightAngles = r && pg && pg.corners === 4 && pg.pts.every(function (p, i, v) {
      var t = turn(v[(i + 3) % 4], p, v[(i + 1) % 4]);
      return Math.abs(t - 90) <= K.rectAngleTol;
    });
    if (rightAngles && ok(r) && (!ok(e) || r.relRes < K.preferCorners * e.relRes)) choice = r;
    else if (pg && corners >= 3 && corners <= K.maxPolygonCorners && ok(pg) && (!ok(e) || pg.relRes < K.preferCorners * e.relRes)) choice = pg;
    else if (ok(e) && e.b / e.a < K.circleRatio && !(ok(c) && c.relRes < K.preferCircle * e.relRes)) choice = e;
    else if (ok(c)) choice = c;
    else if (ok(e)) choice = e;
    else choice = pg || c;
    if (!choice) return null;
    choice.options = ['circle', 'ellipse', 'rect', 'polygon'].filter(function (k) { return fits[k]; });
    return choice;
  };

  /* ---------- sketched shapes as objects and as the domain ---------- */

  var DEG = 180 / Math.PI;
  // Object angle convention (geometry.js): local = R(α)(world - pivot), so a local
  // x axis pointing along world direction θ has α = -θ.
  function normPts(pts, cx, cy) {
    var rmax = 0;
    pts.forEach(function (p) { rmax = Math.max(rmax, Math.hypot(p[0] - cx, p[1] - cy)); });
    var size = 2 * rmax || 0.01;
    return { size: size, pts: pts.map(function (p) { return [+((p[0] - cx) / size).toFixed(4), +((p[1] - cy) / size).toFixed(4)]; }) };
  }
  function centroid(pts) {
    var mx = 0, my = 0;
    pts.forEach(function (p) { mx += p[0]; my += p[1]; });
    return [mx / pts.length, my / pts.length];
  }
  function r4(v) { return +v.toFixed(4); }

  /* An object (see LBM.OBJECTS) from a fit; x is a fraction of the domain length. */
  L.objectFromFit = function (f, wall) {
    var A = M.aspect, o;
    if (f.kind === 'circle') { o = L.newObject('circle', f.cx / A, f.cy); o.size = 2 * f.r; }
    else if (f.kind === 'ellipse') { o = L.newObject('ellipse', f.cx / A, f.cy); o.size = 2 * f.a; o.ar = f.b / f.a; o.angle = -f.ang * DEG; }
    else if (f.kind === 'rect') { o = L.newObject('rect', f.cx / A, f.cy); o.size = f.w; o.ar = f.h / f.w; o.angle = -f.ang * DEG; }
    else if (f.kind === 'line') {
      var mx = (f.a[0] + f.b[0]) / 2, my = (f.a[1] + f.b[1]) / 2;
      o = L.newObject('plate', mx / A, my); o.size = Math.hypot(f.b[0] - f.a[0], f.b[1] - f.a[1]);
      o.angle = -Math.atan2(f.b[1] - f.a[1], f.b[0] - f.a[0]) * DEG;
    } else { // polygon, polyline: points relative to the centroid, scaled by the circumscribed diameter
      var c = centroid(f.pts), np = normPts(f.pts, c[0], c[1]);
      o = L.newObject(f.kind, c[0] / A, c[1]); o.size = np.size; o.pts = np.pts;
    }
    ['x', 'y', 'size', 'ar'].forEach(function (k) { o[k] = r4(o[k]); });
    o.angle = +(((o.angle + 540) % 360) - 180).toFixed(2);
    o.wall = !!wall;
    return o;
  };

  /* World points (units of H) of a polygon or polyline object. */
  L.objectPoints = function (o) {
    var a = (-o.angle * Math.PI) / 180, ca = Math.cos(a), sa = Math.sin(a), X = o.x * M.aspect;
    return (o.pts || []).map(function (p) {
      var u = p[0] * o.size, v = p[1] * o.size;
      return [X + u * ca - v * sa, o.y + u * sa + v * ca];
    });
  };

  /* The domain a closed object would make, or null for open or thin shapes. */
  L.domainFromObject = function (o) {
    var X = o.x * M.aspect, a = (-o.angle * Math.PI) / 180;
    if (o.type === 'circle') return { kind: 'circle', cx: r4(X), cy: r4(o.y), a: r4(o.size / 2), b: r4(o.size / 2), ang: 0 };
    if (o.type === 'ellipse') return { kind: 'ellipse', cx: r4(X), cy: r4(o.y), a: r4(o.size / 2), b: r4((o.size * o.ar) / 2), ang: r4(a) };
    if (o.type === 'rect') return { kind: 'poly', pts: rectCorners({ cx: X, cy: o.y, w: o.size, h: o.size * o.ar, ang: a }).map(function (p) { return [r4(p[0]), r4(p[1])]; }) };
    if (o.type === 'polygon') return { kind: 'poly', pts: L.objectPoints(o).map(function (p) { return [r4(p[0]), r4(p[1])]; }) };
    if (o.type === 'triangle') {
      var Lc = o.size, d = o.ar * Lc, ca = Math.cos(a), sa = Math.sin(a);
      return { kind: 'poly', pts: [[-d / 2, 0], [d / 2, -Lc / 2], [d / 2, Lc / 2]].map(function (p) { return [r4(X + p[0] * ca - p[1] * sa), r4(o.y + p[0] * sa + p[1] * ca)]; }) };
    }
    return null;
  };

  /* The object a domain would make back (for a role change). */
  L.objectFromDomain = function (d, wall) {
    if (d.kind === 'circle' || d.kind === 'ellipse') {
      var f = Math.abs(d.a - d.b) < 1e-6 ? { kind: 'circle', cx: d.cx, cy: d.cy, r: d.a } : { kind: 'ellipse', cx: d.cx, cy: d.cy, a: d.a, b: d.b, ang: d.ang };
      return L.objectFromFit(f, wall);
    }
    return L.objectFromFit({ kind: 'polygon', pts: d.pts }, wall);
  };

  /* Snap domain points that come close to the edge of the picture onto it. */
  L.snapDomain = function (d) {
    var A = M.aspect, t = K.edgeSnap;
    var sn = function (v, hi) { return v < t ? 0 : v > hi - t ? hi : v; };
    if (d.kind === 'poly') d.pts = d.pts.map(function (p) { return [r4(sn(p[0], A)), r4(sn(p[1], 1))]; });
    return d;
  };

  /* A domain from a closed fit, with default conditions: the most upstream edge (or arc)
   * is a fixed-velocity inlet, the most downstream one a fixed-pressure outlet, the rest no-slip walls. */
  L.domainFromFit = function (f) {
    var d;
    if (f.kind === 'circle') d = { kind: 'circle', cx: r4(f.cx), cy: r4(f.cy), a: r4(f.r), b: r4(f.r), ang: 0 };
    else if (f.kind === 'ellipse') d = { kind: 'ellipse', cx: r4(f.cx), cy: r4(f.cy), a: r4(f.a), b: r4(f.b), ang: r4(f.ang) };
    else if (f.kind === 'rect') d = { kind: 'poly', pts: rectCorners(f).map(function (p) { return [r4(p[0]), r4(p[1])]; }) };
    else if (f.kind === 'polygon') d = { kind: 'poly', pts: f.pts.map(function (p) { return [r4(p[0]), r4(p[1])]; }) };
    else return null;
    return L.defaultDomainBcs(f.exact ? d : L.snapDomain(d)); // exact outlines (from picked points) stay as drawn
  };

  L.defaultDomainBcs = function (d) {
    var g = L.domainOutline(d), lo = -1, hi = -1, nxMin = 0, nxMax = 0;
    g.groups.forEach(function (gr, i) {
      if (gr.nout[0] < nxMin) { nxMin = gr.nout[0]; lo = i; }
      if (gr.nout[0] > nxMax) { nxMax = gr.nout[0]; hi = i; }
    });
    d.bcs = g.groups.map(function (gr, i) {
      if (i === lo) return { type: 'velocity', u: 1, cp: 0 };
      if (i === hi) return { type: 'pressure', u: 1, cp: 0 };
      return { type: 'noslip', u: 1, cp: 0 };
    });
    return d;
  };

  /*
   * Closed outline of a domain in units of H, counter-clockwise:
   * { pts, edgeGroup: group index of edge i (pts[i] -> pts[i+1]), groups: [{ name, length, nout }] }.
   * nout is the group's mean outward unit normal.
   */
  L.domainOutline = function (d) {
    var pts, eg = [], names;
    if (d.kind === 'poly') {
      pts = d.pts.map(function (p) { return p.slice(); });
      if (polyArea(pts) < 0) pts.reverse();
      // One group per side: an edge that turns less than K.edgeGroupDeg from the one before it (the
      // segments of an arc) stays in that edge's group. With such smooth vertices, the outline starts
      // at the first corner so no side is split; without them every edge is its own group.
      var np = pts.length, turnAt = function (i) { return turn(pts[(i - 1 + np) % np], pts[i], pts[(i + 1) % np]); };
      var start = -1, smooth = false;
      for (var s0 = 0; s0 < np; s0++) { if (turnAt(s0) < K.edgeGroupDeg) smooth = true; else if (start < 0) start = s0; }
      if (smooth && start > 0) pts = pts.slice(start).concat(pts.slice(0, start));
      var gcur = 0;
      for (var i = 0; i < np; i++) {
        if (i && turnAt(i) >= K.edgeGroupDeg) gcur++;
        eg.push(gcur);
      }
    } else {
      var n = K.arcSegments * 4, ca = Math.cos(d.ang), sa = Math.sin(d.ang);
      pts = [];
      // Quarter arcs centred on the right, top, left and bottom of the shape (in its own frame).
      for (var k = 0; k < n; k++) {
        var t = ((k - n / 8) * 2 * Math.PI) / n, u = d.a * Math.cos(t), v = d.b * Math.sin(t);
        pts.push([d.cx + u * ca - v * sa, d.cy + u * sa + v * ca]);
        eg.push(Math.floor(k / (n / 4)));
      }
      names = ['Right arc', 'Top arc', 'Left arc', 'Bottom arc'];
    }
    var ng = 1 + Math.max.apply(null, eg), groups = [];
    for (var gi = 0; gi < ng; gi++) groups.push({ length: 0, nout: [0, 0] });
    for (i = 0; i < pts.length; i++) {
      var a = pts[i], b = pts[(i + 1) % pts.length], g = groups[eg[i]], lx = b[0] - a[0], ly = b[1] - a[1];
      g.length += Math.hypot(lx, ly);
      g.nout[0] += ly; g.nout[1] -= lx; // outward normal × length for a counter-clockwise outline
    }
    groups.forEach(function (g, j) {
      var m = Math.hypot(g.nout[0], g.nout[1]) || 1;
      g.nout = [g.nout[0] / m, g.nout[1] / m];
      g.name = names ? names[j] : 'Edge ' + (j + 1) + ' (' + sideName(g.nout) + ')';
    });
    return { pts: pts, edgeGroup: eg, groups: groups };
  };

  function sideName(n) {
    var a = (Math.atan2(n[1], n[0]) * 180) / Math.PI;
    if (a > -45 && a <= 45) return 'right';
    if (a > 45 && a <= 135) return 'top';
    if (a > -135 && a <= -45) return 'bottom';
    return 'left';
  }

  L.pointInPolygon = function (x, y, v) {
    var inside = false;
    for (var i = 0, j = v.length - 1; i < v.length; j = i++) {
      if ((v[i][1] > y) !== (v[j][1] > y) && x < ((v[j][0] - v[i][0]) * (y - v[i][1])) / (v[j][1] - v[i][1]) + v[i][0]) inside = !inside;
    }
    return inside;
  };

  /* ---------- grid, picked points and arcs ---------- */

  /* Nearest grid node to p (units of H), inside the picture. The right edge (X = aspect) is a node too. */
  L.snapToGrid = function (p, step) {
    var A = M.aspect;
    var s = function (v, hi) {
      var q = Math.round(v / step) * step;
      if (Math.abs(v - hi) < Math.abs(v - q)) q = hi;
      return r4(Math.min(hi, Math.max(0, q)));
    };
    return [s(p[0], A), s(p[1], 1)];
  };

  /* A fitted shape with its key points moved onto the grid: line ends, polyline and polygon
   * corners, the corners of an axis-aligned rectangle, the centre of a circle or ellipse. */
  L.snapFit = function (f, step) {
    var sn = function (p) { return L.snapToGrid(p, step); };
    if (f.kind === 'line') { f.a = sn(f.a); f.b = sn(f.b); }
    else if (f.kind === 'polyline' || f.kind === 'polygon') f.pts = f.pts.map(sn);
    else if (f.kind === 'circle' || f.kind === 'ellipse') { var c = sn([f.cx, f.cy]); f.cx = c[0]; f.cy = c[1]; }
    else if (f.kind === 'rect') {
      var q = Math.abs(Math.sin(2 * f.ang)) < 1e-6;
      if (q) {
        var sw = Math.abs(Math.sin(f.ang)) > 0.5, w = sw ? f.h : f.w, h = sw ? f.w : f.h;
        var lo = sn([f.cx - w / 2, f.cy - h / 2]), hi = sn([f.cx + w / 2, f.cy + h / 2]);
        if (hi[0] > lo[0] && hi[1] > lo[1]) { f.cx = (lo[0] + hi[0]) / 2; f.cy = (lo[1] + hi[1]) / 2; f.w = hi[0] - lo[0]; f.h = hi[1] - lo[1]; f.ang = 0; }
      } else { var cc = sn([f.cx, f.cy]); f.cx = cc[0]; f.cy = cc[1]; }
    }
    return f;
  };

  /* The circular arc from a to b through m, as points from a to b, or null when the three are
   * (nearly) on one line. */
  L.arcThrough = function (a, m, b) {
    var ax = a[0], ay = a[1], mx = m[0], my = m[1], bx = b[0], by = b[1];
    var d = 2 * (ax * (my - by) + mx * (by - ay) + bx * (ay - my)), chord = dist(a, b);
    if (!(chord > 0) || Math.abs(d) < 1e-9) return null;
    var a2 = ax * ax + ay * ay, m2 = mx * mx + my * my, b2 = bx * bx + by * by;
    var ux = (a2 * (my - by) + m2 * (by - ay) + b2 * (ay - my)) / d, uy = (a2 * (bx - mx) + m2 * (ax - bx) + b2 * (mx - ax)) / d;
    var r = Math.hypot(ax - ux, ay - uy);
    if (r > K.arcMaxRadius * chord) return null;
    var two = 2 * Math.PI, mod = function (v) { return ((v % two) + two) % two; };
    var t0 = Math.atan2(ay - uy, ax - ux), t1 = Math.atan2(by - uy, bx - ux), tm = Math.atan2(my - uy, mx - ux);
    var s1 = mod(t1 - t0), sweep = mod(tm - t0) < s1 ? s1 : s1 - two;
    var n = Math.max(6, Math.min(K.maxDomainPoints - 1, Math.ceil((Math.abs(sweep) / Math.PI) * K.pointArcSegments)));
    var out = [a.slice()];
    for (var k = 1; k < n; k++) { var t = t0 + (sweep * k) / n; out.push([r4(ux + r * Math.cos(t)), r4(uy + r * Math.sin(t))]); }
    out.push(b.slice());
    return out;
  };

  /* Half an ellipse with the chord a-b as one axis; the other semi-axis is the distance of m from
   * the chord, on m's side. Points from a to b, or null when m is on the chord. */
  L.halfEllipse = function (a, m, b) {
    var cx = (a[0] + b[0]) / 2, cy = (a[1] + b[1]) / 2, ux = (b[0] - a[0]) / 2, uy = (b[1] - a[1]) / 2, len = Math.hypot(ux, uy);
    if (!(len > 0)) return null;
    var nx = -uy / len, ny = ux / len, h = (m[0] - cx) * nx + (m[1] - cy) * ny;
    if (Math.abs(h) < 0.01 * len) return null;
    var n = K.pointArcSegments, out = [a.slice()];
    for (var k = 1; k < n; k++) {
      var t = (Math.PI * k) / n;
      out.push([r4(cx - ux * Math.cos(t) + nx * h * Math.sin(t)), r4(cy - uy * Math.cos(t) + ny * h * Math.sin(t))]);
    }
    out.push(b.slice());
    return out;
  };

  /*
   * Join open paths whose ends nearly meet into one closed outline, so four rough strokes that
   * do not quite touch make a rectangle. paths: [{ pts }] (each an open path, in order); first:
   * the path that must be in the loop (the newest stroke). Two ends meet when they are closer than
   * K.joinGap × the shorter path (at least K.joinMin), or when the lines through the two end
   * segments cross that close to both ends (strokes that overshoot or stop short of a corner).
   * The corner is then that crossing, else the middle of the gap.
   * Returns { idx: path indices in loop order, pts: closed outline without a repeated point,
   * straight: every path is a straight segment } or null.
   */
  L.joinPaths = function (paths, first) {
    var lens = paths.map(function (p) { return pathLength(p.pts); });
    function junction(p, lp, q, lq) {
      var pe = p[p.length - 1], p0 = p[p.length - 2], qs = q[0], q1 = q[1];
      var tol = Math.max(K.joinMin, K.joinGap * Math.min(lp, lq)), d = dist(pe, qs);
      var dx = pe[0] - p0[0], dy = pe[1] - p0[1], ex = q1[0] - qs[0], ey = q1[1] - qs[1];
      var cr = dx * ey - dy * ex, nd = Math.hypot(dx, dy) * Math.hypot(ex, ey);
      if (nd > 0 && Math.abs(cr) > 0.25 * nd) { // the end segments meet at more than about 15°
        var t = ((qs[0] - pe[0]) * ey - (qs[1] - pe[1]) * ex) / cr, I = [pe[0] + t * dx, pe[1] + t * dy];
        var g = Math.max(dist(I, pe), dist(I, qs));
        if (g <= tol) return { pt: I, gap: g };
      }
      return d <= tol ? { pt: [(pe[0] + qs[0]) / 2, (pe[1] + qs[1]) / 2], gap: d } : null;
    }
    var best = null, maxN = Math.min(K.joinMax, paths.length);
    function close(chain) {
      var a = chain[chain.length - 1], b = chain[0];
      var j = junction(a.pts, lens[a.i], b.pts, lens[b.i]);
      if (!j) return;
      var js = chain.map(function (c, k) { return k ? c.jIn : j; }), score = Math.max.apply(null, js.map(function (x) { return x.gap; }));
      if (best && score >= best.score) return;
      var pts = [];
      chain.forEach(function (c, k) {
        pts.push(js[k].pt);
        for (var m = 1; m < c.pts.length - 1; m++) pts.push(c.pts[m]);
      });
      var per = pts.reduce(function (s, p, k) { return s + dist(p, pts[(k + 1) % pts.length]); }, 0);
      if (Math.abs(polyArea(pts)) < K.joinMinArea * per * per) return; // a sliver, not a loop
      pts = pts.map(function (p) { return [r4(p[0]), r4(p[1])]; }).filter(function (p, k, v) { return dist(p, v[(k + 1) % v.length]) > 1e-4; });
      if (pts.length < 3) return;
      best = { score: score, idx: chain.map(function (c) { return c.i; }), pts: pts };
    }
    function dfs(chain, used) {
      if (chain.length >= 2) close(chain);
      if (chain.length >= maxN) return;
      var tail = chain[chain.length - 1];
      for (var i = 0; i < paths.length; i++) {
        if (used[i]) continue;
        [paths[i].pts, paths[i].pts.slice().reverse()].forEach(function (q) {
          var j = junction(tail.pts, lens[tail.i], q, lens[i]);
          if (!j) return;
          used[i] = true;
          dfs(chain.concat([{ i: i, pts: q, jIn: j }]), used);
          used[i] = false;
        });
      }
    }
    if (!paths[first] || paths[first].pts.length < 2) return null;
    var used = {}; used[first] = true;
    dfs([{ i: first, pts: paths[first].pts }], used);
    if (!best) return null;
    best.straight = best.idx.every(function (i) { return paths[i].pts.length === 2; });
    return best;
  };

  /* ---------- domain in the URL hash: kind:numbers:conditions ---------- */
  var BC_CODE = { velocity: 'v', pressure: 'p', zerograd: 'z', noslip: 'n' };
  L.encodeDomain = function (d) {
    if (!d) return '';
    var nums = d.kind === 'poly' ? [].concat.apply([], d.pts) : [d.cx, d.cy, d.a, d.b, d.ang];
    var bcs = d.bcs.map(function (b) { return BC_CODE[b.type] + (b.type === 'velocity' ? r4(b.u) : b.type === 'pressure' ? r4(b.cp) : ''); });
    return d.kind + ':' + nums.map(function (v) { return String(r4(v)); }).join(',') + ':' + bcs.join(',');
  };
  L.decodeDomain = function (s) {
    var a = String(s || '').split(':');
    if (a.length !== 3) return null;
    var nums = a[1].split(',').map(Number);
    if (nums.some(function (v) { return !isFinite(v); })) return null;
    var d, A = M.aspect, cl = function (v, hi) { return Math.min(hi, Math.max(0, v)); };
    if (a[0] === 'poly') {
      if (nums.length < 6 || nums.length % 2 || nums.length > 2 * K.maxDomainPoints) return null;
      d = { kind: 'poly', pts: [] };
      for (var i = 0; i < nums.length; i += 2) d.pts.push([cl(nums[i], A), cl(nums[i + 1], 1)]);
      if (Math.abs(polyArea(d.pts)) < 1e-4) return null;
    } else if (a[0] === 'circle' || a[0] === 'ellipse') {
      if (nums.length !== 5 || !(nums[2] > 0) || !(nums[3] > 0)) return null;
      d = { kind: a[0], cx: nums[0], cy: nums[1], a: nums[2], b: nums[3], ang: nums[4] };
    } else return null;
    var ng = L.domainOutline(d).groups.length, codes = a[2].split(',');
    var inv = {}; Object.keys(BC_CODE).forEach(function (k) { inv[BC_CODE[k]] = k; });
    d.bcs = [];
    for (var g = 0; g < ng; g++) {
      var c = codes[g] || 'n', type = inv[c[0]] || 'noslip', v = Number(c.slice(1));
      d.bcs.push({ type: type, u: type === 'velocity' && isFinite(v) && c.length > 1 ? Math.max(0, Math.min(2, v)) : 1, cp: type === 'pressure' && isFinite(v) && c.length > 1 ? Math.max(-2, Math.min(2, v)) : 0 });
    }
    return d;
  };
})(window.LBM);
