/*
 * Pocket Flow 2D: JavaScript (CPU) solver.
 *
 * The same algorithm as the WebGPU shaders in lbm-webgpu.js, rule for rule:
 * pull streaming with halfway bounce-back on solids, free-slip, no-slip or
 * periodic wall edges, equilibrium / zero-gradient boundary cells on open
 * edges, BGK collision with a Smagorinsky eddy viscosity and an outflow
 * sponge, and momentum-exchange forces on the objects. Populations are stored
 * as structure of arrays, f[i * N + cell], in two buffers that swap each step.
 */
'use strict';
(function (L) {
  var D = L.D2Q9, M = L.MODEL, MASK = L.MASK;
  var CX = Int32Array.from(D.cx), CY = Int32Array.from(D.cy), OPP = Int32Array.from(D.opp);
  var MIRX = Int32Array.from(D.mirX), MIRY = Int32Array.from(D.mirY);
  var W0 = D.w[0], W1 = D.w[1], W2 = D.w[5];

  function CpuSolver(canvas, nx, ny) {
    this.backend = 'cpu'; this.method = 'lb';
    this.nx = nx; this.ny = ny; this.N = nx * ny;
    this.fa = new Float32Array(9 * this.N);
    this.fb = new Float32Array(9 * this.N);
    this.mac = new Float32Array(3 * this.N); // rho | ux | uy
    this.mask = new Uint32Array(this.N);
    this.aux = new Float32Array(3 * this.N);
    this.walls = new Uint32Array(0);
    this.sp = null;
    this.fx = 0; this.fy = 0; this.nForce = 0;
    this.probe = 0;
    this.grid = null; this.samples = null; this.sampleVersion = 0;
    this.rowOff = new Int32Array(9); this.rowDir = new Int32Array(9); this.rowBB = new Int32Array(9);
    this.tmp = new Float64Array(9);
    this.tcell = new Float32Array(this.N);
    this.canvas = canvas;
    this.k = 0;
    if (canvas) { this.ctx = canvas.getContext('2d'); this._setScale(2); }
    this.luts = L.CMAP_IDS.map(function (k) { return L.buildLut(L.COLORMAPS[k]); });
  }

  /* Resize the canvas to k pixels per cell (k comes from the page, see renderScale in app.js). */
  CpuSolver.prototype._setScale = function (k) {
    if (k === this.k) return;
    this.k = k;
    this.canvas.width = this.nx * k; this.canvas.height = this.ny * k;
    this.img = this.ctx.createImageData(this.nx * k, this.ny * k);
    this.G = new Float32Array(this.nx * k * this.ny * k);
  };

  CpuSolver.prototype.setGeometry = function (geo) {
    this.mask = geo.mask; this.aux = geo.aux; this.walls = geo.wallCells; this.probe = geo.probe;
  };
  CpuSolver.prototype.setParams = function (sp) { this.sp = sp; };
  CpuSolver.prototype.setSampling = function (grid) {
    this.grid = grid;
    this.samples = grid ? new Float32Array(2 * grid.n) : null;
    this.sampleVersion++;
  };
  CpuSolver.prototype.reset = function (f0) {
    this.fa.set(f0);
    L.macroFromPopulations(this.fa, this.N, this.mac);
    this.fx = this.fy = 0; this.nForce = 0;
  };
  CpuSolver.prototype.destroy = function () {};
  CpuSolver.prototype.sync = function () { return Promise.resolve(); };

  /* Momentum exchange on the objects: for every fluid link that pulls from an
   * object cell, the population f_opp(j)(x) bounces back and the object gets -2 c_j f. */
  CpuSolver.prototype._force = function (fin) {
    var nx = this.nx, ny = this.ny, N = this.N, mask = this.mask, walls = this.walls;
    var fx = 0, fy = 0;
    for (var k = 0; k < walls.length; k++) {
      var c = walls[k], x = c % nx, y = (c - x) / nx;
      for (var j = 1; j < 9; j++) {
        var sx = x - CX[j], sy = y - CY[j];
        if (sx < 0 || sx >= nx || sy < 0 || sy >= ny) continue;
        if (mask[sy * nx + sx] === MASK.OBJECT) {
          var g = fin[OPP[j] * N + c];
          fx -= 2 * CX[j] * g; fy -= 2 * CY[j] * g;
        }
      }
    }
    this.fx += fx; this.fy += fy; this.nForce++;
  };

  CpuSolver.prototype._eqCell = function (fout, c, rho, ux, uy) {
    L.writeEquilibrium(fout, c, this.N, rho, ux, uy);
    this.mac[c] = rho; this.mac[this.N + c] = ux; this.mac[2 * this.N + c] = uy;
  };

  /* Pull of direction i into cell (x, y) by the general rule, used on the
   * first and last columns where the source can lie outside the domain in x.
   * modes: [L, R, B, T], 0 free-slip (specular), 1 no-slip (bounce-back), 2 periodic. */
  CpuSolver.prototype._pullGeneral = function (fin, c, x, y, i, modes) {
    var nx = this.nx, ny = this.ny, N = this.N;
    var sx = x - CX[i], sy = y - CY[i], d = i, bb = false;
    var ox = sx < 0 || sx >= nx, oy = sy < 0 || sy >= ny;
    if (ox && oy) {
      if (modes[0] === 2 && modes[2] === 2) { sx = (sx + nx) % nx; sy = (sy + ny) % ny; } else bb = true;
    } else if (oy) {
      var my = sy < 0 ? modes[2] : modes[3];
      if (my === 2) sy = (sy + ny) % ny; else if (my === 0) { sy = y; d = MIRY[i]; } else bb = true;
    } else if (ox) {
      var mx = sx < 0 ? modes[0] : modes[1];
      if (mx === 2) sx = (sx + nx) % nx; else if (mx === 0) { sx = x; d = MIRX[i]; } else bb = true;
    }
    if (!bb) {
      var s = sy * nx + sx;
      if (this.mask[s] & 1) bb = true; else return fin[d * N + s];
    }
    return fin[OPP[i] * N + c];
  };

  /* Open-edge boundary cell: fixed velocity, fixed pressure or zero gradient. */
  CpuSolver.prototype._boundary = function (fin, fout, c, m) {
    var N = this.N, nx = this.nx, aux = this.aux, sp = this.sp;
    var kind = m & 15, dir = m >> MASK.DIR_SHIFT;
    var n = dir === 0 ? c + 1 : dir === 1 ? c - 1 : dir === 2 ? c + nx : c - nx;
    if (kind === MASK.VELOCITY) {
      var ud = sp.uIn * sp.drive;
      this._eqCell(fout, c, 1, ud * aux[c], ud * aux[N + c]);
      return;
    }
    var r = 0, mx = 0, my = 0, i, g;
    for (i = 0; i < 9; i++) { g = fin[i * N + n]; r += g; mx += CX[i] * g; my += CY[i] * g; }
    if (kind === MASK.PRESSURE) {
      this._eqCell(fout, c, 1 + sp.pScale * sp.drive * aux[c], mx / r, my / r);
      return;
    }
    for (i = 0; i < 9; i++) fout[i * N + c] = fin[i * N + n]; // zero gradient
    this.mac[c] = r; this.mac[N + c] = mx / r; this.mac[2 * N + c] = my / r;
  };

  CpuSolver.prototype._step = function () {
    var nx = this.nx, ny = this.ny, N = this.N, fin = this.fa, fout = this.fb, mask = this.mask, mac = this.mac, sp = this.sp;
    var aux = this.aux, modes = sp.modes;
    if (this.walls.length) this._force(fin);
    var tau0 = sp.tau0, smag = 18 * Math.SQRT2 * sp.cs2, dTau = sp.spongeTau - tau0;
    var N1 = N, N2 = 2 * N, N3 = 3 * N, N4 = 4 * N, N5 = 5 * N, N6 = 6 * N, N7 = 7 * N, N8 = 8 * N;
    var o = this.rowOff, dn = this.rowDir, bb = this.rowBB, tmp = this.tmp;

    for (var y = 0; y < ny; y++) {
      // Per-row pull rule for interior columns: read population dn[i] at cell c + o[i],
      // or bounce back (bb[i] = 1) off a no-slip bottom or top edge.
      for (var i = 1; i < 9; i++) {
        var sy = y - CY[i];
        bb[i] = 0;
        if (sy >= 0 && sy < ny) { o[i] = -CX[i] - CY[i] * nx; dn[i] = i * N; continue; }
        var wm = sy < 0 ? modes[2] : modes[3];
        if (wm === 0) { o[i] = -CX[i]; dn[i] = MIRY[i] * N; } // specular reflection
        else if (wm === 1) { o[i] = 0; dn[i] = 0; bb[i] = 1; } // bounce-back
        else { o[i] = -CX[i] + (((sy + ny) % ny) - y) * nx; dn[i] = i * N; } // periodic
      }
      var o1 = o[1], o2 = o[2], o3 = o[3], o4 = o[4], o5 = o[5], o6 = o[6], o7 = o[7], o8 = o[8];
      var d1 = dn[1], d2 = dn[2], d3 = dn[3], d4 = dn[4], d5 = dn[5], d6 = dn[6], d7 = dn[7], d8 = dn[8];
      var b1 = bb[1], b2 = bb[2], b3 = bb[3], b4 = bb[4], b5 = bb[5], b6 = bb[6], b7 = bb[7], b8 = bb[8];
      var row = y * nx;
      for (var x = 0; x < nx; x++) {
        var c = row + x, m = mask[c];
        if (m & 1) { this._eqCell(fout, c, 1, 0, 0); continue; }
        if (m) { this._boundary(fin, fout, c, m); continue; }
        var f0 = fin[c], f1, f2, f3, f4, f5, f6, f7, f8;
        if (x === 0 || x === nx - 1) {
          for (i = 1; i < 9; i++) tmp[i] = this._pullGeneral(fin, c, x, y, i, modes);
          f1 = tmp[1]; f2 = tmp[2]; f3 = tmp[3]; f4 = tmp[4]; f5 = tmp[5]; f6 = tmp[6]; f7 = tmp[7]; f8 = tmp[8];
        } else {
          // Pull streaming with halfway bounce-back (opposite population of this cell).
          f1 = (b1 || (mask[c + o1] & 1)) ? fin[N3 + c] : fin[d1 + c + o1];
          f2 = (b2 || (mask[c + o2] & 1)) ? fin[N4 + c] : fin[d2 + c + o2];
          f3 = (b3 || (mask[c + o3] & 1)) ? fin[N1 + c] : fin[d3 + c + o3];
          f4 = (b4 || (mask[c + o4] & 1)) ? fin[N2 + c] : fin[d4 + c + o4];
          f5 = (b5 || (mask[c + o5] & 1)) ? fin[N7 + c] : fin[d5 + c + o5];
          f6 = (b6 || (mask[c + o6] & 1)) ? fin[N8 + c] : fin[d6 + c + o6];
          f7 = (b7 || (mask[c + o7] & 1)) ? fin[N5 + c] : fin[d7 + c + o7];
          f8 = (b8 || (mask[c + o8] & 1)) ? fin[N6 + c] : fin[d8 + c + o8];
        }
        var rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8, ir = 1 / rho;
        var ux = (f1 - f3 + f5 - f6 - f7 + f8) * ir;
        var uy = (f2 - f4 + f5 + f6 - f7 - f8) * ir;
        var usq = 1.5 * (ux * ux + uy * uy);
        var a5 = ux + uy, a6 = -ux + uy, a7 = -ux - uy, a8 = ux - uy;
        var e0 = W0 * rho * (1 - usq);
        var e1 = W1 * rho * (1 + 3 * ux + 4.5 * ux * ux - usq);
        var e2 = W1 * rho * (1 + 3 * uy + 4.5 * uy * uy - usq);
        var e3 = W1 * rho * (1 - 3 * ux + 4.5 * ux * ux - usq);
        var e4 = W1 * rho * (1 - 3 * uy + 4.5 * uy * uy - usq);
        var e5 = W2 * rho * (1 + 3 * a5 + 4.5 * a5 * a5 - usq);
        var e6 = W2 * rho * (1 + 3 * a6 + 4.5 * a6 * a6 - usq);
        var e7 = W2 * rho * (1 + 3 * a7 + 4.5 * a7 * a7 - usq);
        var e8 = W2 * rho * (1 + 3 * a8 + 4.5 * a8 * a8 - usq);
        var sw = aux[N2 + c];
        var tau = tau0 + dTau * sw * sw;
        if (smag > 0) {
          var n1 = f1 - e1, n2 = f2 - e2, n3 = f3 - e3, n4 = f4 - e4, n5 = f5 - e5, n6 = f6 - e6, n7 = f7 - e7, n8 = f8 - e8;
          var pxx = n1 + n3 + n5 + n6 + n7 + n8;
          var pyy = n2 + n4 + n5 + n6 + n7 + n8;
          var pxy = n5 - n6 + n7 - n8;
          var q = Math.sqrt(pxx * pxx + pyy * pyy + 2 * pxy * pxy);
          tau = 0.5 * (tau + Math.sqrt(tau * tau + (smag * q) / rho));
        }
        var om = 1 / tau;
        fout[c] = f0 - om * (f0 - e0);
        fout[N + c] = f1 - om * (f1 - e1);
        fout[2 * N + c] = f2 - om * (f2 - e2);
        fout[3 * N + c] = f3 - om * (f3 - e3);
        fout[4 * N + c] = f4 - om * (f4 - e4);
        fout[5 * N + c] = f5 - om * (f5 - e5);
        fout[6 * N + c] = f6 - om * (f6 - e6);
        fout[7 * N + c] = f7 - om * (f7 - e7);
        fout[8 * N + c] = f8 - om * (f8 - e8);
        mac[c] = rho; mac[N + c] = ux; mac[2 * N + c] = uy;
      }
    }
    this.fa = fout; this.fb = fin;
  };

  /* Advance up to maxSteps (stopping early past the CPU time budget), then sample and draw. */
  CpuSolver.prototype.frame = function (maxSteps, view) {
    var t0 = performance.now(), n = 0;
    while (n < maxSteps) {
      this._step(); n++;
      if (performance.now() - t0 > M.cpuBudgetMs) break;
    }
    if (this.grid) this._sample();
    if (view && this.ctx) this.render(view);
    return n;
  };

  /* Velocity at the vector sample points (zero inside solids). */
  CpuSolver.prototype._sample = function () {
    var g = this.grid, nx = this.nx, N = this.N, out = this.samples, mac = this.mac, mask = this.mask;
    for (var j = 0; j < g.nsy; j++) {
      for (var i = 0; i < g.nsx; i++) {
        var k = j * g.nsx + i, c = (g.offy + j * g.stride) * nx + g.offx + i * g.stride;
        var solid = mask[c] & 1;
        out[2 * k] = solid ? 0 : mac[N + c]; out[2 * k + 1] = solid ? 0 : mac[2 * N + c];
      }
    }
    this.sampleVersion++;
  };

  /* Average force per step since the last call, plus a density probe for divergence checks. */
  CpuSolver.prototype.pollForces = function () {
    var r = {
      fx: this.nForce ? this.fx / this.nForce : 0,
      fy: this.nForce ? this.fy / this.nForce : 0,
      n: this.nForce, rho: this.mac[this.probe],
    };
    this.fx = this.fy = 0; this.nForce = 0;
    return r;
  };

  /* Field value at each cell, mapped to the colour axis t (0..1). Same formulas as fieldAt() in the WGSL. */
  CpuSolver.prototype._fieldCells = function (view) {
    var nx = this.nx, ny = this.ny, N = this.N, mac = this.mac, out = this.tcell;
    var U = view.uRef, R = view.range, cpScale = 1 / (3 * 0.5 * U * U), f = view.field;
    for (var y = 0; y < ny; y++) {
      var yN = Math.min(y + 1, ny - 1), yS = Math.max(y - 1, 0);
      for (var x = 0; x < nx; x++) {
        var c = y * nx + x, t;
        if (f === 0) t = Math.sqrt(mac[N + c] * mac[N + c] + mac[2 * N + c] * mac[2 * N + c]) / U / R;
        else if (f === 1) {
          var xE = Math.min(x + 1, nx - 1), xW = Math.max(x - 1, 0);
          var w = 0.5 * ((mac[2 * N + y * nx + xE] - mac[2 * N + y * nx + xW]) - (mac[N + yN * nx + x] - mac[N + yS * nx + x]));
          t = 0.5 + (0.5 * w * view.lRef) / U / R;
        } else if (f === 2) t = 0.5 + (0.5 * (mac[c] - 1) * cpScale) / R;
        else if (f === 3) t = 0.5 + (0.5 * mac[N + c]) / U / R;
        else t = 0.5 + (0.5 * mac[2 * N + c]) / U / R;
        out[c] = t;
      }
    }
  };

  /* Draw the field at renderScale pixels per cell: bilinear interpolation between
   * cell centres, then smooth colours, filled contours or contour lines. */
  CpuSolver.prototype.render = function (view) {
    if (view.scale) this._setScale(view.scale);
    var nx = this.nx, ny = this.ny, mask = this.mask, data = this.img.data, tc = this.tcell, G = this.G;
    var k = this.k, Wp = nx * k, Hp = ny * k, lev = view.levels, style = view.style;
    var lut = this.luts[view.cmap];
    var to255 = function (v) { return Math.round(255 * v); };
    var colObj = L.COLORMAPS.solid.map(to255), colWall = L.COLORMAPS.wall.map(to255), colLine = L.COLORMAPS.line.map(to255);
    var lm = L.COLORMAPS.lineMix;
    this._fieldCells(view);
    var px, py, xc, yc, x0, y0, x1, y1, tx, ty, t;
    for (py = 0; py < Hp; py++) {
      yc = (Hp - py - 0.5) / k - 0.5;
      y0 = Math.floor(yc); ty = yc - y0; y1 = Math.min(y0 + 1, ny - 1); y0 = Math.max(y0, 0);
      for (px = 0; px < Wp; px++) {
        xc = (px + 0.5) / k - 0.5;
        x0 = Math.floor(xc); tx = xc - x0; x1 = Math.min(x0 + 1, nx - 1); x0 = Math.max(x0, 0);
        var a = tc[y0 * nx + x0] + tx * (tc[y0 * nx + x1] - tc[y0 * nx + x0]);
        var b = tc[y1 * nx + x0] + tx * (tc[y1 * nx + x1] - tc[y1 * nx + x0]);
        t = a + ty * (b - a);
        G[py * Wp + px] = Math.max(0, Math.min(1, t)) * lev;
      }
    }
    var band = function (g) { return Math.min(Math.floor(g), lev - 1); };
    for (py = 0; py < Hp; py++) {
      var cy = Math.min(ny - 1, Math.floor((Hp - 1 - py) / k));
      for (px = 0; px < Wp; px++) {
        var o = 4 * (py * Wp + px), m = mask[cy * nx + Math.floor(px / k)], col;
        data[o + 3] = 255;
        if (m & 1) {
          col = m === MASK.OBJECT || m === MASK.SKETCH_WALL ? colObj : colWall;
          data[o] = col[0]; data[o + 1] = col[1]; data[o + 2] = col[2];
          continue;
        }
        var g = G[py * Wp + px], tt = g / lev;
        if (style === 1) tt = (band(g) + 0.5) / lev;
        var li = Math.max(0, Math.min(255, Math.round(tt * 255))) * 3;
        var r = lut[li], gg = lut[li + 1], bl = lut[li + 2];
        if (style !== 0) {
          var bnd = band(g);
          var edge = (px + 1 < Wp && band(G[py * Wp + px + 1]) !== bnd) || (py + 1 < Hp && band(G[(py + 1) * Wp + px]) !== bnd);
          if (edge) { r += lm * (colLine[0] - r); gg += lm * (colLine[1] - gg); bl += lm * (colLine[2] - bl); }
        }
        data[o] = r; data[o + 1] = gg; data[o + 2] = bl;
      }
    }
    this.ctx.putImageData(this.img, 0, 0);
  };

  L.CpuSolver = CpuSolver;
})(window.LBM);
