/*
 * Mobile App CFD: field renderer for a 2D canvas.
 *
 * Draws cell fields (mac = rho | ux | uy, plus the cell mask) from any solver
 * that keeps them on the CPU side. The picture is the same as the WebGPU
 * render pass in lbm-webgpu.js: the field is interpolated bilinearly between
 * cell centres at `scale` canvas pixels per cell, then shown as smooth colours,
 * filled contours or contour lines; solids stay sharp cell blocks.
 *
 * It keeps one image buffer and two pixel rows of work space, and redraws only
 * when the fields or the view changed.
 */
'use strict';
(function (L) {
  var MASK = L.MASK;
  var LITTLE = new Uint8Array(new Uint32Array([1]).buffer)[0] === 1;

  function pack(r, g, b) {
    return (LITTLE ? (255 << 24) | (b << 16) | (g << 8) | r : (r << 24) | (g << 16) | (b << 8) | 255) >>> 0;
  }
  function pack01(c) { return pack(Math.round(255 * c[0]), Math.round(255 * c[1]), Math.round(255 * c[2])); }

  class CanvasFieldRenderer {
    constructor(canvas, nx, ny) {
      this.canvas = canvas; this.ctx = canvas.getContext('2d');
      this.nx = nx; this.ny = ny; this.N = nx * ny;
      this.k = 0; this.key = '';
      this.tcell = new Float32Array(this.N); // field per cell on the colour axis (0..1)
      this.vrow = new Float64Array(nx);
      var line = L.COLORMAPS.line.map(function (v) { return 255 * v; }), mix = L.COLORMAPS.lineMix;
      // Packed colours per map: plain, and blended with the contour line colour.
      this.luts = L.CMAP_IDS.map(function (id) {
        var lut = L.buildLut(L.COLORMAPS[id]), plain = new Uint32Array(256), lined = new Uint32Array(256);
        for (var i = 0; i < 256; i++) {
          var r = lut[3 * i], g = lut[3 * i + 1], b = lut[3 * i + 2];
          plain[i] = pack(r, g, b);
          lined[i] = pack(Math.round(r + mix * (line[0] - r)), Math.round(g + mix * (line[1] - g)), Math.round(b + mix * (line[2] - b)));
        }
        return { plain: plain, lined: lined };
      });
      this.colObj = pack01(L.COLORMAPS.solid); this.colWall = pack01(L.COLORMAPS.wall);
      this._setScale(2);
    }

    /* Resize the canvas to k pixels per cell (k comes from the page, see renderScale in app.js). */
    _setScale(k) {
      if (k === this.k) return;
      this.k = k;
      var nx = this.nx, Wp = nx * k, Hp = this.ny * k;
      this.canvas.width = Wp; this.canvas.height = Hp;
      this.img = this.ctx.createImageData(Wp, Hp);
      this.pix = new Uint32Array(this.img.data.buffer);
      this.rows = [new Float32Array(Wp), new Float32Array(Wp)];
      this.bands = [new Int16Array(Wp), new Int16Array(Wp)];
      // Per pixel column: the two cells it lies between, its weight, and its own cell.
      this.x0 = new Int32Array(Wp); this.x1 = new Int32Array(Wp); this.tx = new Float64Array(Wp); this.cx = new Int32Array(Wp);
      for (var px = 0; px < Wp; px++) {
        var xc = (px + 0.5) / k - 0.5, x0 = Math.floor(xc);
        this.tx[px] = xc - x0; this.x1[px] = Math.min(x0 + 1, nx - 1); this.x0[px] = Math.max(x0, 0);
        this.cx[px] = Math.floor(px / k);
      }
      this.key = '';
    }

    memoryBytes() {
      return this.tcell.byteLength + (this.img ? this.img.data.byteLength : 0) + 12 * this.nx * this.k + 28 * this.nx * this.k;
    }

    /* Field value at each cell, mapped to the colour axis t (0..1). Same formulas as fieldAt() in the WGSL. */
    _fieldCells(mac, view) {
      var nx = this.nx, ny = this.ny, N = this.N, out = this.tcell;
      var U = view.uRef, R = view.range, cpScale = 1 / (3 * 0.5 * U * U), f = view.field;
      var x, c, row;
      if (f === 0) {
        for (c = 0; c < N; c++) out[c] = Math.sqrt(mac[N + c] * mac[N + c] + mac[2 * N + c] * mac[2 * N + c]) / U / R;
      } else if (f === 1) {
        for (var y = 0; y < ny; y++) {
          var rN = Math.min(y + 1, ny - 1) * nx, rS = Math.max(y - 1, 0) * nx;
          row = y * nx;
          for (x = 0; x < nx; x++) {
            var xE = Math.min(x + 1, nx - 1), xW = Math.max(x - 1, 0);
            var w = 0.5 * ((mac[2 * N + row + xE] - mac[2 * N + row + xW]) - (mac[N + rN + x] - mac[N + rS + x]));
            out[row + x] = 0.5 + (0.5 * w * view.lRef) / U / R;
          }
        }
      } else if (f === 2) {
        for (c = 0; c < N; c++) out[c] = 0.5 + (0.5 * (mac[c] - 1) * cpScale) / R;
      } else {
        var o = f === 3 ? N : 2 * N;
        for (c = 0; c < N; c++) out[c] = 0.5 + (0.5 * mac[o + c]) / U / R;
      }
    }

    /* One pixel row of the interpolated field, scaled to 0..lev, and its contour band. */
    _fillRow(py, G, B, lev, banded) {
      var nx = this.nx, ny = this.ny, k = this.k, Wp = nx * k, tc = this.tcell, V = this.vrow;
      var x0 = this.x0, x1 = this.x1, tx = this.tx;
      var yc = (ny * k - py - 0.5) / k - 0.5, y0 = Math.floor(yc), ty = yc - y0;
      var r1 = Math.min(y0 + 1, ny - 1) * nx, r0 = Math.max(y0, 0) * nx, x, px;
      for (x = 0; x < nx; x++) V[x] = tc[r0 + x] + ty * (tc[r1 + x] - tc[r0 + x]);
      for (px = 0; px < Wp; px++) {
        var a = V[x0[px]], t = a + tx[px] * (V[x1[px]] - a);
        G[px] = (t > 0 ? (t < 1 ? t : 1) : 0) * lev; // NaN ends up as 0
      }
      if (banded) {
        var top = lev - 1;
        for (px = 0; px < Wp; px++) { var b = G[px] | 0; B[px] = b < top ? b : top; }
      }
    }

    /* Draw the fields. `stamp` changes whenever mac or mask changed; nothing is
     * drawn when neither they nor the view did. Returns true when it drew. */
    draw(mac, mask, view, stamp) {
      if (view.scale) this._setScale(view.scale);
      var key = [stamp, view.field, view.cmap, view.style, view.levels, view.uRef, view.lRef, view.range].join(',');
      if (key === this.key) return false;
      this.key = key;
      var nx = this.nx, ny = this.ny, k = this.k, Wp = nx * k, Hp = ny * k, pix = this.pix, cx = this.cx;
      var lev = view.levels, style = view.style, banded = style !== 0;
      var lut = this.luts[view.cmap], plain = lut.plain, lined = lut.lined;
      var colObj = this.colObj, colWall = this.colWall, OBJECT = MASK.OBJECT, SKETCH = MASK.SKETCH_WALL;
      var cur = this.rows[0], next = this.rows[1], bcur = this.bands[0], bnext = this.bands[1], swap;
      var sc = 255 / lev, px, m, li;
      this._fieldCells(mac, view);
      this._fillRow(0, cur, bcur, lev, banded);
      for (var py = 0; py < Hp; py++) {
        var last = py + 1 >= Hp;
        if (banded && !last) this._fillRow(py + 1, next, bnext, lev, true);
        var mrow = Math.min(ny - 1, Math.floor((Hp - 1 - py) / k)) * nx, o = py * Wp;
        if (!banded) {
          for (px = 0; px < Wp; px++) {
            m = mask[mrow + cx[px]];
            if (m & 1) { pix[o + px] = m === OBJECT || m === SKETCH ? colObj : colWall; continue; }
            li = (cur[px] * sc + 0.5) | 0;
            pix[o + px] = plain[li > 255 ? 255 : li];
          }
          if (!last) this._fillRow(py + 1, cur, bcur, lev, false);
          continue;
        }
        for (px = 0; px < Wp; px++) {
          m = mask[mrow + cx[px]];
          if (m & 1) { pix[o + px] = m === OBJECT || m === SKETCH ? colObj : colWall; continue; }
          var b = bcur[px];
          li = ((style === 1 ? b + 0.5 : cur[px]) * sc + 0.5) | 0;
          if (li > 255) li = 255;
          var edge = (px + 1 < Wp && bcur[px + 1] !== b) || (!last && bnext[px] !== b);
          pix[o + px] = edge ? lined[li] : plain[li];
        }
        swap = cur; cur = next; next = swap;
        swap = bcur; bcur = bnext; bnext = swap;
      }
      this.ctx.putImageData(this.img, 0, 0);
      return true;
    }
  }

  L.CanvasFieldRenderer = CanvasFieldRenderer;
})(window.LBM);
