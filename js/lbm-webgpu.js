/*
 * Pocket Flow 2D: WebGPU solver.
 *
 * The WGSL is generated from the tables in config.js, so every direction is
 * unrolled and the lattice constants and mask codes cannot drift from the CPU
 * solver. Per time step the queue runs two compute dispatches:
 *   force   one workgroup sums the momentum exchange on the object links
 *   step    pull streaming + boundaries + BGK/Smagorinsky collision, one thread per cell
 * then a render pass draws the chosen field straight from the GPU buffers.
 * Forces and velocity-vector samples are read back every few frames through
 * one small staging buffer.
 */
'use strict';
(function (L) {
  var D = L.D2Q9, M = L.MODEL, MASK = L.MASK;

  function flt(v) { var s = String(v); return /[.eE]/.test(s) ? s : s + '.0'; }
  function u(v) { return v + 'u'; }

  /* c_i · u as a WGSL expression, e.g. "(ux - uy)". */
  function cuExpr(i) {
    var t = [];
    if (D.cx[i]) t.push((D.cx[i] < 0 ? '-' : '') + 'ux');
    if (D.cy[i]) t.push((D.cy[i] < 0 ? '-' : '') + 'uy');
    if (!t.length) return '0.0';
    return '(' + t.join(' + ').replace('+ -', '- ') + ')';
  }

  var COMMON = [
    'struct Params {',
    '  nx: u32, ny: u32, mL: u32, mR: u32,',
    '  mB: u32, mT: u32, nWall: u32, pad0: u32,',
    '  uDrive: f32, pDrive: f32, tau0: f32, cs2: f32,',
    '  spongeTau: f32, pad1: f32, pad2: f32, pad3: f32,',
    '};',
    '@group(0) @binding(0) var<uniform> P: Params;',
    'fn cid(x: i32, y: i32) -> u32 { return u32(y) * P.nx + u32(x); }',
    '',
  ].join('\n');

  function eqLine(i, target) {
    return target + ' = ' + flt(D.w[i]) + ' * rho * (1.0 + 3.0 * ' + cuExpr(i) + ' + 4.5 * ' + cuExpr(i) + ' * ' + cuExpr(i) + ' - usq);';
  }

  /* Pull of direction i into f<i>, with the rules of CpuSolver._pullGeneral. */
  function pullCode(i) {
    var cx = D.cx[i], cy = D.cy[i];
    var ycase = 'let wm = select(P.mT, P.mB, sy < 0); if (wm == 2u) { sy = (sy + nyi) % nyi; } else if (wm == 0u) { sy = yi; d = ' + u(D.mirY[i]) + '; } else { bb = true; }';
    var xcase = 'let wm = select(P.mR, P.mL, sx < 0); if (wm == 2u) { sx = (sx + nxi) % nxi; } else if (wm == 0u) { sx = xi; d = ' + u(D.mirX[i]) + '; } else { bb = true; }';
    var s = '  var f' + i + ': f32;\n  {\n';
    s += '    var sx = xi - (' + cx + ');\n    var sy = yi - (' + cy + ');\n    var d = ' + u(i) + ';\n    var bb = false;\n';
    if (cx && cy) {
      s += '    let ox = sx < 0 || sx >= nxi;\n    let oy = sy < 0 || sy >= nyi;\n';
      s += '    if (ox && oy) { if (P.mL == 2u && P.mB == 2u) { sx = (sx + nxi) % nxi; sy = (sy + nyi) % nyi; } else { bb = true; } }\n';
      s += '    else if (oy) { ' + ycase + ' }\n    else if (ox) { ' + xcase + ' }\n';
    } else if (cy) {
      s += '    if (sy < 0 || sy >= nyi) { ' + ycase + ' }\n';
    } else {
      s += '    if (sx < 0 || sx >= nxi) { ' + xcase + ' }\n';
    }
    s += '    if (!bb) { let s = cid(sx, sy); if ((mask[s] & 1u) == 1u) { bb = true; } else { f' + i + ' = fin[d * N + s]; } }\n';
    s += '    if (bb) { f' + i + ' = fin[' + u(D.opp[i]) + ' * N + c]; }\n  }\n';
    return s;
  }

  function sumExpr(fn) {
    var t = [];
    for (var i = 0; i < 9; i++) { var s = fn(i); if (s) t.push(s); }
    return t.join(' + ').replace(/\+ -/g, '- ');
  }

  function stepWGSL() {
    var i, s = COMMON;
    s += '@group(0) @binding(1) var<storage, read> fin: array<f32>;\n';
    s += '@group(0) @binding(2) var<storage, read_write> fout: array<f32>;\n';
    s += '@group(0) @binding(3) var<storage, read> mask: array<u32>;\n';
    s += '@group(0) @binding(4) var<storage, read_write> mac: array<f32>;\n';
    s += '@group(0) @binding(5) var<storage, read> aux: array<f32>;\n\n';
    s += 'fn writeEq(c: u32, N: u32, rho: f32, ux: f32, uy: f32) {\n  let usq = 1.5 * (ux * ux + uy * uy);\n';
    for (i = 0; i < 9; i++) s += '  ' + eqLine(i, 'fout[' + i + 'u * N + c]') + '\n';
    s += '  mac[c] = rho; mac[N + c] = ux; mac[2u * N + c] = uy;\n}\n\n';
    s += 'fn moments(c: u32, N: u32) -> vec3f {\n';
    for (i = 0; i < 9; i++) s += '  let g' + i + ' = fin[' + i + 'u * N + c];\n';
    s += '  let rho = ' + sumExpr(function (k) { return 'g' + k; }) + ';\n';
    s += '  return vec3f(rho, (' + sumExpr(function (k) { return D.cx[k] ? (D.cx[k] < 0 ? '-' : '') + 'g' + k : ''; }) + ') / rho, (' +
      sumExpr(function (k) { return D.cy[k] ? (D.cy[k] < 0 ? '-' : '') + 'g' + k : ''; }) + ') / rho);\n}\n\n';
    s += '@compute @workgroup_size(' + M.workgroup + ', ' + M.workgroup + ')\n';
    s += 'fn main(@builtin(global_invocation_id) gid: vec3<u32>) {\n';
    s += '  if (gid.x >= P.nx || gid.y >= P.ny) { return; }\n';
    s += '  let nxi = i32(P.nx);\n  let nyi = i32(P.ny);\n  let xi = i32(gid.x);\n  let yi = i32(gid.y);\n';
    s += '  let N = P.nx * P.ny;\n  let c = gid.y * P.nx + gid.x;\n  let m = mask[c];\n';
    s += '  if ((m & 1u) == 1u) { writeEq(c, N, 1.0, 0.0, 0.0); return; }\n';
    s += '  if (m != 0u) {\n';
    s += '    let kind = m & 15u;\n    let dir = m >> ' + u(MASK.DIR_SHIFT) + ';\n';
    s += '    var n = c + 1u;\n    if (dir == 1u) { n = c - 1u; } else if (dir == 2u) { n = c + P.nx; } else if (dir == 3u) { n = c - P.nx; }\n';
    s += '    if (kind == ' + u(MASK.VELOCITY) + ') { writeEq(c, N, 1.0, P.uDrive * aux[c], P.uDrive * aux[N + c]); return; }\n';
    s += '    let mo = moments(n, N);\n';
    s += '    if (kind == ' + u(MASK.PRESSURE) + ') { writeEq(c, N, 1.0 + P.pDrive * aux[c], mo.y, mo.z); return; }\n';
    s += '    for (var i = 0u; i < 9u; i = i + 1u) { fout[i * N + c] = fin[i * N + n]; }\n';
    s += '    mac[c] = mo.x; mac[N + c] = mo.y; mac[2u * N + c] = mo.z;\n    return;\n  }\n';
    s += '  let f0 = fin[c];\n';
    for (i = 1; i < 9; i++) s += pullCode(i);
    s += '  let rho = ' + sumExpr(function (k) { return 'f' + k; }) + ';\n';
    s += '  let ux = (' + sumExpr(function (k) { return D.cx[k] ? (D.cx[k] < 0 ? '-' : '') + 'f' + k : ''; }) + ') / rho;\n';
    s += '  let uy = (' + sumExpr(function (k) { return D.cy[k] ? (D.cy[k] < 0 ? '-' : '') + 'f' + k : ''; }) + ') / rho;\n';
    s += '  let usq = 1.5 * (ux * ux + uy * uy);\n';
    for (i = 0; i < 9; i++) s += '  ' + eqLine(i, 'let e' + i) + '\n';
    s += '  let sw = aux[2u * N + c];\n';
    s += '  var tau = P.tau0 + (P.spongeTau - P.tau0) * sw * sw;\n';
    s += '  if (P.cs2 > 0.0) {\n';
    s += '    let pxx = ' + sumExpr(function (k) { return D.cx[k] ? '(f' + k + ' - e' + k + ')' : ''; }) + ';\n';
    s += '    let pyy = ' + sumExpr(function (k) { return D.cy[k] ? '(f' + k + ' - e' + k + ')' : ''; }) + ';\n';
    s += '    let pxy = ' + sumExpr(function (k) { var p = D.cx[k] * D.cy[k]; return p ? (p < 0 ? '-' : '') + '(f' + k + ' - e' + k + ')' : ''; }) + ';\n';
    s += '    let q = sqrt(pxx * pxx + pyy * pyy + 2.0 * pxy * pxy);\n';
    s += '    tau = 0.5 * (tau + sqrt(tau * tau + ' + flt(18 * Math.SQRT2) + ' * P.cs2 * q / rho));\n  }\n';
    s += '  let om = 1.0 / tau;\n';
    for (i = 0; i < 9; i++) s += '  fout[' + i + 'u * N + c] = f' + i + ' - om * (f' + i + ' - e' + i + ');\n';
    s += '  mac[c] = rho; mac[N + c] = ux; mac[2u * N + c] = uy;\n}\n';
    return s;
  }

  function forceWGSL() {
    var s = COMMON;
    s += '@group(0) @binding(1) var<storage, read> fin: array<f32>;\n';
    s += '@group(0) @binding(3) var<storage, read> mask: array<u32>;\n';
    s += '@group(0) @binding(6) var<storage, read> wallCells: array<u32>;\n';
    s += '@group(0) @binding(7) var<storage, read_write> acc: array<f32>;\n';
    s += 'var<workgroup> sfx: array<f32, 256>;\nvar<workgroup> sfy: array<f32, 256>;\n\n';
    s += '@compute @workgroup_size(256)\nfn main(@builtin(local_invocation_index) t: u32) {\n';
    s += '  let N = P.nx * P.ny;\n  let nxi = i32(P.nx);\n  let nyi = i32(P.ny);\n  var fx = 0.0;\n  var fy = 0.0;\n';
    s += '  for (var k = t; k < P.nWall; k = k + 256u) {\n';
    s += '    let c = wallCells[k];\n    let xi = i32(c % P.nx);\n    let yi = i32(c / P.nx);\n';
    for (var j = 1; j < 9; j++) {
      var cx = D.cx[j], cy = D.cy[j];
      s += '    { let sx = xi - (' + cx + '); let sy = yi - (' + cy + '); if (sx >= 0 && sx < nxi && sy >= 0 && sy < nyi) { if (mask[cid(sx, sy)] == ' + u(MASK.OBJECT) + ') {';
      s += ' let g = fin[' + D.opp[j] + 'u * N + c];';
      if (cx) s += ' fx = fx + (' + flt(-2 * cx) + ') * g;';
      if (cy) s += ' fy = fy + (' + flt(-2 * cy) + ') * g;';
      s += ' } } }\n';
    }
    s += '  }\n  sfx[t] = fx;\n  sfy[t] = fy;\n  workgroupBarrier();\n';
    s += '  for (var h = 128u; h > 0u; h = h >> 1u) {\n    if (t < h) { sfx[t] = sfx[t] + sfx[t + h]; sfy[t] = sfy[t] + sfy[t + h]; }\n    workgroupBarrier();\n  }\n';
    s += '  if (t == 0u) { acc[0] = acc[0] + sfx[0]; acc[1] = acc[1] + sfy[0]; acc[2] = acc[2] + 1.0; }\n}\n';
    return s;
  }

  /* Velocity at the vector sample points, as CpuSolver._sample. */
  function sampleWGSL() {
    var s = 'struct SP { nx: u32, ny: u32, stride: u32, nsx: u32, nS: u32, offx: u32, offy: u32, pad: u32, };\n';
    s += '@group(0) @binding(0) var<uniform> S: SP;\n';
    s += '@group(0) @binding(1) var<storage, read> mac: array<f32>;\n';
    s += '@group(0) @binding(2) var<storage, read> mask: array<u32>;\n';
    s += '@group(0) @binding(3) var<storage, read_write> samp: array<f32>;\n\n';
    s += '@compute @workgroup_size(64)\nfn main(@builtin(global_invocation_id) gid: vec3<u32>) {\n';
    s += '  let k = gid.x;\n  if (k >= S.nS) { return; }\n';
    s += '  let c = (S.offy + (k / S.nsx) * S.stride) * S.nx + S.offx + (k % S.nsx) * S.stride;\n';
    s += '  let N = S.nx * S.ny;\n  let solid = (mask[c] & 1u) == 1u;\n';
    s += '  samp[2u * k] = select(mac[N + c], 0.0, solid);\n  samp[2u * k + 1u] = select(mac[2u * N + c], 0.0, solid);\n}\n';
    return s;
  }

  /* Field drawing, as CpuSolver.render: bilinear field between cell centres,
   * then smooth colours, filled contours or contour lines. */
  function renderWGSL() {
    var C = L.COLORMAPS;
    var s = 'struct RP { nx: u32, ny: u32, field: u32, cmap: u32, style: u32, levels: u32, scale: u32, pad0: u32, uRef: f32, lRef: f32, range: f32, pad1: f32, };\n';
    s += '@group(0) @binding(0) var<uniform> R: RP;\n';
    s += '@group(0) @binding(1) var<storage, read> mac: array<f32>;\n';
    s += '@group(0) @binding(2) var<storage, read> mask: array<u32>;\n\n';
    L.CMAP_IDS.forEach(function (k, i) { s += L.wgslColormap('cmap' + i, C[k]) + '\n'; });
    s += '@vertex fn vs(@builtin(vertex_index) i: u32) -> @builtin(position) vec4f {\n';
    s += '  var p = array<vec2f, 3>(vec2f(-1.0, -1.0), vec2f(3.0, -1.0), vec2f(-1.0, 3.0));\n  return vec4f(p[i], 0.0, 1.0);\n}\n\n';
    s += 'fn at(x: i32, y: i32) -> u32 { return u32(clamp(y, 0, i32(R.ny) - 1)) * R.nx + u32(clamp(x, 0, i32(R.nx) - 1)); }\n\n';
    s += 'fn fieldAt(x: i32, y: i32) -> f32 {\n  let N = R.nx * R.ny;\n  let c = at(x, y);\n';
    s += '  if (R.field == 0u) { return length(vec2f(mac[N + c], mac[2u * N + c])) / R.uRef / R.range; }\n';
    s += '  if (R.field == 1u) {\n';
    s += '    let w = 0.5 * ((mac[2u * N + at(x + 1, y)] - mac[2u * N + at(x - 1, y)]) - (mac[N + at(x, y + 1)] - mac[N + at(x, y - 1)]));\n';
    s += '    return 0.5 + 0.5 * w * R.lRef / R.uRef / R.range;\n  }\n';
    s += '  if (R.field == 2u) { return 0.5 + 0.5 * (mac[c] - 1.0) / (3.0 * 0.5 * R.uRef * R.uRef) / R.range; }\n';
    s += '  if (R.field == 3u) { return 0.5 + 0.5 * mac[N + c] / R.uRef / R.range; }\n';
    s += '  return 0.5 + 0.5 * mac[2u * N + c] / R.uRef / R.range;\n}\n\n';
    s += '@fragment fn fs(@builtin(position) pos: vec4f) -> @location(0) vec4f {\n';
    s += '  let k = f32(R.scale);\n  let xc = pos.x / k - 0.5;\n  let yc = (f32(R.ny * R.scale) - pos.y) / k - 0.5;\n';
    s += '  let x0 = floor(xc);\n  let y0 = floor(yc);\n  let tx = xc - x0;\n  let ty = yc - y0;\n  let ix = i32(x0);\n  let iy = i32(y0);\n';
    s += '  let t = mix(mix(fieldAt(ix, iy), fieldAt(ix + 1, iy), tx), mix(fieldAt(ix, iy + 1), fieldAt(ix + 1, iy + 1), tx), ty);\n';
    s += '  let lev = f32(R.levels);\n  let g = clamp(t, 0.0, 1.0) * lev;\n  let fw = fwidth(g);\n';
    s += '  var tt = g / lev;\n  if (R.style == 1u) { tt = (min(floor(g), lev - 1.0) + 0.5) / lev; }\n';
    s += '  var col = cmap0(tt);\n';
    for (var ci = 1; ci < L.CMAP_IDS.length; ci++) s += '  if (R.cmap == ' + u(ci) + ') { col = cmap' + ci + '(tt); }\n';
    s += '  if (R.style != 0u) {\n';
    s += '    let d = abs(fract(g + 0.5) - 0.5) / max(fw, 1e-4);\n';
    s += '    let inside = step(1e-3, g) * step(g, lev - 1e-3);\n';
    s += '    col = mix(col, vec3f(' + C.line.map(flt).join(', ') + '), ' + flt(C.lineMix) + ' * clamp(1.0 - d, 0.0, 1.0) * inside);\n  }\n';
    s += '  let m = mask[at(i32(floor(pos.x / k)), i32(R.ny) - 1 - i32(floor(pos.y / k)))];\n';
    s += '  if (m == ' + u(MASK.OBJECT) + ' || m == ' + u(MASK.SKETCH_WALL) + ') { return vec4f(' + C.solid.map(flt).join(', ') + ', 1.0); }\n';
    s += '  if ((m & 1u) == 1u) { return vec4f(' + C.wall.map(flt).join(', ') + ', 1.0); }\n';
    s += '  return vec4f(col, 1.0);\n}\n';
    return s;
  }


  /* The adapter and its real limits (the device defaults cap storage buffers at 128 MiB).
   * The largest buffer holds 9 populations per cell (36 bytes). */
  var adapterPromise = null;
  function getAdapter() {
    if (!adapterPromise) {
      adapterPromise = (async function () {
        if (!navigator.gpu) throw new Error('navigator.gpu is missing');
        var a = await navigator.gpu.requestAdapter({ powerPreference: 'high-performance' });
        if (!a) throw new Error('no WebGPU adapter was found');
        return a;
      })();
      adapterPromise.catch(function () { adapterPromise = null; });
    }
    return adapterPromise;
  }
  class WebGPUSolver extends L.Solver {
    constructor(nx, ny) { super('lb', 'webgpu', nx, ny); }

    static async probe() {
      var a = await getAdapter(), lim = a.limits;
      var maxBuf = Math.min(lim.maxStorageBufferBindingSize, lim.maxBufferSize);
      return { maxBuffer: maxBuf, maxCells: Math.floor(maxBuf / 36) };
    }

    static async create(canvas, nx, ny) {
      var adapter = await getAdapter(), lim = adapter.limits;
      adapterPromise = null; // an adapter gives one device; the next solver asks for a fresh one
      var need = 36 * nx * ny;
      if (need > Math.min(lim.maxStorageBufferBindingSize, lim.maxBufferSize)) throw new Error('the grid needs more GPU memory than this device allows');
      var device = await adapter.requestDevice({
        requiredLimits: { maxStorageBufferBindingSize: lim.maxStorageBufferBindingSize, maxBufferSize: lim.maxBufferSize },
      });
      var s = new WebGPUSolver(nx, ny);
      device.pushErrorScope('validation');
      s._init(device, canvas, nx, ny);
      var err = await device.popErrorScope();
      if (err) { device.destroy(); throw new Error('WebGPU setup failed: ' + err.message); }
      return s;
    }

    _init(device, canvas, nx, ny) {
      var B = GPUBufferUsage, self = this;
      this.device = device;
      device.lost.then(function (info) { self.lost = info || { message: 'device lost' }; });

      this.canvas = canvas; this.k = 2;
      canvas.width = nx * this.k; canvas.height = ny * this.k;
      this.ctx = canvas.getContext('webgpu');
      this.format = navigator.gpu.getPreferredCanvasFormat();
      this.ctx.configure({ device: device, format: this.format, alphaMode: 'opaque' });

      var N = this.N;
      this.params = device.createBuffer({ size: 64, usage: B.UNIFORM | B.COPY_DST });
      this.rparams = device.createBuffer({ size: 48, usage: B.UNIFORM | B.COPY_DST });
      this.sparams = device.createBuffer({ size: 32, usage: B.UNIFORM | B.COPY_DST });
      this.fbuf = [0, 1].map(function () { return device.createBuffer({ size: 36 * N, usage: B.STORAGE | B.COPY_DST | B.COPY_SRC }); });
      this.maskBuf = device.createBuffer({ size: 4 * N, usage: B.STORAGE | B.COPY_DST });
      this.auxBuf = device.createBuffer({ size: 12 * N, usage: B.STORAGE | B.COPY_DST });
      this.macBuf = device.createBuffer({ size: 12 * N, usage: B.STORAGE | B.COPY_DST | B.COPY_SRC });
      this.accBuf = device.createBuffer({ size: 16, usage: B.STORAGE | B.COPY_DST | B.COPY_SRC });
      this.sampBuf = device.createBuffer({ size: 8 * M.maxSamples, usage: B.STORAGE | B.COPY_SRC });
      this.staging = device.createBuffer({ size: 32 + 8 * M.maxSamples, usage: B.MAP_READ | B.COPY_DST });
      this.wallBuf = null; this.wallCap = 0; this.nWall = 0;
      this.zeros = new Float32Array(4);

      var mk = function (code) { return device.createShaderModule({ code: code }); };
      this.stepPipe = device.createComputePipeline({ layout: 'auto', compute: { module: mk(stepWGSL()), entryPoint: 'main' } });
      this.forcePipe = device.createComputePipeline({ layout: 'auto', compute: { module: mk(forceWGSL()), entryPoint: 'main' } });
      this.samplePipe = device.createComputePipeline({ layout: 'auto', compute: { module: mk(sampleWGSL()), entryPoint: 'main' } });
      var rmod = mk(renderWGSL());
      this.renderPipe = device.createRenderPipeline({
        layout: 'auto',
        vertex: { module: rmod, entryPoint: 'vs' },
        fragment: { module: rmod, entryPoint: 'fs', targets: [{ format: this.format }] },
        primitive: { topology: 'triangle-list' },
      });

      var fb = this.fbuf;
      this.stepBG = [0, 1].map(function (k) {
        return device.createBindGroup({
          layout: self.stepPipe.getBindGroupLayout(0),
          entries: [
            { binding: 0, resource: { buffer: self.params } },
            { binding: 1, resource: { buffer: fb[k] } },
            { binding: 2, resource: { buffer: fb[1 - k] } },
            { binding: 3, resource: { buffer: self.maskBuf } },
            { binding: 4, resource: { buffer: self.macBuf } },
            { binding: 5, resource: { buffer: self.auxBuf } },
          ],
        });
      });
      this.renderBG = device.createBindGroup({
        layout: this.renderPipe.getBindGroupLayout(0),
        entries: [
          { binding: 0, resource: { buffer: this.rparams } },
          { binding: 1, resource: { buffer: this.macBuf } },
          { binding: 2, resource: { buffer: this.maskBuf } },
        ],
      });
      this.sampleBG = device.createBindGroup({
        layout: this.samplePipe.getBindGroupLayout(0),
        entries: [
          { binding: 0, resource: { buffer: this.sparams } },
          { binding: 1, resource: { buffer: this.macBuf } },
          { binding: 2, resource: { buffer: this.maskBuf } },
          { binding: 3, resource: { buffer: this.sampBuf } },
        ],
      });
      this.cur = 0; this.frames = 0; this.inFlight = 0;
      this.readPending = false; this.lastRead = null;
      this.probe = 0;
      this.paramData = new ArrayBuffer(64);
      this.rpData = new ArrayBuffer(48);
    }

    _forceBindGroups() {
      var self = this, dev = this.device;
      this.forceBG = [0, 1].map(function (k) {
        return dev.createBindGroup({
          layout: self.forcePipe.getBindGroupLayout(0),
          entries: [
            { binding: 0, resource: { buffer: self.params } },
            { binding: 1, resource: { buffer: self.fbuf[k] } },
            { binding: 3, resource: { buffer: self.maskBuf } },
            { binding: 6, resource: { buffer: self.wallBuf } },
            { binding: 7, resource: { buffer: self.accBuf } },
          ],
        });
      });
    }

    setGeometry(geo) {
      var dev = this.device;
      this.geo = geo;
      dev.queue.writeBuffer(this.maskBuf, 0, geo.mask);
      dev.queue.writeBuffer(this.auxBuf, 0, geo.aux);
      var n = geo.wallCells.length;
      if (!this.wallBuf || n > this.wallCap) {
        if (this.wallBuf) this.wallBuf.destroy();
        this.wallCap = Math.max(64, n);
        this.wallBuf = dev.createBuffer({ size: 4 * this.wallCap, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST });
        this._forceBindGroups();
      }
      if (n) dev.queue.writeBuffer(this.wallBuf, 0, geo.wallCells);
      this.nWall = n;
      this.probe = geo.probe;
      dev.queue.writeBuffer(this.accBuf, 0, this.zeros);
      if (this.sp) this.setParams(this.sp);
    }

    setParams(sp) {
      this.sp = sp;
      var w = new Uint32Array(this.paramData), f = new Float32Array(this.paramData);
      w[0] = this.nx; w[1] = this.ny; w[2] = sp.modes[0]; w[3] = sp.modes[1];
      w[4] = sp.modes[2]; w[5] = sp.modes[3]; w[6] = this.nWall; w[7] = 0;
      f[8] = sp.uIn * sp.drive; f[9] = sp.pScale * sp.drive; f[10] = sp.tau0; f[11] = sp.cs2;
      f[12] = sp.spongeTau; f[13] = 0; f[14] = 0; f[15] = 0;
      this.device.queue.writeBuffer(this.params, 0, this.paramData);
    }

    setSampling(grid) {
      super.setSampling(grid);
      if (grid) this.device.queue.writeBuffer(this.sparams, 0, new Uint32Array([this.nx, this.ny, grid.stride, grid.nsx, grid.n, grid.offx, grid.offy, 0]));
    }

    reset() {
      var q = this.device.queue, f0 = L.initialPopulations(this.geo, this.sp);
      q.writeBuffer(this.fbuf[0], 0, f0);
      q.writeBuffer(this.macBuf, 0, L.macroFromPopulations(f0, this.N));
      q.writeBuffer(this.accBuf, 0, this.zeros);
      this.cur = 0; this.lastRead = null;
    }

    /* Queue up to `steps` time steps (one lattice time unit each) and one redraw.
     * Returns the steps queued (0 when the GPU is still busy with earlier frames). */
    frame(steps, view) {
      this.lastSteps = this.lastElapsed = 0;
      if (this.lost) return 0;
      var dev = this.device, self = this;
      if (this.inFlight >= M.gpuMaxInFlight) steps = 0;
      var read = !this.readPending && this.frames++ % M.gpuReadEvery === 0;
      var grid = read ? this.grid : null;
      var enc = dev.createCommandEncoder();
      if (steps > 0 || grid) {
        var pass = enc.beginComputePass();
        var gx = Math.ceil(this.nx / M.workgroup), gy = Math.ceil(this.ny / M.workgroup);
        for (var k = 0; k < steps; k++) {
          if (this.nWall > 0) { pass.setPipeline(this.forcePipe); pass.setBindGroup(0, this.forceBG[this.cur]); pass.dispatchWorkgroups(1); }
          pass.setPipeline(this.stepPipe); pass.setBindGroup(0, this.stepBG[this.cur]); pass.dispatchWorkgroups(gx, gy);
          this.cur = 1 - this.cur;
        }
        if (grid) { pass.setPipeline(this.samplePipe); pass.setBindGroup(0, this.sampleBG); pass.dispatchWorkgroups(Math.ceil(grid.n / 64)); }
        pass.end();
      }
      if (view) {
        var ru = new Uint32Array(this.rpData), rf = new Float32Array(this.rpData);
        ru[0] = this.nx; ru[1] = this.ny; ru[2] = view.field; ru[3] = view.cmap;
        if (view.scale && view.scale !== this.k) { // pixels per cell follow the displayed size (app.js renderScale)
          this.k = view.scale; this.canvas.width = this.nx * this.k; this.canvas.height = this.ny * this.k;
        }
        ru[4] = view.style; ru[5] = view.levels; ru[6] = this.k; ru[7] = 0;
        rf[8] = view.uRef; rf[9] = view.lRef; rf[10] = view.range; rf[11] = 0;
        dev.queue.writeBuffer(this.rparams, 0, this.rpData);
        var rp = enc.beginRenderPass({
          colorAttachments: [{ view: this.ctx.getCurrentTexture().createView(), loadOp: 'clear', storeOp: 'store', clearValue: { r: 0, g: 0, b: 0, a: 1 } }],
        });
        rp.setPipeline(this.renderPipe); rp.setBindGroup(0, this.renderBG); rp.draw(3); rp.end();
      }
      if (read) {
        enc.copyBufferToBuffer(this.accBuf, 0, this.staging, 0, 16);
        enc.copyBufferToBuffer(this.macBuf, 4 * this.probe, this.staging, 16, 4);
        if (grid) enc.copyBufferToBuffer(this.sampBuf, 0, this.staging, 32, 8 * grid.n);
      }
      dev.queue.submit([enc.finish()]);
      this.inFlight++;
      dev.queue.onSubmittedWorkDone().then(function () { self.inFlight--; });
      if (read) {
        dev.queue.writeBuffer(this.accBuf, 0, this.zeros);
        this.readPending = true;
        var bytes = 32 + (grid ? 8 * grid.n : 0);
        this.staging.mapAsync(GPUMapMode.READ, 0, bytes).then(function () {
          var a = new Float32Array(self.staging.getMappedRange(0, bytes).slice(0));
          self.staging.unmap();
          self.readPending = false;
          self.lastRead = { sfx: a[0], sfy: a[1], n: a[2], rho: a[4] };
          if (grid && grid === self.grid) { self.samples.set(a.subarray(8, 8 + 2 * grid.n)); self.sampleVersion++; }
        }, function () { self.readPending = false; });
      }
      this.lastSteps = this.lastElapsed = steps;
      return steps;
    }

    /* Average force per step over the last read-back interval (null if none yet). */
    pollForces() {
      var r = this.lastRead;
      if (!r) return null;
      this.lastRead = null;
      return { fx: r.n ? r.sfx / r.n : 0, fy: r.n ? r.sfy / r.n : 0, n: r.n, rho: r.rho };
    }

    destroy() {
      if (this.ctx.unconfigure) this.ctx.unconfigure();
      this.device.destroy();
    }

    sync() { return this.device.queue.onSubmittedWorkDone(); }

    /* GPU buffers: two population sets (36 B per cell each), mask, aux and the cell fields. */
    memoryBytes() { return 100 * this.N; }
  }

  WebGPUSolver.shaders = { step: stepWGSL, force: forceWGSL, sample: sampleWGSL, render: renderWGSL };
  L.WebGPUSolver = WebGPUSolver;
})(window.LBM);
