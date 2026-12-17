/*
 * Pocket Flow 2D: shared configuration.
 *
 * Every model constant, user parameter, scene preset, object type, field
 * definition and colour map lives in this file, so every solver and the UI
 * read the same numbers. Nothing numeric is hard-coded elsewhere except the
 * D2Q9 lattice itself (the WebAssembly kernels in core/ carry their own copy).
 *
 * Units: unless a name says otherwise, quantities are in lattice units
 * (cell size dx = 1, time step dt = 1, reference density rho0 = 1).
 * Positions are fractions of the domain: x of its length Lx, y of its height H.
 * Object and scene sizes are fractions of H.
 */
'use strict';
var LBM = (window.LBM = window.LBM || {});

/* D2Q9 lattice. Direction order: rest, E, N, W, S, NE, NW, SW, SE. */
LBM.D2Q9 = {
  Q: 9,
  cx: [0, 1, 0, -1, 0, 1, -1, -1, 1],
  cy: [0, 0, 1, 0, -1, 1, 1, -1, -1],
  w: [4 / 9, 1 / 9, 1 / 9, 1 / 9, 1 / 9, 1 / 36, 1 / 36, 1 / 36, 1 / 36],
  opp: [0, 3, 4, 1, 2, 7, 8, 5, 6], // c_opp = -c            (bounce-back)
  mirX: [0, 3, 2, 1, 4, 6, 5, 8, 7], // (cx, cy) -> (-cx, cy) (specular at a left or right wall)
  mirY: [0, 1, 4, 3, 2, 8, 7, 6, 5], // (cx, cy) -> (cx, -cy) (specular at a bottom or top wall)
  cs2: 1 / 3, // lattice speed of sound squared
};

/*
 * Cell mask codes, shared by both solvers and the renderers.
 * Odd codes are solid (halfway bounce-back). Even non-zero codes are boundary
 * cells set by an edge condition; bits 4-5 hold the direction of the inner
 * neighbour they read from: 0 = +x (left edge), 1 = -x (right), 2 = +y (bottom), 3 = -y (top).
 */
LBM.MASK = {
  FLUID: 0,
  OBJECT: 1, // solid object: momentum exchange is summed into Cd and Cl
  WALL: 3, // solid scene wall (pipe walls, step, baffles, outside a sketched domain): no force read-out, drawn black
  SKETCH_WALL: 5, // sketched wall inside the flow: no force read-out, drawn white like the objects
  VELOCITY: 2, // fixed velocity, equilibrium at rho = 1
  PRESSURE: 4, // fixed pressure, velocity copied from the inner neighbour
  ZEROGRAD: 6, // zero gradient: all populations copied from the inner neighbour
  DIR_SHIFT: 4,
};

/* Model and numerical constants. */
LBM.MODEL = {
  aspect: 2.5, // domain length / height, Lx / H
  plateThickness: 0.08, // flat plate thickness / plate length
  minThicknessCells: 3, // thinnest plate in cells (thinner plates leak diagonally)
  minObjectCells: 4, // smallest object length in cells
  perturbAmp: 0.02, // initial transverse velocity bump behind object 1, fraction of U (breaks symmetry)
  rampTime: 2, // inflow velocity and pressure difference ramp up over this many convective times L/U
  spongeLength: 0.15, // outflow sponge length, fraction of Lx
  spongeMaxFraction: 0.3, // a sponge never reaches further than this fraction of the domain across the edge
  spongeTau: 0.9, // relaxation time reached at an outflow edge
  tauWarn: 0.51, // warn when tau0 falls below this
  machWarn: 0.25, // warn when the peak inflow Mach number exceeds this
  pecletWarn: 2, // FVM: warn when the cell Péclet number U·h/ν exceeds this and Cs is off
  minBodyCellsWarn: 12, // warn when L is resolved by fewer cells than this
  rhoMin: 0.5, // density outside [rhoMin, rhoMax] is treated as divergence
  rhoMax: 1.5,
  avgWindow: 20, // averaging window for Cd, Cl, St, in convective times L/U
  stSmooth: 0.3, // lift smoothing window for the Strouhal count, in L/U
  stMinRms: 0.05, // no Strouhal number below this smoothed lift rms (no shedding)
  historyWindow: 40, // time span kept in the force chart, in L/U
  renderScaleMax: 8, // most canvas pixels per cell along each axis. The page picks the scale from the
  // displayed width x devicePixelRatio, so the canvas is never stretched by the browser (fields are
  // interpolated bilinearly inside the cells, solids stay sharp cell blocks)
  vectorScale: 0.8, // an arrow for speed U is this many sample spacings long
  vectorMaxLen: 1.4, // longest arrow, in sample spacings
  vectorMinSpeed: 0.03, // no arrow below this |u|/U (inside solids, dead zones)
  maxSamples: 4096, // upper bound on velocity-vector samples
  cpuBudgetMs: 22, // longest time spent on time steps per animation frame when they run on the page's thread
  workerBudgetMs: 30, // longest run of time steps in the background worker before it sends a frame back
  workerStartMs: 4000, // a worker that has not answered by then is given up for the page's thread
  workerReplyMs: 8000, // a request the worker has not answered for this long (page visible) counts as a worker failure
  // Memory caps in cells: about 100 to 140 B per cell for lattice Boltzmann (JavaScript, WebAssembly), about 230 B for finite volume.
  maxCells: { 'wasm-lb': 2.5e6, 'wasm-fvm': 1.2e6, js: 2.5e6 },
  fitCrossSeconds: 12, // Auto grid: the flow should cross the domain in about this many seconds
  fitTestMs: 400, // length of the speed test behind the Auto grid
  // Finite volume solver (core/src/fvm.rs): time step dt = min(cfl / (|u|max + |v|max), 0.1 / nu_max, dtMax),
  // pressure solve to a divergence below tol * U per cell, at most maxIter iterations per step.
  fvm: { cfl: 0.4, dtMax: 4, tol: 1e-4, maxIter: 400, spongeNuMax: 0.03 },
  gpuReadEvery: 4, // read forces and vectors back from the GPU every n frames
  gpuMaxInFlight: 2, // frames of GPU work allowed in the queue
  workgroup: 8, // compute workgroup is workgroup x workgroup threads
  maxObjects: 24,
};

/* Defaults that depend on the backend (ids as in LBM.BACKENDS, solvers.js). Grid height H in cells
 * before the Auto grid has sized it, lattice time units asked for per frame, and the amount per
 * request in the Auto grid's speed test. */
LBM.BACKEND_DEFAULTS = {
  // maxRenderPixels caps the field canvas (canvas pixels, not cells), so the 2D canvas path keeps its frame rate.
  webgpu: { ny: 160, spf: 30, test: 50, maxRenderPixels: 4e6 },
  'wasm-lb': { ny: 128, spf: 40, test: 40, maxRenderPixels: 5e5 },
  'wasm-fvm': { ny: 96, spf: 40, test: 20, maxRenderPixels: 5e5 },
  js: { ny: 96, spf: 10, test: 10, maxRenderPixels: 5e5 },
};

LBM.FLUIDS = {
  water: { label: 'Water, 20 °C', nu: 1.004e-6 },
  air: { label: 'Air, 20 °C', nu: 1.516e-5 },
  oil: { label: 'Light oil (ν = 1e-4)', nu: 1.0e-4 },
};

/*
 * Object library. size is the object's length L as a fraction of H; ar is
 * thickness / length; angle is in degrees, positive turns the leading edge up.
 * The airfoil pivots about its quarter chord, everything else about its centre.
 */
LBM.OBJECTS = {
  circle: { label: 'Cylinder (2D section of a sphere)', short: 'Cylinder', lengthName: 'diameter', size: 0.2, angle: 0, ar: 1, has: [] },
  ellipse: { label: 'Ellipse', short: 'Ellipse', lengthName: 'major axis', size: 0.25, angle: 0, ar: 0.5, has: ['angle', 'ar'] },
  rect: { label: 'Square or rectangle', short: 'Rectangle', lengthName: 'streamwise side', size: 0.2, angle: 0, ar: 1, has: ['angle', 'ar'] },
  naca: { label: 'NACA 4-digit airfoil', short: 'Airfoil', lengthName: 'chord', size: 0.4, angle: 5, ar: 1, naca: '0012', has: ['angle', 'naca'] },
  plate: { label: 'Flat plate', short: 'Plate', lengthName: 'length', size: 0.25, angle: 90, ar: 1, has: ['angle'] },
  triangle: { label: 'Triangle (wedge, apex upstream)', short: 'Triangle', lengthName: 'base', size: 0.2, angle: 0, ar: 1, has: ['angle', 'ar'] },
  car: { label: 'Car (side view, 2D section)', short: 'Car', lengthName: 'length', size: 0.6, angle: 0, ar: 1, has: ['angle'], lib: 'car' },
  airplane: { label: 'Airplane (side view, 2D section)', short: 'Airplane', lengthName: 'length', size: 0.7, angle: 0, ar: 1, has: ['angle'], lib: 'airplane' },
  // Sketched shapes: pts are vertices relative to the pivot, scaled by size (the circumscribed diameter).
  polygon: { label: 'Polygon (sketched)', short: 'Polygon', lengthName: 'circumscribed diameter', size: 0.2, angle: 0, ar: 1, has: ['angle'], sketchOnly: true },
  polyline: { label: 'Polyline wall (sketched)', short: 'Polyline', lengthName: 'circumscribed diameter', size: 0.2, angle: 0, ar: 1, has: ['angle'], sketchOnly: true },
};

/*
 * Outlines of the library shapes (LBM.OBJECTS[type].lib), one simple polygon
 * each, in units of the object's length: x runs from -0.5 (nose, facing the
 * flow from the left) to 0.5, y is up, and the bounding box is centred on 0.
 * Both are 2D sections: a flow model of the side view, not of the 3D body.
 */
LBM.SHAPE_LIB = (function () {
  // Arc points from angle a0 to a1 (radians, counterclockwise if a1 > a0) about (cx, cy).
  function arc(cx, cy, r, a0, a1, n) {
    var out = [];
    for (var k = 0; k <= n; k++) { var t = a0 + ((a1 - a0) * k) / n; out.push([cx + r * Math.cos(t), cy + r * Math.sin(t)]); }
    return out;
  }
  // Centre the bounding box on the origin and round to 4 decimals.
  function centre(pts) {
    var x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    pts.forEach(function (q) { x0 = Math.min(x0, q[0]); x1 = Math.max(x1, q[0]); y0 = Math.min(y0, q[1]); y1 = Math.max(y1, q[1]); });
    var cx = (x0 + x1) / 2, cy = (y0 + y1) / 2, r4 = function (v) { return Math.round(v * 1e4) / 1e4; };
    return pts.map(function (q) { return [r4(q[0] - cx), r4(q[1] - cy)]; });
  }
  // Car: a saloon with the body floor at 0.06 and wheels of radius 0.075 whose lower parts stick out below it.
  function car() {
    var r = 0.075, yw = r, yf = 0.06, s = Math.asin((yf - yw) / r); // s: angle where a wheel meets the floor
    var top = [[-0.5, 0.13], [-0.47, 0.16], [-0.2, 0.18], [-0.08, 0.29], [0.16, 0.29], [0.34, 0.2], [0.48, 0.19], [0.5, 0.15], [0.5, yf]];
    // along the floor from the back: rear wheel (x = 0.3), then front wheel (x = -0.3), each from its back through its bottom
    var wheel = function (xc) { return arc(xc, yw, r, s, -Math.PI - s, 16); };
    return centre(top.concat(wheel(0.3), wheel(-0.3), [[-0.5, yf]]));
  }
  // Airplane: fuselage of diameter 0.11 with an upswept tail cone and a fin, and the wing root below it
  // (the lower surface of a NACA 2412, chord 0.26, faired into the fuselage).
  function airplane() {
    var pts = [[-0.5, 0], [-0.49, 0.022], [-0.465, 0.037], [-0.43, 0.047], [-0.39, 0.06], [-0.34, 0.065], [-0.3, 0.055], [0.22, 0.055], [0.33, 0.06],
      [0.42, 0.2], [0.5, 0.2], [0.49, 0.05], [0.45, 0.035], [0.3, -0.005], [0.15, -0.04], [0.12, -0.055]];
    var c = 0.26, x0 = -0.14, ycl = -0.065, lo = [];
    for (var k = 20; k >= 0; k--) { // trailing edge to leading edge
      var xc = 0.5 * (1 - Math.cos((Math.PI * k) / 20));
      var yt = 5 * 0.12 * (0.2969 * Math.sqrt(xc) - 0.126 * xc - 0.3516 * xc * xc + 0.2843 * xc * xc * xc - 0.1036 * xc * xc * xc * xc);
      var yc = xc < 0.4 ? (0.02 / 0.16) * (0.8 * xc - xc * xc) : (0.02 / 0.36) * (0.2 + 0.8 * xc - xc * xc);
      lo.push([x0 + c * xc, ycl + c * (yc - yt)]);
    }
    return centre(pts.concat(lo, [[-0.34, -0.055], [-0.43, -0.047], [-0.465, -0.037], [-0.49, -0.022]]));
  }
  return { car: car(), airplane: airplane() };
})();

/* Per-object controls. */
LBM.OBJ_PARAMS = [
  { key: 'x', type: 'range', label: 'Position x / Lx', min: 0, max: 1, step: 0.005 },
  { key: 'y', type: 'range', label: 'Position y / H', min: 0, max: 1, step: 0.005 },
  { key: 'size', type: 'range', label: 'Length / H', min: 0.03, max: 0.8, step: 0.01 },
  { key: 'angle', type: 'range', label: 'Angle (+ = leading edge up)', unit: '°', min: -180, max: 180, step: 0.5 },
  { key: 'ar', type: 'range', label: 'Thickness / length', min: 0.1, max: 2, step: 0.05 },
  { key: 'naca', type: 'text', label: 'NACA digits (e.g. 0012, 2412, 4415)' },
];

/*
 * Edge boundary conditions. mode is how a wall edge is handled during
 * streaming (0 free-slip, 1 no-slip, 2 periodic); open edges get a row of
 * boundary cells instead (cell = LBM.MASK code).
 */
LBM.BC_TYPES = {
  velocity: { label: 'Fixed velocity (inlet)', cell: 2, mode: 1 },
  pressure: { label: 'Fixed pressure (outlet)', cell: 4, mode: 1 },
  zerograd: { label: 'Zero gradient (outflow)', cell: 6, mode: 1 },
  noslip: { label: 'No-slip wall', cell: 0, mode: 1 },
  slip: { label: 'Free-slip wall (symmetry)', cell: 0, mode: 0 },
  periodic: { label: 'Periodic (wraps to the opposite edge)', cell: 0, mode: 2 },
};
LBM.EDGE_IDS = ['L', 'L2', 'R', 'B', 'T'];

/*
 * Scenes. Each loads edge conditions, objects, the inlet profile and Re.
 * structure names a fixed wall layout built in geometry.js. lref is the
 * reference length L (fraction of H) used when there is no object; with an
 * object, L is object 1's length. split cuts the left edge in two halves
 * with their own conditions (the U-bend has its inlet and outlet there).
 */
LBM.SCENES = {
  custom: {
    label: 'Custom sketch (draw your own)', Re: 100, profile: 'uniform', lref: 1, lrefName: 'domain height H',
    edges: { L: ['velocity', 1], R: ['pressure', 0], B: ['slip'], T: ['slip'] },
    objects: [],
  },
  external: {
    label: 'External flow (wind tunnel)', Re: 100, profile: 'uniform', lref: 1, lrefName: 'domain height H',
    edges: { L: ['velocity', 1], R: ['pressure', 0], B: ['slip'], T: ['slip'] },
    objects: [{ type: 'circle', x: 0.2, y: 0.5 }],
  },
  airfoil: {
    label: 'Airfoil (NACA 2412 at 6°)', Re: 1000, profile: 'uniform', lref: 1, lrefName: 'domain height H',
    edges: { L: ['velocity', 1], R: ['pressure', 0], B: ['slip'], T: ['slip'] },
    objects: [{ type: 'naca', x: 0.25, y: 0.5, size: 0.45, angle: 6, naca: '2412' }],
  },
  car: {
    // In the car's frame the road moves at U, so the ground is free-slip (no boundary layer) rather than no-slip.
    label: 'Car on a road (ground clearance 0.04 H)', Re: 1000, profile: 'uniform', lref: 1, lrefName: 'domain height H',
    edges: { L: ['velocity', 1], R: ['pressure', 0], B: ['slip'], T: ['slip'] },
    objects: [{ type: 'car', x: 0.25, y: 0.1125, size: 0.5 }],
  },
  airplane: {
    label: 'Airplane (side view)', Re: 1000, profile: 'uniform', lref: 1, lrefName: 'domain height H',
    edges: { L: ['velocity', 1], R: ['pressure', 0], B: ['slip'], T: ['slip'] },
    objects: [{ type: 'airplane', x: 0.25, y: 0.5, size: 0.7, angle: 0 }],
  },
  pipe: {
    label: 'Pipe or channel', Re: 100, profile: 'parabolic', lref: 1, lrefName: 'channel height H',
    edges: { L: ['velocity', 1], R: ['pressure', 0], B: ['noslip'], T: ['noslip'] },
    objects: [],
  },
  step: {
    label: 'Backward-facing step', Re: 200, profile: 'parabolic', lref: 0.5, lrefName: 'step height h', structure: 'step',
    edges: { L: ['velocity', 1], R: ['pressure', 0], B: ['noslip'], T: ['noslip'] },
    objects: [],
  },
  ubend: {
    label: 'U-bend (return pipe)', Re: 200, profile: 'parabolic', lref: 0.32, lrefName: 'pipe width', structure: 'ubend', split: 0.5,
    edges: { L: ['velocity', 1], L2: ['pressure', 0], R: ['noslip'], B: ['noslip'], T: ['noslip'] },
    objects: [],
  },
  tubebank: {
    label: 'Tube bank (heat-exchanger cross-flow)', Re: 100, profile: 'uniform', lref: 0.12, lrefName: 'tube diameter',
    edges: { L: ['velocity', 1], R: ['pressure', 0], B: ['slip'], T: ['slip'] },
    objects: (function () {
      var out = [], cols = [0.7, 0.95, 1.2, 1.45]; // column positions in units of H
      cols.forEach(function (X, k) {
        var rows = k % 2 ? [0.125, 0.375, 0.625, 0.875] : [0.25, 0.5, 0.75];
        rows.forEach(function (Y) { out.push({ type: 'circle', x: X / 2.5, y: Y, size: 0.12 }); });
      });
      return out;
    })(),
  },
  baffles: {
    label: 'Baffled channel (heat-exchanger shell side)', Re: 100, profile: 'parabolic', lref: 1, lrefName: 'channel height H', structure: 'baffles',
    edges: { L: ['velocity', 1], R: ['pressure', 0], B: ['noslip'], T: ['noslip'] },
    objects: [],
  },
};

/*
 * Sketch recognition (js/sketch.js). Lengths are in units of H; residuals are
 * rms distances divided by the stroke's equivalent radius P / 2π.
 */
LBM.SKETCH = {
  samples: 64, // a stroke is resampled to this many equally spaced points
  minLength: 0.03, // strokes shorter than this are taps
  closeGap: 0.2, // a stroke is closed if its ends are closer than this × its length
  lineTol: 0.03, // an open stroke is a straight line if its rms distance to the fit is below this × its length
  closedTol: 0.12, // largest relative residual accepted for a closed shape
  rdpOpen: 0.03, // corner detection tolerance (Ramer–Douglas–Peucker), × path length
  rdpClosed: 0.025,
  minCornerDeg: 25, // corners that turn less than this are merged
  rectAngleTol: 25, // a 4-corner shape is a rectangle if each corner is 90° ± this
  maxPolygonCorners: 6, // more corners than this reads as a smooth curve
  preferCorners: 0.6, // a rectangle or polygon wins if its residual is below this × the ellipse's
  circleRatio: 0.85, // an ellipse with minor/major above this is a circle
  preferCircle: 1.3, // or if the circle's residual is within this × the ellipse's
  snapDeg: 6, // lines and axes within this of horizontal or vertical are snapped
  edgeSnap: 0.04, // domain corners closer than this to the picture's edge move onto it
  domainMinFraction: 0.3, // a new closed shape covering this fraction of the picture defaults to the domain
  arcSegments: 24, // segments per quarter arc of a circular or elliptical domain
  maxDomainPoints: 64, // most corners of a sketched polygon, polyline or domain
  joinGap: 0.3, // open strokes join into a closed shape when their ends are closer than this × the shorter stroke
  joinMin: 0.02, // ... or closer than this (units of H)
  joinMax: 8, // most strokes joined into one shape
  edgeGroupDeg: 20, // domain edges that turn less than this from the one before share a boundary condition (arcs)
  joinExactTol: 0.01, // joined arcs that fit a circle or ellipse this closely (relative residual) become one
  joinMinArea: 0.01, // a joined loop with area below this × perimeter² is a sliver and is not joined
  gridSteps: [0.025, 0.05, 0.1, 0.25], // grid spacings to choose from, units of H
  gridStep: 0.05, // default grid spacing
  pointArcSegments: 32, // segments of a half ellipse picked from points (a circular arc gets as many per half turn)
  arcMaxRadius: 60, // an arc whose radius is above this × its chord is drawn as a straight line
  pickRadius: 0.05, // tap distance for picking a shape or a domain edge
  undoDepth: 30,
};

/* Displayed fields. id is the code used by both renderers.
 * kind 'seq' maps [0, max] and 'div' maps [-max, max]. */
LBM.FIELDS = {
  speed: { id: 0, kind: 'seq', max: 1.6, label: 'Velocity magnitude |u|/U' },
  vorticity: { id: 1, kind: 'div', max: 5, label: 'Vorticity ω·L/U' },
  pressure: { id: 2, kind: 'div', max: 1.5, label: 'Pressure coefficient Cp' },
  ux: { id: 3, kind: 'div', max: 1.6, label: 'Velocity x-component u/U' },
  uy: { id: 4, kind: 'div', max: 1, label: 'Velocity y-component v/U' },
};

LBM.STYLES = { smooth: { id: 0, label: 'Smooth colours' }, bands: { id: 1, label: 'Filled contours' }, lines: { id: 2, label: 'Colours with contour lines' } };

/* Velocity vectors: rows of arrows across the height H (0 = off). */
LBM.VECTORS = { off: 0, coarse: 10, medium: 16, fine: 24 };

/* Colour maps as control points (linear RGB in 0..1, equally spaced), sampled
 * piecewise-linearly by both renderers and the legend.
 *   rainbow   ParaView's "Rainbow Uniform" preset (43 points, copied from ParaView's ColorMaps.json)
 *   viridis   matplotlib's viridis, 11 points
 *   coolwarm  Moreland's cool-warm diverging map, 9 points */
LBM.COLORMAPS = {
  rainbow: [
    [0.0200, 0.3813, 0.9981], [0.0200, 0.4243, 0.9691], [0.0200, 0.4672, 0.9400],
    [0.0200, 0.5102, 0.9110], [0.0200, 0.5464, 0.8727], [0.0200, 0.5826, 0.8343],
    [0.0200, 0.6188, 0.7960], [0.0200, 0.6525, 0.7498], [0.0200, 0.6863, 0.7036],
    [0.0200, 0.7200, 0.6574], [0.0200, 0.7570, 0.6037], [0.0200, 0.7941, 0.5501],
    [0.0200, 0.8311, 0.4964], [0.0214, 0.8645, 0.4286], [0.0233, 0.8980, 0.3607],
    [0.0160, 0.9310, 0.2926], [0.2742, 0.9526, 0.1536], [0.4934, 0.9619, 0.1112],
    [0.6439, 0.9773, 0.0469], [0.7624, 0.9847, 0.0346], [0.8809, 0.9920, 0.0223],
    [0.9995, 0.9995, 0.0135], [0.9994, 0.9550, 0.0791], [0.9994, 0.9107, 0.1481],
    [0.9994, 0.8663, 0.2172], [0.9993, 0.8180, 0.2172], [0.9991, 0.7698, 0.2172],
    [0.9990, 0.7215, 0.2172], [0.9991, 0.6734, 0.2172], [0.9993, 0.6254, 0.2172],
    [0.9994, 0.5773, 0.2172], [0.9994, 0.5211, 0.2172], [0.9994, 0.4648, 0.2172],
    [0.9994, 0.4086, 0.2172], [0.9948, 0.3318, 0.2112], [0.9867, 0.2595, 0.1901],
    [0.9912, 0.1480, 0.2108], [0.9499, 0.1169, 0.2529], [0.9032, 0.0784, 0.2918],
    [0.8565, 0.0400, 0.3307], [0.7989, 0.0433, 0.3584], [0.7413, 0.0467, 0.3862],
    [0.6837, 0.0500, 0.4139],
  ],
  viridis: [
    [0.267, 0.005, 0.329], [0.283, 0.141, 0.458], [0.254, 0.265, 0.53],
    [0.207, 0.372, 0.553], [0.164, 0.471, 0.558], [0.128, 0.567, 0.551],
    [0.135, 0.659, 0.518], [0.267, 0.749, 0.441], [0.478, 0.821, 0.318],
    [0.741, 0.873, 0.15], [0.993, 0.906, 0.144],
  ],
  coolwarm: [
    [0.23, 0.299, 0.754], [0.406, 0.537, 0.934], [0.602, 0.731, 0.999],
    [0.788, 0.845, 0.939], [0.865, 0.865, 0.865], [0.958, 0.769, 0.678],
    [0.958, 0.602, 0.481], [0.865, 0.397, 0.312], [0.706, 0.016, 0.15],
  ],
  solid: [1, 1, 1], // objects and sketched walls: white, so the flow field stands out on the dark page
  wall: [0, 0, 0], // scene walls (pipe, bend, step, baffles): black, the same as the page, so they read as background
  line: [0.08, 0.08, 0.1], // contour lines
  lineMix: 0.55, // contour line opacity
};
/* Order in which both renderers number the colour maps. */
LBM.CMAP_IDS = ['rainbow', 'viridis', 'coolwarm'];
/* Overlay drawing styles (canvas strokes over the field). Each stroke list is drawn in order. */
LBM.OVERLAY = {
  vector: [['rgba(0,0,0,0.8)', 3], ['rgba(255,255,255,0.95)', 1.4]], // white arrows with a black halo
  markerHalo: ['rgba(0,0,0,0.8)', 2], // halo colour and extra width behind selection rings
  markerOther: 'rgba(255,255,255,0.85)', // outlines of shapes that are not selected
  stroke: ['rgba(0,0,0,0.8)', 'rgba(255,255,255,0.95)'], // the stroke being drawn: halo, core
  grid: 'rgba(255,255,255,0.16)', // sketch grid lines
  gridMajor: 'rgba(255,255,255,0.38)', // every whole H
  // Domain edges, coloured by their condition (also the swatches in the Boundary conditions panel).
  bc: { velocity: '#3fd0dc', pressure: '#ff8a4c', zerograd: '#ffd84a', noslip: '#ffffff', slip: '#8a94a3', periodic: '#b48cff' },
  // Set-up view (Sketch, Assign and BCs steps, flow off): the lattice cells as the solver will see them.
  // Fluid cells grey, cells outside the domain and scene walls black, objects and sketched walls white,
  // boundary cells in their condition's colour from bc above. RGB 0..255.
  pre: { fluid: [38, 43, 51], outside: [0, 0, 0], solid: [255, 255, 255] },
  preLabel: 'rgba(255,255,255,0.7)', // the "flow off" note in the set-up view
  // The selected ring uses the CSS variable --pick.
};
/* Colour schemes the user picks from: the map for unsigned (seq) and signed (div) fields. */
LBM.CMAPS = {
  rainbow: { label: 'Rainbow uniform (ParaView)', seq: 'rainbow', div: 'rainbow' },
  classic: { label: 'Viridis, and cool-warm for signed fields', seq: 'viridis', div: 'coolwarm' },
};

/* Control groups, in display order. The objects group is built in app.js. */
LBM.GROUPS = [
  { id: 'scene', label: 'Scene', open: true },
  { id: 'objects', label: 'Sketch and objects', open: false, custom: true },
  { id: 'bc', label: 'Boundary conditions', open: false },
  { id: 'display', label: 'Results display', open: true },
  { id: 'model', label: 'Numerics', open: false },
  { id: 'units', label: 'Physical units', open: false },
];

LBM.GRID_SIZES = [64, 96, 128, 160, 200, 256, 320, 384, 448, 512, 640, 768, 896, 1024];
function lbmGridOptions() {
  var o = { auto: 'Auto (fit this device)' };
  LBM.GRID_SIZES.forEach(function (n) { o[n] = String(n); });
  return o;
}

function lbmOptions(obj, key, skip) {
  var out = {};
  Object.keys(obj).forEach(function (k) { if (!skip || skip.indexOf(k) < 0) out[k] = obj[k][key]; });
  return out;
}

/* Edge parameters: a type, plus a velocity (× U, into the domain) or a pressure coefficient. */
LBM.edgeKeys = function (id) { return { bc: 'bc' + id, u: 'u' + id, p: 'p' + id }; };
LBM.edgeLabel = function (id, p) {
  if (LBM.SCENES[p.scene].split != null) {
    if (id === 'L') return 'Left edge, lower half';
    if (id === 'L2') return 'Left edge, upper half';
  }
  return { L: 'Left edge', R: 'Right edge', B: 'Bottom edge', T: 'Top edge', L2: 'Left edge, upper half' }[id];
};
function lbmEdgeParams() {
  var out = [];
  LBM.EDGE_IDS.forEach(function (id) {
    var k = LBM.edgeKeys(id), split = id === 'L2';
    var shown = function (p) { return !split || LBM.SCENES[p.scene].split != null; };
    out.push({ key: k.bc, group: 'bc', type: 'select', label: id, edge: id,
      options: lbmOptions(LBM.BC_TYPES, 'label', split ? ['periodic'] : null), def: split ? 'pressure' : 'noslip', apply: 'geometry', when: shown });
    out.push({ key: k.u, group: 'bc', type: 'range', label: 'Velocity into the domain / U', min: 0, max: 2, step: 0.05, def: 1, apply: 'geometry',
      when: function (p) { return shown(p) && p[k.bc] === 'velocity'; } });
    out.push({ key: k.p, group: 'bc', type: 'range', label: 'Pressure coefficient Cp', min: -2, max: 2, step: 0.05, def: 0, apply: 'geometry',
      when: function (p) { return shown(p) && p[k.bc] === 'pressure'; } });
  });
  return out;
}

/*
 * User parameters. The UI, the URL hash and the defaults are all built from
 * this list.
 *   apply: what a change triggers
 *     scene     load the scene presets, rebuild the geometry, restart the flow
 *     geometry  rebuild the mask and boundary data, keep the flow
 *     live      update solver parameters, keep the flow
 *     reset     rebuild the solver and restart the flow
 *     display   colours and overlays only
 *     units     physical-unit readout only
 *   when: show the control only if this returns true
 */
LBM.METHODS = {
  lb: { label: 'Lattice Boltzmann (LB)', short: 'LB', lattice: true }, // lattice: the lattice speed U is a free choice
  fvm: { label: 'Finite volume (FVM, WebAssembly)', short: 'FVM' },
};

LBM.PARAMS = [
  { key: 'method', group: 'scene', type: 'select', label: 'Solver method', options: lbmOptions(LBM.METHODS, 'label'), def: 'lb', apply: 'reset' },
  { key: 'scene', group: 'scene', type: 'select', label: 'Scene', options: lbmOptions(LBM.SCENES, 'label'), def: 'external', apply: 'scene' },
  { key: 'Re', group: 'scene', type: 'log', label: 'Reynolds number Re = U·L/ν', min: 10, max: 20000, def: 100, apply: 'live', sig: 3 },
  { key: 'profile', group: 'scene', type: 'select', label: 'Profile at fixed-velocity edges', options: { uniform: 'Uniform', parabolic: 'Parabolic (mean = set velocity)' }, def: 'uniform', apply: 'geometry' },
].concat(lbmEdgeParams()).concat([
  { key: 'field', group: 'display', type: 'select', label: 'Field', options: lbmOptions(LBM.FIELDS, 'label'), def: 'vorticity', apply: 'display' },
  { key: 'cmap', group: 'display', type: 'select', label: 'Colour map', options: lbmOptions(LBM.CMAPS, 'label'), def: 'rainbow', apply: 'display' },
  { key: 'style', group: 'display', type: 'select', label: 'Contours', options: lbmOptions(LBM.STYLES, 'label'), def: 'smooth', apply: 'display' },
  { key: 'levels', group: 'display', type: 'range', label: 'Contour levels (signed fields round up to odd)', min: 4, max: 32, step: 1, def: 12, apply: 'display',
    when: function (p) { return p.style !== 'smooth'; } },
  { key: 'vectors', group: 'display', type: 'select', label: 'Velocity vectors', options: { off: 'Off', coarse: 'Coarse', medium: 'Medium', fine: 'Fine' }, def: 'off', apply: 'display' },
  { key: 'contrast', group: 'display', type: 'log', label: 'Colour range scale', min: 0.25, max: 4, def: 1, apply: 'display', sig: 2 },
  { key: 'spf', group: 'display', type: 'range', label: 'Time steps per frame (0 = auto)', min: 0, max: 120, step: 1, def: 0, apply: 'none' },

  { key: 'uLB', group: 'model', type: 'range', label: 'Lattice reference speed U (Ma = U·√3)', min: 0.02, max: 0.15, step: 0.005, def: 0.08, apply: 'live',
    when: function (p) { return !!LBM.METHODS[p.method].lattice; } },
  { key: 'cs', group: 'model', type: 'range', label: 'Smagorinsky constant Cs (0 = off)', min: 0, max: 0.2, step: 0.01, def: 0.1, apply: 'live' },
  { key: 'sponge', group: 'model', type: 'check', label: 'Sponge layer at outflow edges', def: true, apply: 'geometry' },
  { key: 'ny', group: 'model', type: 'select', label: 'Grid height H in cells (length = 2.5 H)',
    options: lbmGridOptions(), def: 'auto', apply: 'reset' },
  { key: 'backend', group: 'model', type: 'select', label: 'Compute backend', options: { auto: 'Auto (WebGPU if available)', webgpu: 'WebGPU (GPU)', cpu: 'WebAssembly (CPU)', js: 'JavaScript (CPU, slowest)' }, def: 'auto', apply: 'reset',
    when: function (p) { return LBM.SOLVERS[p.method].backends.length > 1; } },

  { key: 'fluid', group: 'units', type: 'select', label: 'Fluid', options: lbmOptions(LBM.FLUIDS, 'label'), def: 'water', apply: 'units' },
  { key: 'Lphys', group: 'units', type: 'log', label: 'Physical reference length L', unit: 'm', min: 0.001, max: 10, def: 0.05, apply: 'units', sig: 2 },
]);

/* A new object of the given type with the library defaults, placed at (x, y). */
LBM.newObject = function (type, x, y) {
  var d = LBM.OBJECTS[type];
  return { type: type, x: x, y: y, size: d.size, angle: d.angle, ar: d.ar, naca: d.naca || '0012', wall: false };
};

/* Load a scene's parameters into p; returns the scene's objects. */
LBM.applyScene = function (p, name) {
  var sc = LBM.SCENES[name];
  p.scene = name; p.Re = sc.Re; p.profile = sc.profile;
  LBM.EDGE_IDS.forEach(function (id) {
    var e = sc.edges[id] || (id === 'L2' ? ['pressure', 0] : ['noslip']), k = LBM.edgeKeys(id);
    p[k.bc] = e[0];
    p[k.u] = e[0] === 'velocity' && e[1] != null ? e[1] : 1;
    p[k.p] = e[0] === 'pressure' && e[1] != null ? e[1] : 0;
  });
  return sc.objects.map(function (o) {
    var n = LBM.newObject(o.type, o.x, o.y);
    Object.keys(o).forEach(function (k) { n[k] = o[k]; });
    return n;
  });
};

/* Solver parameters derived from the user parameters and the geometry.
 * drive (0..1) is the start-up ramp on inflow velocity and pressure differences. */
LBM.deriveSim = function (p, geo) {
  var M = LBM.MODEL;
  var U = p.uLB;
  var nu = (U * geo.Lcells) / p.Re; // lattice viscosity
  var tau0 = 3 * nu + 0.5; // nu = cs^2 (tau - 1/2)
  return {
    uIn: U, // reference velocity U
    drive: 1, // start-up ramp factor, set by the app
    pScale: 1.5 * U * U, // rho - 1 = Cp · ½ U² / cs²
    nu: nu,
    tau0: tau0,
    cs2: p.cs * p.cs,
    modes: geo.modes, // streaming rule at each edge, [L, R, B, T]
    spongeTau: Math.max(M.spongeTau, tau0),
    machPeak: U * geo.peakInflow * Math.sqrt(3),
  };
};

/* Start-up ramp: smoothstep from 0 to 1 over MODEL.rampTime convective times. */
LBM.rampFactor = function (tStar) {
  var r = Math.max(0, Math.min(1, tStar / LBM.MODEL.rampTime));
  return r * r * (3 - 2 * r);
};

/* Equilibrium populations for one cell, written into f (structure of arrays). */
LBM.writeEquilibrium = function (f, c, N, rho, ux, uy) {
  var D = LBM.D2Q9;
  var usq = 1.5 * (ux * ux + uy * uy);
  for (var i = 0; i < 9; i++) {
    var cu = D.cx[i] * ux + D.cy[i] * uy;
    f[i * N + c] = D.w[i] * rho * (1 + 3 * cu + 4.5 * cu * cu - usq);
  }
};

/* Initial state: fluid at rest (inflow and pressure differences then ramp up,
 * see LBM.rampFactor), plus a small transverse velocity bump just behind
 * object 1 to break the symmetry. A gentle start keeps the acoustic waves
 * that LBM's weak compressibility produces small. */
LBM.initialPopulations = function (geo, sp) {
  var M = LBM.MODEL;
  var nx = geo.nx, ny = geo.ny, N = nx * ny;
  var f = new Float32Array(9 * N);
  var xb = geo.cx0 + geo.Lcells, yb = geo.cy0, sig2 = 2 * geo.Lcells * geo.Lcells;
  var amp = geo.hasBody ? M.perturbAmp * sp.uIn : 0;
  for (var y = 0; y < ny; y++) {
    for (var x = 0; x < nx; x++) {
      var c = y * nx + x;
      if (geo.mask[c] & 1) { LBM.writeEquilibrium(f, c, N, 1, 0, 0); continue; }
      var dx = x + 0.5 - xb, dy = y + 0.5 - yb;
      LBM.writeEquilibrium(f, c, N, 1, 0, amp * Math.exp(-(dx * dx + dy * dy) / sig2));
    }
  }
  return f;
};

/* Density and velocity from populations (used to show the initial state). */
LBM.macroFromPopulations = function (f, N, out) {
  var D = LBM.D2Q9;
  out = out || new Float32Array(3 * N);
  for (var c = 0; c < N; c++) {
    var r = 0, mx = 0, my = 0;
    for (var i = 0; i < 9; i++) { var g = f[i * N + c]; r += g; mx += D.cx[i] * g; my += D.cy[i] * g; }
    out[c] = r; out[N + c] = mx / r; out[2 * N + c] = my / r;
  }
  return out;
};

/* Sample grid for velocity vectors: about `rows` arrows across H, centred. */
LBM.sampleGrid = function (nx, ny, rows) {
  if (!rows) return null;
  var stride = Math.max(2, Math.round(ny / rows));
  var nsx = Math.floor(nx / stride), nsy = Math.floor(ny / stride);
  while (nsx * nsy > LBM.MODEL.maxSamples) { stride++; nsx = Math.floor(nx / stride); nsy = Math.floor(ny / stride); }
  return {
    stride: stride, nsx: nsx, nsy: nsy, n: nsx * nsy,
    offx: Math.floor((nx - (nsx - 1) * stride) / 2), offy: Math.floor((ny - (nsy - 1) * stride) / 2),
  };
};

/* 256-entry RGB lookup table from colour-map control points (CPU renderer, legend). */
LBM.buildLut = function (points, n) {
  n = n || 256;
  var K = points.length, lut = new Uint8ClampedArray(n * 3);
  for (var i = 0; i < n; i++) {
    var t = (i / (n - 1)) * (K - 1), j = Math.min(Math.floor(t), K - 2), a = t - j;
    for (var k = 0; k < 3; k++) lut[i * 3 + k] = Math.round(255 * (points[j][k] + a * (points[j + 1][k] - points[j][k])));
  }
  return lut;
};

/* The same colour map as a WGSL function (GPU renderer). */
LBM.wgslColormap = function (name, points) {
  var K = points.length;
  var pts = points.map(function (c) { return 'vec3f(' + c.map(function (v) { return v.toFixed(4); }).join(', ') + ')'; }).join(',\n    ');
  return 'fn ' + name + '(t0: f32) -> vec3f {\n' +
    '  var p = array<vec3f, ' + K + '>(\n    ' + pts + ');\n' +
    '  let t = clamp(t0, 0.0, 1.0) * ' + (K - 1).toFixed(1) + ';\n' +
    '  let j = min(u32(floor(t)), ' + (K - 2) + 'u);\n' +
    '  return mix(p[j], p[j + 1u], t - f32(j));\n}\n';
};
