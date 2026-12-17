# CFD-mobile

A phone-friendly 2D flow simulator that runs entirely in the browser, with two solver methods for the same cases:

- **Lattice Boltzmann (LB):** D2Q9 BGK on the GPU through WebGPU, with a WebAssembly fallback on the CPU (and plain JavaScript as the last resort).
- **Finite volume (FVM):** incompressible Navier–Stokes on a staggered grid with a projection method and a multigrid-preconditioned pressure solve, on the CPU in WebAssembly.

The two CPU solvers are one Rust library (`core/`), compiled to WebAssembly, and run in a background worker so the page stays responsive while they step.

Pick the method under **Scene → Solver method**. You sketch the flow domain and the obstacles with a finger (or start from a preset scene), set a boundary condition on each edge, and watch contours of |u|, vorticity, pressure or a velocity component, with velocity vectors on top, plus Cd, Cl and the Strouhal number.

It is meant for trends: what happens to the wake when Re doubles, how a tube bank redistributes the flow, what an outlet condition does. It is not meant for design numbers.

## Open the app

`https://vinhdxnguyen.github.io/CFD-mobile/`

That link runs the app in any phone or computer browser. This repository page shows only the files, not the running app.

Anyone who has the link can open the app. The simulation runs in each person's own browser and nothing is uploaded, so nobody sees anyone else's case unless it is sent with **Copy link**.

**Copy link** stores the whole case in the address: the scene, the solver method, every changed setting, the object list and a sketched domain with its edge conditions. A colleague who opens the link gets the same case. Adding `?backend=cpu` to the address forces the WebAssembly LB solver, and `?backend=js` the JavaScript one.

## Build it from source

There is no backend, and the page needs no build step to run. It is static HTML, CSS and classic `<script>` files, so it also opens straight from disk (`file://`). The WebAssembly module with the CPU solvers is already in `js/kernel-wasm.js` and `js/kernel-wasm-simd.js`, as base64 text, so it loads from disk too. The page loads one of the two: the SIMD build where the browser has WebAssembly SIMD, the plain build elsewhere.

To rebuild the module after changing the Rust source (needs Rust and its WebAssembly target):

```sh
rustup target add wasm32-unknown-unknown
sh core/build.sh         # writes js/kernel-wasm.js and js/kernel-wasm-simd.js
```

## Browser support

| Browser | Backend |
|---|---|
| Safari on iOS / iPadOS 26 and macOS Tahoe 26 | WebGPU |
| Chrome and Edge 113+ on desktop, Chrome 121+ on Android | WebGPU |
| Firefox 141+ on Windows | WebGPU |
| Older iOS (18 and earlier), other browsers | WebAssembly on one CPU core, on a coarser grid |

The finite volume solver and the LB fallback need only WebAssembly, which every current browser has (Safari since iOS 11). WebAssembly SIMD, which the faster build uses, is in Safari since iOS 16.4, Chrome 91 and Firefox 89. If WebAssembly does not start at all, LB runs in plain JavaScript.

Sources: [web.dev, WebGPU in all major browsers](https://web.dev/blog/webgpu-supported-major-browsers), [WebGPU implementation status](https://github.com/gpuweb/gpuweb/wiki/Implementation-Status).

The badge at the top of the page shows which method, backend and grid are running, for example *FVM · WebAssembly SIMD · 240×96*. *page thread* after the backend means the background worker could not start and the solver steps on the page's own thread.

## Two methods, one case

Both methods solve the **same cases**: every scene, sketched domain, object and boundary condition works with either, and switching the method keeps the case and restarts the flow. That way the methods can be compared on one case, which is the point of having both. One case layer (`js/geometry.js`) turns the case into one set of cell arrays, and each solver reads those.

| | Lattice Boltzmann | Finite volume |
|---|---|---|
| Equations | weakly compressible (Ma = U√3) | incompressible |
| Runs on | WebGPU, or WebAssembly (one CPU core) | WebAssembly (one CPU core) |
| Time step | one lattice step | adaptive, CFL 0.4 (several lattice steps) |
| Pressure | from density, with acoustic waves | Poisson solve each step, no waves |
| Inlet flow rate | a few percent low (equilibrium inlet), much lower when the pressure rise is large | exact |
| Good for | fast, explicit, very large grids on a GPU | pressure-driven internal flows, exact mass balance |

### Solver interface and grid size per device

Every solver is a class on one base class, `LBM.Solver` (`js/solver-base.js`): set the geometry and the parameters, reset, advance a frame, read the forces and the velocity samples, report its memory. The page never asks which solver runs.

- **Methods and backends** are two small tables in `js/solvers.js`. `LBM.SOLVERS` describes a method (its backends in order of preference, its read-outs and warnings); `LBM.BACKENDS` describes where a solver runs (how to start it, how many cells fit). A new one, for example FVM on WebGPU, is one more class and one more entry.
- **`WebGPUSolver`** (`js/lbm-webgpu.js`) steps and draws on the GPU.
- **`KernelSolver`** (`js/solver-kernel.js`) drives the Rust library for both CPU methods. The library runs in a worker (`js/kernel-host.js`); the page sends it the case and how much lattice time to advance, and gets the fields back in a buffer that is handed over, not copied. Only one request is in flight, edits made meanwhile are merged into the next one, and frames from before a reset are dropped. If the worker cannot start, stops, or leaves a request unanswered for 8 s, the same code runs on the page's thread instead, with a note.
- **`CpuSolver`** (`js/lbm-cpu.js`) is LB in plain JavaScript, kept as the last resort.
- **Drawing is separate from solving.** The CPU solvers hand their fields to `CanvasFieldRenderer` (`js/render-canvas.js`); nothing is drawn while the fields and the view are unchanged, for example while paused.

With **Grid height** on **Auto (fit this device)**, the grid is sized for the device:

1. Each backend reports how many cells fit: the GPU's real buffer limits (`maxStorageBufferBindingSize`), or a memory cap on the CPU (2.5 M cells for LB, 1.2 M cells for FVM).
2. A short speed test (0.4 s) measures cell updates per second.
3. The grid is the largest of 64, 96, 128, … 1024 cells across H on which the flow crosses the domain in about 12 s, within the memory limit.

The result is kept in the browser, so the test runs once per device and method. A fixed grid can still be chosen from the same list; a grid that does not fit is lowered, with a note.

## What you can set

### Sketching your own case

Under the picture there are four steps, **1 Sketch · 2 Assign · 3 BCs · 4 Solve**, and the buttons **New sketch**, **Undo** and **Delete**. A step shows ✓ once it is done. In steps 1 to 3 the solver is stopped and the picture is a set-up view of the lattice: fluid cells grey, cells outside the domain and scene walls black, objects and sketched walls white, and boundary cells in their condition's colour. Press **Solve** (step 4, or the Solve button) to start the flow from rest. Going back to steps 1 to 3 stops the solver and clears the field and the Cd/Cl history.

- **New sketch** clears the picture (custom scene, no shapes, no domain) and opens step 1. Undo brings the old case back.
- **1 Sketch:** a row of tools sits under the steps: **Freehand** or **Points**, **Grid** and **Snap** with the grid spacing (0.025, 0.05, 0.1 or 0.25 H). See *Sketch tools* below.

  With **Freehand**, draw one shape per stroke. When you lift your finger, the stroke is fitted and snapped to a shape (see *How strokes are recognised* below). What it becomes by default depends on the shape:
  - a closed shape that covers at least 30 % of the picture, or touches two of its sides, becomes the **flow domain** (and the scene switches to *Custom sketch*);
  - a smaller closed shape becomes a **solid object**, whose force counts in Cd and Cl;
  - an open stroke (a line or a bent line) becomes a **wall**: solid, drawn white, but its force is not counted.

  A row under the picture then shows **Recognised as** (change a rectangle to an ellipse or a polygon, a line to a polyline, and so on; the same stroke is fitted again) and **Use as**. A tap selects a shape.
- **2 Assign:** tap a shape to select it and set **Use as**: solid obstacle, wall or flow domain. Lines, bent lines, plates and airfoils can't be a domain, because they don't enclose anything. Drag a shape to move it; tap empty space to clear the selection. Sizes, angles and other settings of the selected object are under **Sketch and objects**.
- **3 BCs:** one chip per domain edge group, coloured by its condition. Tap a chip or tap the edge on the picture, then set its condition. For a preset scene, the four box edges are set under **Boundary conditions**.
- **4 Solve:** checks a sketched case first. It needs a domain, at least one fixed-velocity edge with a speed above 0, and at least one fixed-pressure or zero-gradient edge. If something is missing, the step that fixes it opens with the reason. Preset scenes bring their own conditions and are not checked. While solving, Run/Pause and Reset flow work as before, and the sliders (Re, inlet speed, object settings) still change the running case live.
- **Delete** removes the selected object, or the sketched domain (the four box edges and their conditions come back). **Undo** goes back one step, up to 30 steps: drawing, moving, deleting, role and shape changes, edge conditions and other settings that change the case.
- The preset scenes stay as templates. Pick one, then draw on top of it: drawn objects join the scene's objects, and drawing a domain switches to *Custom sketch* and keeps the objects.
- The domain lives in the picture's 2.5 H × H frame; anything outside the domain is wall. Domain corners within 0.04 H of the frame are moved onto it.

#### Sketch tools

- **Grid** shows grid lines over the picture, brighter every whole H. **Snap** moves points onto the nearest grid node, and turns the grid on. The tool settings are kept in the browser.
- **Points:** tap two points. A row then asks what to make of them: **Line**, **Circle arc** or **Elliptic arc** (or Cancel).
  - **Line** joins the two points.
  - **Circle arc:** drag to a point the arc should pass through, then lift your finger. The arc is the circle through the three points, from the first point to the second.
  - **Elliptic arc:** half an ellipse whose one axis is the line between the two points. Drag sideways to set how far it bulges (the other semi-axis), then lift your finger.

  Each piece is a wall at first. With a mouse, the point under the pointer is shown before you click.
- **Joining open pieces into a closed shape.** When a new line, bent line or arc ends near the ends of other open pieces, so that together they close a loop, they are joined into one closed shape. Two ends meet when they are closer than 0.3 × the shorter piece, or when the lines through the last segments of the two pieces cross that close to both ends. So four rough strokes that stop short of the corners or overshoot them make a **rectangle**, and two half circles make a circle. The corner is where the two end segments cross, or the middle of the gap when they run nearly parallel.
  - Rough freehand strokes take the shape the recogniser finds for the joined outline (rectangle, circle, ellipse or polygon).
  - Pieces made with **Points** keep their exact outline: four lines with right angles make a rectangle, two arcs of one circle make that circle, and anything else, such as a channel with an elliptic bump, stays a polygon with the arcs in it.
  - The joined shape gets its role like any closed stroke (domain, or solid object). **Undo** gives back the separate pieces.
- **Snap with Freehand** moves the key points of a recognised shape onto the grid: line ends, polygon corners, the corners of an axis-aligned rectangle, the centre of a circle or ellipse.

**Default conditions of a new domain.** The edge (or arc) facing furthest upstream, −x, is a fixed-velocity inlet, the one facing furthest downstream is a fixed-pressure outlet at Cp = 0, and the rest are no-slip walls. Change them under **Boundary conditions**, which lists one entry per domain edge when a domain is sketched, coloured as on the picture in the set-up steps: cyan for velocity, orange for pressure, yellow for zero gradient, white for no-slip.

**Edge groups.** A rectangle or polygon has one condition per straight edge. Where the outline turns by less than 20° from one edge to the next, as along a drawn arc, those edges share one condition, so an arc is one group. A circle or ellipse has four arcs, each a quarter of the outline centred on its right, top, left and bottom (in the ellipse's own axes).

#### How strokes are recognised

All lengths are in units of H, and every threshold is in `LBM.SKETCH` in `js/config.js`.

1. The stroke is resampled to 64 points equally spaced along its path (length P). It is **closed** if its two ends are closer than 0.2 P.
2. **Open strokes.** A least-squares line through the points (the principal axis of their scatter) is accepted when the rms distance to it is below 0.03 P. Otherwise the corners are found with the Ramer–Douglas–Peucker algorithm (tolerance 0.03 P), corners that turn by less than 25° are merged, and the stroke becomes a polyline.
3. **Closed strokes** are fitted four ways, and each fit's rms distance to the stroke is divided by the stroke's equivalent radius P/2π:
   - **circle:** algebraic (Kåsa) fit, minimising Σ(x² + y² + Dx + Ey + F)²;
   - **ellipse:** the direct least-squares ellipse fit of Fitzgibbon, Pilu and Fisher (1999), in the numerically stable form of Halíř and Flusser (1998), on centred and scaled points; the 3×3 eigenproblem is solved through its characteristic cubic;
   - **polygon:** Ramer–Douglas–Peucker corners on the closed loop (tolerance 0.025 P), merging corners that turn by less than 25°;
   - **rectangle:** four polygon corners, each 90° ± 25°. The orientation is the circular mean of 4θ over the four edges (so edges at θ and θ + 90° agree), and the side lengths come from the corner positions in that frame.
4. The simplest model whose relative residual is small wins: a rectangle if it has four right-ish corners and its residual is below 0.6 × the ellipse's; then a polygon with 3 to 6 corners under the same test; then an ellipse, unless its axis ratio is above 0.85 or the circle's residual is within 1.3 × the ellipse's, in which case a circle.
5. Lines, rectangle sides and ellipse axes within 6° of horizontal or vertical are snapped to it.

In tests with synthetic noisy strokes (lines, a V, circles, rotated ellipses and rectangles, a triangle, a pentagon, each with three kinds of noise), all 36 were recognised as drawn. With much heavier wobble, a small rotated rectangle came out as an ellipse; **Recognised as** fixes that in one tap.

#### How a sketched domain becomes lattice boundary conditions

The domain is rasterised once, in JavaScript, into the same mask and aux arrays that the scenes use, so all solvers (LB on CPU or GPU, and FVM) see identical cells. The steps below are written for LB; the finite volume solver reads the same cells as described under *Finite volume model*.

1. A cell whose centre lies outside the outline (even-odd rule), and every cell of the outermost ring of the grid, is a wall cell. Curved outlines are polygons of 24 segments per quarter arc.
2. Objects are filled in, but only on fluid cells, so an object that overlaps the outline is cut by it.
3. Every outside wall cell that shares a side with a fluid cell is a boundary candidate. It takes the condition of the outline edge **nearest to its centre**:
   - **no-slip:** it stays a wall cell, so the wall is the usual halfway bounce-back;
   - **fixed velocity:** it becomes a fixed-velocity cell. Its velocity is the set speed × the profile × the **inward normal of that edge**. With the parabolic profile, the profile 6q(1 − q) runs along the edge group by arc length, so its mean is the set speed;
   - **fixed pressure:** a fixed-pressure cell at ρ = 1 + Cp·½U²/c_s², with the velocity of its inner neighbour;
   - **zero gradient:** it copies all populations from its inner neighbour.

   The inner neighbour is the fluid side-neighbour (left, right, below or above) whose direction is closest to the edge's inward normal. That is the same cell type and the same direction code as on the box edges, so the solvers need no new rule.
4. The outflow sponge grows towards every pressure or zero-gradient cell, over 0.15 × the box length or 0.3 × the domain's smaller extent, whichever is shorter.
5. The reference length L is the first **solid** object's length. With no solid object it is the width of the velocity inlets (their cell count), and with no inlet it is H. The stats line under the chart names which one is used.

On a straight edge that runs along the grid this is exactly what the box edges do: a full-frame rectangle domain gives the same Cd as the old box with no-slip sides (1.89 against 1.86 at Re 100, H = 64, the domain loses the outer ring of cells).

### Scenes

| Scene | Edges | Built-in geometry | Reference length L |
|---|---|---|---|
| External flow (wind tunnel) | velocity in, pressure out, free-slip top and bottom | one cylinder | object 1 |
| Airfoil (NACA 2412 at 6°) | as external flow | NACA 2412, chord 0.45 H, at 6°; Re 1000 | chord |
| Car on a road | as external flow; the free-slip ground stands in for the road, which moves at U in the car's frame | a saloon, length 0.5 H, 0.04 H above the ground; Re 1000 | car length |
| Airplane (side view) | as external flow | fuselage, fin and wing root in side view, length 0.7 H; Re 1000 | airplane length |
| Pipe or channel | parabolic velocity in, pressure out, no-slip walls | none | H |
| Backward-facing step | as the pipe; step of height H/2 over the first H/2 (expansion 2) | step | step height |
| U-bend | lower-left leg in, upper-left leg out, no-slip elsewhere | two legs of width 0.32 H joined by a half annulus | leg width |
| Tube bank (heat-exchanger cross-flow) | as external flow | 14 staggered tubes, D = 0.12 H | tube diameter |
| Baffled channel (heat-exchanger shell side) | as the pipe | three baffles, each closing 62 % of the height | H |
| Custom sketch | velocity in, pressure out, free-slip top and bottom, until you draw a domain | none | see above |

Choosing a scene loads its edges, objects, inlet profile and Re. Everything can be changed afterwards.

### Objects

Each scene can hold up to 24 objects (drawn or added from the list) from this library:

| Object | Length L | Other settings |
|---|---|---|
| Cylinder | diameter | none |
| Ellipse | major axis | angle, thickness/length |
| Square or rectangle | streamwise side | angle, thickness/length |
| NACA 4-digit airfoil | chord | angle of attack (about the quarter chord), the 4 digits |
| Car (side view) | length | angle; a saloon outline with wheels, height 0.29 × length |
| Airplane (side view) | length | angle; fuselage, swept fin and the wing root below the fuselage, height 0.28 × length |
| Flat plate | length | angle; thickness 8 % of length, at least 3 cells |
| Triangle (wedge, apex upstream) | base | angle, depth/base |
| Polygon (sketched only) | circumscribed diameter | angle; the corners are the sketched ones |
| Polyline wall (sketched only) | circumscribed diameter | angle; thickness 8 % of its size, at least 3 cells |

Any object can be a **wall** instead of a solid object (Use as, under the picture). A wall is drawn white and blocks the flow the same way, but its force is left out of Cd and Cl and it is never the reference length.

- The car and the airplane are 2D sections of their side views, so the flow goes over and under them but never round the sides. They show where the flow separates and where the wake is, not real 3D drag or lift. The airplane's side view is the fuselage and fin, not a wing, so it makes little or even negative lift; for wing lift use the airfoil. The car's ground is free-slip, as for a moving road, so there is no ground boundary layer, and the gap under the car is only a few cells on coarse grids.
- A sphere has no 2D equivalent. The cylinder is its 2D section, so a "sphere" shows the flow past a cylinder, which sheds differently and has a different Cd from a real sphere.
- Positions are fractions of the domain (x of its length, y of its height). Sizes are fractions of the height H.
- To tap and drag objects on the picture, use step 2, Assign.
- Re, Cd, Cl and St use the **first solid object's** length. Cd and Cl are the summed force on all solid objects, divided by ½ρU²L.

### Boundary conditions

Each edge (left, right, bottom, top) takes one of the conditions in the table below. In the U-bend the left edge is split into two halves with their own conditions. A sketched domain replaces the four edges with its own (see *How a sketched domain becomes lattice boundary conditions*); it offers fixed velocity, fixed pressure, zero gradient and no-slip.

The table describes the lattice Boltzmann treatment. The finite volume treatment of the same cells is under *Finite volume model*.

| Condition | What the cells do | Use |
|---|---|---|
| Fixed velocity | equilibrium populations at ρ = 1 and the set velocity (uniform or parabolic, mean = set value) | inlet |
| Fixed pressure | equilibrium at ρ = 1 + Cp·½U²/c_s², with the velocity of the inner neighbour | outlet, or a pressure-driven inlet |
| Zero gradient | all populations copied from the inner neighbour | outlet where the pressure level is free |
| No-slip wall | halfway bounce-back | walls |
| Free-slip wall | specular reflection | symmetry plane, far-field side of a wind tunnel |
| Periodic | populations leave one edge and enter the opposite one | infinite row of objects |

- Periodic edges work in pairs. Setting one edge periodic sets the opposite edge too, and leaving periodic gives the opposite edge back its scene condition.
- The page warns when nothing drives the flow, or when fluid comes in and has no way out.

**Why equilibrium instead of Zou–He.** The first version imposed the inlet with the density read from the next cell inward. In tests that trapped an acoustic mode between the inlet and the outlet: the drag kept oscillating at the acoustic frequency instead of settling. Fixing ρ = 1 at the inlet damps those waves, and both solvers then settled to the values in the validation table below.

The price is a small mass deficit. Pressure builds up inside the domain, so the inner cell pushes slightly more mass back through the inlet than equilibrium at ρ = 1 assumes. The deficit is about Cp_inlet·U/4 to Cp_inlet·U/2 of the flow rate: **4 % in the pipe at Re 50**, and less at higher Re or lower U. Zou–He would hit the flow rate exactly but reflects acoustic waves.

### Results display

- **Fields:** velocity magnitude |u|/U, vorticity ω·L/U, pressure coefficient Cp, u/U and v/U.
- **Colour map:** ParaView's *Rainbow Uniform* preset by default, with the same 43 control points as ParaView, so the colours match what you see there. The other choice is viridis for unsigned fields with cool-warm for signed ones. With the rainbow, zero of a signed field (vorticity, Cp, u, v) sits in the yellow middle of the map. The page, the scene walls (pipe, bend, step, baffles) and everything outside a sketched domain are black, and the objects and walls you place or draw, tube-bank tubes included, are white, so the coloured flow field is what stands out. Velocity arrows are white with a black outline.
- **Contours:** smooth colours, filled contours, or colours with contour lines, with 4 to 32 levels. Signed fields (vorticity, Cp, u, v) round the level count up to an odd number, so zero sits in the middle of a band and no line traces the noise around zero.
- **Velocity vectors:** off, coarse, medium or fine (about 10, 16 or 24 arrows across H). An arrow is 0.8 sample spacings long at |u| = U and is capped at 1.4 spacings. Arrows below 3 % of U are left out.
- **Colour range scale:** stretches or squeezes the colour range.
- **Sharpness:** the field canvas is sized to the screen's real pixels (displayed width × devicePixelRatio, up to 8 pixels per cell), so the browser never stretches it. Inside each cell the field is interpolated bilinearly, and solid cells are drawn as sharp blocks.
- The chart shows Cd and Cl over the last 40 convective times. The read-outs average over the last 20.

## Lattice Boltzmann model

All numbers below live in `js/config.js` (`LBM.MODEL`, `LBM.PARAMS`, `LBM.SCENES`, `LBM.OBJECTS`). Both solvers and the renderers read them from there.

### Lattice and collision

D2Q9 lattice with lattice units Δx = Δt = 1 and ρ₀ = 1. The directions are $\mathbf c_i$ ∈ {(0,0), (±1,0), (0,±1), (±1,±1)}, with weights 4/9, 1/9 and 1/36, and $c_s^2 = 1/3$.

BGK collision with pull streaming:

$$f_i(\mathbf x, t+1) = f_i^*(\mathbf x-\mathbf c_i, t), \qquad f_i^* = f_i - \frac{1}{\tau}\left(f_i - f_i^{eq}\right)$$

$$f_i^{eq} = w_i\,\rho\left(1 + 3\,\mathbf c_i\cdot\mathbf u + \tfrac92(\mathbf c_i\cdot\mathbf u)^2 - \tfrac32\,u^2\right), \qquad \rho = \sum_i f_i, \quad \rho\mathbf u = \sum_i \mathbf c_i f_i$$

This recovers the weakly compressible Navier–Stokes equations with $p = c_s^2\rho$ and $\nu = c_s^2(\tau - \tfrac12)$.

### Units and Reynolds number

- The lattice reference speed is U (default 0.08, slider 0.02–0.15). The lattice Mach number is Ma = U·√3; the read-out shows the peak, including a parabolic profile's factor 1.5.
- L in cells is object 1's length, or the scene's reference length when there is no object.
- Then $\nu = U L / Re$ and $\tau_0 = 3\nu + \tfrac12$.
- Time is shown as t·U/L.
- Pressure is shown as $C_p = (\rho - 1)\,c_s^2 / (\tfrac12 U^2)$.
- The **Physical units** panel maps the same Re onto a real fluid and length, so you can read the inlet speed, Δx and Δt that the case stands for.

### Smagorinsky subgrid model

When Cs > 0, the local relaxation time comes from the non-equilibrium momentum flux $\Pi^{neq}_{\alpha\beta} = \sum_i c_{i\alpha}c_{i\beta}(f_i - f_i^{eq})$, using $Q = \sqrt{\Pi^{neq}:\Pi^{neq}}$:

$$\tau = \tfrac12\left(\tau_0 + \sqrt{\tau_0^2 + 18\sqrt2\,C_s^2\,Q/\rho}\right)$$

This adds the eddy viscosity $\nu_t = (C_s\Delta)^2|S|$ and keeps τ away from ½ where the shear is strong. The default is Cs = 0.1. At high Re it is what keeps the run stable, and the effective Reynolds number is then lower than the set value; the page warns when τ₀ < 0.51.

### Outflow sponge

Next to fixed-pressure and zero-gradient edges, τ rises smoothly to 0.9 over 15 % of the domain length (at most 30 % of the distance across):

$$\tau = \tau_0 + (\tau_{sponge} - \tau_0)\,s^2$$

Here s goes from 0 to 1 at the edge. The sponge damps vortices and acoustic waves before they reach the outlet. Turn it off under Numerics to see the bare condition.

### Start-up

- The flow starts at rest, with a small transverse velocity bump (2 % of U) behind object 1 to break the symmetry.
- Inflow velocities and pressure differences ramp up with a smoothstep over 2 L/U.
- Forces are recorded after the ramp.

### Forces

Forces come from momentum exchange on halfway bounce-back links:

$$\mathbf F = \sum_{\mathbf x_f}\sum_{i:\ \mathbf x_f - \mathbf c_i \in \text{object}} -2\,\mathbf c_i\, f_{\bar i}^*(\mathbf x_f)$$

- **Cd and Cl** are $C_{d,l} = F_{x,y}/(\tfrac12\rho_0U^2L)$. Only objects count, not scene walls.
- **Strouhal number** is St = fL/U. f comes from upward crossings of the lift, smoothed over 0.3 L/U and counted with ±½ rms hysteresis. Below a smoothed lift rms of 0.05 no St is shown, because there is no shedding.

## Finite volume model

`core/src/fvm.rs` and `core/src/mg.rs` (Rust, compiled to WebAssembly). It works in the same units as the LB solver (cell size h = 1, the same U and ν = UL/Re), so the page reuses the renderer, the colour scales and the Cd, Cl and Cp formulas.

### Grid and time stepping

Incompressible Navier–Stokes on a staggered (MAC) grid: pressure at cell centres, u and v on the cell faces. A projection method advances each step:

$$\mathbf u^* = \mathbf u^n + \Delta t\left[\left(1+\tfrac r2\right)\mathbf H^n - \tfrac r2\,\mathbf H^{n-1}\right], \qquad \mathbf H = -\nabla\cdot(\mathbf u\mathbf u) + \nabla\cdot(\nu_{eff}\nabla\mathbf u), \qquad r = \Delta t^n/\Delta t^{n-1}$$

$$\nabla^2 p = \nabla\cdot\mathbf u^*/\Delta t, \qquad \mathbf u^{n+1} = \mathbf u^* - \Delta t\,\nabla p$$

- **Time integration:** second-order Adams–Bashforth with a variable step (forward Euler on the first step).
- **Advection:** conservative, with the van Leer TVD limiter on the face values (first order next to reflecting walls).
- **Diffusion:** five-point Laplacian with $\nu_{eff} = \nu + \nu_{sponge}s^2 + (C_s\Delta)^2|S|$: the same Smagorinsky model and outflow sponge as LB (the sponge viscosity matches the LB sponge, capped at 0.03).
- **Time step:** $\Delta t = \min\left(0.4/(|u|+|v|)_{max},\ 0.1/\nu_{max},\ 4\right)$, growing by at most 20 % per step. The page advances by a set amount of lattice time per frame, so both methods show the same t·U/L.
- **Pressure:** kinematic. It is shown as $C_p = p/(\tfrac12U^2)$, the same scale as LB.

### Pressure solve

Conjugate gradients on the fluid cells, preconditioned by one V-cycle of an aggregation multigrid:

- **Aggregates:** 2×2 blocks of cells, split where the cells are not connected (across a thin wall). Coarse operators are Galerkin products. Levels stop at 64 unknowns, solved exactly by Cholesky.
- **Smoother:** one forward and one backward Gauss–Seidel sweep, so the preconditioner is symmetric. The coarse correction is scaled by 1.8.
- **Stop:** when the largest residual is below 10⁻⁴ U/Δt; the last pressure is the starting guess.
- Fixed-pressure cells are Dirichlet conditions. A region with no fixed pressure gets one pinned cell.

Against incomplete Cholesky this cut the iterations per step 5 to 10 times (cylinder 15.7 → 1.9, baffled channel 45 → 4.5) and the run time 2.5 to 3.5 times. At 640×256 it stays at about 3 iterations per step.

### Boundary conditions

The FVM solver reads the same cell types as LB:

| Cell | Finite volume treatment |
|---|---|
| Solid (object, wall) | no-slip, the wall halfway between cell centres (ghost velocity −u) |
| Fixed velocity | face velocity fixed at U × profile × the edge's inward normal |
| Fixed pressure | p fixed at Cp·½U² in the cell, the face velocity follows from the pressure solve |
| Zero gradient | the outflow face velocity copies the face inside; with no fixed pressure anywhere, the outflow is scaled so mass is conserved |
| Free-slip box edge | mirrored tangential velocity, zero normal velocity |
| Periodic box edge | wraps around |

Forces on objects are the pressure and viscous shear on every fluid–object face, integrated over each frame.

## Validation

### Lattice Boltzmann

All runs on the CPU solver: 400×160 grid, U = 0.08, Cs = 0.1, averaged over the last 20 L/U. External flow uses free-slip side walls, so there is blockage.

| Case | Result | Reference |
|---|---|---|
| Cylinder, Re 100, D = 0.2 H (32 cells) | Cd 1.85, Cl rms 0.39, St 0.203 | Unconfined: Cd ≈ 1.33–1.35, St ≈ 0.164–0.166. The 20 % blockage raises both, as expected |
| Cylinder, Re 100, D = 0.1 H (16 cells) | Cd 1.50, St 0.173 | Less blockage, closer to unconfined; still under-resolved at 16 cells |
| NACA 0012, Re 1000, α = 5°, chord 0.4 H | Cl 0.242 (steady), Cd 0.148 | Published 2D simulations at Re 1000 put Cl at roughly 0.2–0.3; Cd is far above high-Re values because of the thick laminar boundary layers |
| Pipe, Re 50 (H = 64 cells), Poiseuille | Pressure gradient 0.465 per H against 24/Re = 0.48; flow rate 3.9 % low | Exact solution |

GPU and CPU solvers agree to about 4·10⁻⁵ U in velocity and 6·10⁻⁶ in density after 300 steps, in all six scenes and with periodic, zero-gradient, slip and pressure-driven edge mixes.

### Finite volume, and the two methods side by side

| Case | FVM | LB | Reference |
|---|---|---|---|
| Pipe, Re 50, H = 64 cells | flow rate 1.000 of set, u_max/U 1.50, Cp drop 0.61 per 2.5 H | flow rate about 4 % low | Poiseuille: u_max/U 1.5, Cp drop 0.59 |
| Cylinder, Re 100, D = 0.2 H, H = 96 cells, t·U/D = 30 | Cd 1.63, St 0.196 | Cd 1.66 | the same blockage in both |
| Cylinder with a zero-gradient outlet | Cd 1.58, flow rate 1.000 | | |
| Backward-facing step, U-bend, tube bank, baffled channel | stable in all, flow rate conserved along the channel | | |
| Airfoil scene, NACA 2412 at 6°, Re 1000, H = 96 cells, t·U/c = 40 | Cd 0.157, Cl 0.22 | Cd 0.157, Cl 0.27 | the two agree on drag; lift differs by about 20 % at this resolution (43 cells along the chord) |
| Car scene, Re 1000, t·U/L = 40 | Cd 0.42, Cl 0.51 | Cd 0.42, Cl 0.59 | a 2D section, so no 3D reference |
| Airplane scene, Re 1000, t·U/L = 40 | Cd 0.37, Cl −1.34 | Cd 0.38, Cl −1.36 | a 2D side view: the downward force comes from the upswept tail and the fin, not from wings |

**One difference worth knowing.** In the baffled channel the LB equilibrium inlet delivered only about 44 % of the set flow rate (the pressure rise across three baffles is large, Cp up to about 15), while the FVM inlet delivers exactly the set flow. So the two methods disagree strongly on that case, and FVM is the one to trust for flow rates and pressure drops of strongly throttled internal flows. In the tube bank, LB's flow rate was 0.76 to 0.80 of the set value and its Cd (44.8) is lower than FVM's (62).

## Limits

- **2D, laminar or LES-like.** Real flows past bluff bodies are 3D above Re ≈ 190 (cylinder). Above a few thousand, the results here are a smoothed 2D picture, not turbulence.
- **Weakly compressible.** Errors grow as Ma², so keep U at 0.1 or below for numbers. Pressure waves are real in the model and show up in Cp at start-up.
- **τ close to ½.** Viscosity is set by τ. High Re on a coarse grid pushes τ towards ½, where BGK becomes unstable. Smagorinsky then adds viscosity, so the effective Re is lower than the set Re.
- **Stair-stepped walls.** A cell is solid when its centre is inside the shape. Curved and thin surfaces are resolved only to a cell, and an object needs at least about 20 cells across its length for useful forces. The page warns below 12.
- **Blockage.** The domain is 2.5 H long, and objects sit close to its edges. Free-slip sides reduce the effect but don't remove it.
- **Inlet flow rate (LB).** It is a few percent low when the pressure rise across the domain is moderate, and much lower in strongly throttled channels (see Boundary conditions and the FVM comparison). The finite volume inlet is exact.
- **Speed on the CPU.** Both CPU solvers use one core. In Node on a cloud server core (cylinder scene, 500×200 = 100,000 cells), one domain crossing took about 6 s with LB in WebAssembly SIMD (1.0 ms per step; about three times that without SIMD, and about eight times with the JavaScript solver) and about 22 s with FVM (5.7 ms per step of about 1.6 lattice time units). Memory was 14 MB for LB and 23 MB for FVM. The same core gives different times on different days, so compare builds in one session: `tools/compare.js` runs two builds of the kernels side by side on every scene and prints their differences and times. A phone core is slower than that, and no phone was timed. `tools/baseline/` has the numbers before and after the move to one Rust library.
- **Sketched domains.**
  - No-slip walls on slanted or curved edges are staircases of cells, with the same accuracy as the curved objects. Free-slip is not offered on sketched edges, because specular reflection only works on grid-aligned walls.
  - A fixed-velocity inlet on a slanted or curved edge is a staircase too. The velocity points along the edge's normal, but the cells sit on steps, so expect some noise in vorticity right at such an inlet. Grid-aligned inlets are clean.
  - The flow-rate deficit of the equilibrium inlet grows with the pressure rise behind it. In a nozzle that narrows 2:1 the delivered flow rate was about 11 % below the set value; in a straight channel it was 2 %.
  - The domain can't be larger than the 2.5 H × H frame, and the grid stays the frame's grid, so a small domain gets few cells. Draw the domain big.
  - A polygon's reference length is its circumscribed diameter, which is larger than its frontal height, so Cd for a sketched polygon is not comparable with a textbook Cd. A circle, ellipse or rectangle uses the usual length.
- **Picked points and arcs.** Arcs are polylines of up to 64 points, and a domain can have up to 64 corners. Cells still follow them as staircases.
- **Bigger cases.** Both methods run on one device. Two further steps are prepared for in the solver interface but not built: FVM on WebGPU (the pressure solve as a GPU multigrid), and WebAssembly threads (which need cross-origin isolation headers that GitHub Pages does not send, so a service worker would have to add them).
- **No temperature yet.** The heat-exchanger scenes show the flow paths only. A passive temperature field is a possible next step.
- **The pressure level.** It is set by fixed-pressure edges. With zero-gradient outlets only, the mean pressure can drift slowly.

## Files

```
index.html            page layout
css/style.css         styles, dark theme, phone-first layout
manifest.webmanifest  app name and icons for Add to Home Screen
pocket-flow-icon.svg, pocket-flow-32.png, icon-180/192/512.png   the app icon (streamlines around a cylinder)
js/config.js          every constant, parameter, scene, object, field and colour map (incl. ParaView's Rainbow Uniform)
js/sketch.js          stroke recognition, joining open pieces, grid snapping, arcs from points, sketched domains, their outlines and link format
js/geometry.js        shapes, scene walls, edge conditions, sketched domains, sponge → mask and aux arrays (shared by all solvers)
js/solver-base.js     the Solver base class: the contract every solver follows
js/render-canvas.js   CanvasFieldRenderer: draws the CPU solvers' fields (contours, bands, lines) on a 2D canvas
js/lbm-webgpu.js      WebGPUSolver: LB on WebGPU, with step, force, vector-sampling and render shaders (WGSL)
js/kernel-host.js     runs the WebAssembly library, in a worker or on the page thread
js/solver-kernel.js   KernelSolver: loads the library, talks to the worker, falls back to the page thread
js/kernel-wasm.js, js/kernel-wasm-simd.js   the compiled library (base64), plain and SIMD builds, made by core/build.sh
js/lbm-cpu.js         CpuSolver: LB in plain JavaScript, the last resort
js/solvers.js         methods and backends, device limits, speed test and Auto grid
js/app.js             controls, sketch steps and tools, undo, objects panel and dragging, URL hash, main loop, Cd/Cl/St, overlay
core/src/lib.rs       the library's interface to the page: one case, one field buffer, either method
core/src/lbm.rs       lattice Boltzmann kernel (Rust): D2Q9 BGK, Smagorinsky, sponge, boundary cells, forces
core/src/fvm.rs       finite volume kernel (Rust): MAC grid, projection, AB2, van Leer, boundary conditions, forces
core/src/mg.rs        aggregation multigrid preconditioner for the pressure solve
core/src/lanes.rs     one loop body for scalars and for WebAssembly SIMD lanes
core/build.sh         builds both WebAssembly builds and writes the two js/kernel-wasm files
tools/bench.js        solver benchmark and regression numbers in Node; tools/baseline/ holds the results before and after
tools/compare.js      two builds of the kernels side by side on every scene: differences, times, memory
tools/smoke.js        loads the page in jsdom (needs `npm install jsdom`) and drives it with and without a worker
.nojekyll             serve the files as they are on GitHub Pages
```

## Testing done and not done

**Done** in a Linux container:

- WebGPU through Dawn on a software Vulkan driver (lavapipe), compared with the CPU solver for all scenes and edge mixes.
- The page itself, loaded in jsdom on both backends: scene switching, adding, dragging and removing objects, every boundary condition, contour styles, vectors, grid and backend changes, and the link round trip, all with no script errors.
- Sketching, in jsdom with simulated pointer strokes on both backends: a rectangle and an elliptical domain, a circle, a triangle, a line and a bent line, role and shape changes, edge conditions, select by tap, drag, delete, undo, and the link round trip of a sketched case.
- The finite volume solver in Node: the Poiseuille channel, the cylinder against LB, every scene, zero-gradient outlets, grids up to 640×256, and the page in jsdom with the method switch and the Auto grid.
- The airfoil, car and airplane scenes on all three backends (LB on WebGPU and JavaScript, FVM in WebAssembly): stable, with LB and FVM drag within 3 % of each other at 240×96.
- The sketch tools in jsdom with simulated pointer events: four rough strokes with gaps, overshoot and reversed directions joined into a rectangle domain, two half circles joined into a circle, four snapped lines from Points joined into the full frame, circle and elliptic arcs, a channel with an elliptic bump solved with both methods, and the link round trip of 64-point shapes.
- Sketched domains in the CPU solver: a full-frame rectangle, a converging-diverging nozzle, a tilted quadrilateral with a polygon object and a bent wall inside, and a circular domain, all stable, with the flow rate constant along the channel.
- The validation runs above.
- The CPU solvers after the move to one Rust library, in Node: both kernels step by step against the solvers they replace on all ten scenes (velocities within 5·10⁻⁵ U for LB and 6·10⁻⁹ U for FVM at a tight pressure tolerance), and `tools/bench.js` for forces, flow rate, speed and memory (`tools/baseline/`).
- The page with the worker, in jsdom with a Node worker thread standing in for the browser's (`tools/smoke.js`): start-up with a worker, without one, with one that never answers, one that dies mid-run and one that goes silent mid-run, and with WebAssembly switched off; in each, grid changes, vectors, a burst of edits, reset, forces, the method switch and the JavaScript backend.

**Not done:**

- No run on a real iPhone or any real GPU, so speed on a phone, Safari's WebGPU behaviour and the Auto grid sizes a phone picks are untested.
- No real browser engine (Chrome or Safari) rendered the page, so the touch layout, drawing and dragging have not been tried by hand, and neither has the background worker in a real browser (including when the page is opened from `file://`, where some browsers refuse workers and the page-thread fallback takes over). How well real finger strokes are recognised is only tested with synthetic noise.
- On lavapipe, a software GPU on the CPU, the GPU path ran at about 50 million cell updates per second. A real phone GPU is likely faster, but that is untested.
