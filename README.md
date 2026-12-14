# Pocket Flow 2D

A phone-friendly 2D flow simulator that runs entirely in the browser. It solves the lattice Boltzmann equations on the GPU through WebGPU, and falls back to plain JavaScript on the CPU where WebGPU is missing. You place objects in a wind tunnel or pipe, set the boundary conditions on each edge, and watch contours of |u|, vorticity, pressure or a velocity component, with velocity vectors on top, plus Cd, Cl and the Strouhal number.

It is meant for trends: what happens to the wake when Re doubles, how a tube bank redistributes the flow, what an outlet condition does. It is not meant for design numbers.

## Running and deploying

There is no build step and no backend. The page is static HTML, CSS and classic `<script>` files, so it also opens straight from disk (`file://`).

To publish on GitHub Pages:

1. Push this folder as the root of a repository (or a `docs/` folder).
2. In the repository's **Settings → Pages**, choose **Deploy from a branch** with that branch and folder.
3. Open `https://<user>.github.io/<repo>/`.

The `.nojekyll` file tells Pages to serve the files as they are.

**Copy link** stores the whole case in the address: the scene, every changed setting and the object list. A colleague who opens the link gets the same case. Adding `?backend=cpu` to the address forces the JavaScript solver.

## Browser support

| Browser | Backend |
|---|---|
| Safari on iOS / iPadOS 26 and macOS Tahoe 26 | WebGPU |
| Chrome and Edge 113+ on desktop, Chrome 121+ on Android | WebGPU |
| Firefox 141+ on Windows | WebGPU |
| Older iOS (18 and earlier), other browsers | JavaScript fallback on a coarser grid (240×96) |

Sources: [web.dev, WebGPU in all major browsers](https://web.dev/blog/webgpu-supported-major-browsers), [WebGPU implementation status](https://github.com/gpuweb/gpuweb/wiki/Implementation-Status).

The badge at the top of the page shows which backend and grid are running.

## What you can set

### Scenes

| Scene | Edges | Built-in geometry | Reference length L |
|---|---|---|---|
| External flow (wind tunnel) | velocity in, pressure out, free-slip top and bottom | one cylinder | object 1 |
| Pipe or channel | parabolic velocity in, pressure out, no-slip walls | none | H |
| Backward-facing step | as the pipe; step of height H/2 over the first H/2 (expansion 2) | step | step height |
| U-bend | lower-left leg in, upper-left leg out, no-slip elsewhere | two legs of width 0.32 H joined by a half annulus | leg width |
| Tube bank (heat-exchanger cross-flow) | as external flow | 14 staggered tubes, D = 0.12 H | tube diameter |
| Baffled channel (heat-exchanger shell side) | as the pipe | three baffles, each closing 62 % of the height | H |

Choosing a scene loads its edges, objects, inlet profile and Re. Everything can be changed afterwards.

### Objects

Each scene can hold up to 24 objects from this library:

| Object | Length L | Other settings |
|---|---|---|
| Cylinder | diameter | none |
| Ellipse | major axis | angle, thickness/length |
| Square or rectangle | streamwise side | angle, thickness/length |
| NACA 4-digit airfoil | chord | angle of attack (about the quarter chord), the 4 digits |
| Flat plate | length | angle; thickness 8 % of length, at least 3 cells |
| Triangle (wedge, apex upstream) | base | angle, depth/base |

- A sphere has no 2D equivalent. The cylinder is its 2D section, so a "sphere" shows the flow past a cylinder, which sheds differently and has a different Cd from a real sphere.
- Positions are fractions of the domain (x of its length, y of its height). Sizes are fractions of the height H.
- With the **Objects** panel open, you can tap an object on the picture to select it and drag it to move it. Tapping empty space moves the selected object there.
- Re, Cd, Cl and St always use **object 1's** length. Cd and Cl are the summed force on all objects, divided by ½ρU²L.

### Boundary conditions

Each edge (left, right, bottom, top) takes one of the conditions in the table below. In the U-bend the left edge is split into two halves with their own conditions.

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
- **Colour map:** ParaView's *Rainbow Uniform* preset by default, with the same 43 control points as ParaView, so the colours match what you see there. The other choice is viridis for unsigned fields with cool-warm for signed ones. With the rainbow, zero of a signed field (vorticity, Cp, u, v) sits in the yellow middle of the map. The page and the scene walls (pipe, bend, step, baffles) are black and the objects you place, tube-bank tubes included, are white, so the coloured flow field is what stands out. Velocity arrows are white with a black outline.
- **Contours:** smooth colours, filled contours, or colours with contour lines, with 4 to 32 levels. Signed fields (vorticity, Cp, u, v) round the level count up to an odd number, so zero sits in the middle of a band and no line traces the noise around zero.
- **Velocity vectors:** off, coarse, medium or fine (about 10, 16 or 24 arrows across H). An arrow is 0.8 sample spacings long at |u| = U and is capped at 1.4 spacings. Arrows below 3 % of U are left out.
- **Colour range scale:** stretches or squeezes the colour range.
- **Sharpness:** the field canvas is sized to the screen's real pixels (displayed width × devicePixelRatio, up to 8 pixels per cell), so the browser never stretches it. Inside each cell the field is interpolated bilinearly, and solid cells are drawn as sharp blocks.
- The chart shows Cd and Cl over the last 40 convective times. The read-outs average over the last 20.

## Model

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

## Validation

All runs on the CPU solver: 400×160 grid, U = 0.08, Cs = 0.1, averaged over the last 20 L/U. External flow uses free-slip side walls, so there is blockage.

| Case | Result | Reference |
|---|---|---|
| Cylinder, Re 100, D = 0.2 H (32 cells) | Cd 1.85, Cl rms 0.39, St 0.203 | Unconfined: Cd ≈ 1.33–1.35, St ≈ 0.164–0.166. The 20 % blockage raises both, as expected |
| Cylinder, Re 100, D = 0.1 H (16 cells) | Cd 1.50, St 0.173 | Less blockage, closer to unconfined; still under-resolved at 16 cells |
| NACA 0012, Re 1000, α = 5°, chord 0.4 H | Cl 0.242 (steady), Cd 0.148 | Published 2D simulations at Re 1000 put Cl at roughly 0.2–0.3; Cd is far above high-Re values because of the thick laminar boundary layers |
| Pipe, Re 50 (H = 64 cells), Poiseuille | Pressure gradient 0.465 per H against 24/Re = 0.48; flow rate 3.9 % low | Exact solution |

GPU and CPU solvers agree to about 4·10⁻⁵ U in velocity and 6·10⁻⁶ in density after 300 steps, in all six scenes and with periodic, zero-gradient, slip and pressure-driven edge mixes.

## Limits

- **2D, laminar or LES-like.** Real flows past bluff bodies are 3D above Re ≈ 190 (cylinder). Above a few thousand, the results here are a smoothed 2D picture, not turbulence.
- **Weakly compressible.** Errors grow as Ma², so keep U at 0.1 or below for numbers. Pressure waves are real in the model and show up in Cp at start-up.
- **τ close to ½.** Viscosity is set by τ. High Re on a coarse grid pushes τ towards ½, where BGK becomes unstable. Smagorinsky then adds viscosity, so the effective Re is lower than the set Re.
- **Stair-stepped walls.** A cell is solid when its centre is inside the shape. Curved and thin surfaces are resolved only to a cell, and an object needs at least about 20 cells across its length for useful forces. The page warns below 12.
- **Blockage.** The domain is 2.5 H long, and objects sit close to its edges. Free-slip sides reduce the effect but don't remove it.
- **Inlet flow rate.** It is a few percent low when the pressure rise across the domain is large (see Boundary conditions).
- **No temperature yet.** The heat-exchanger scenes show the flow paths only. A passive temperature field is a possible next step.
- **The pressure level.** It is set by fixed-pressure edges. With zero-gradient outlets only, the mean pressure can drift slowly.

## Files

```
index.html            page layout
css/style.css         styles, dark theme, phone-first layout
js/config.js          every constant, parameter, scene, object, field and colour map (incl. ParaView's Rainbow Uniform)
js/geometry.js        shapes, scene walls, edge conditions, sponge → mask and aux arrays
js/lbm-webgpu.js      WebGPU solver: step, force, vector-sampling and render shaders (WGSL)
js/lbm-cpu.js         JavaScript solver and renderer with the same equations
js/app.js             controls, objects panel and dragging, URL hash, main loop, Cd/Cl/St, overlay
.nojekyll             serve the files as they are on GitHub Pages
```

## Testing done and not done

**Done** in a Linux container:

- WebGPU through Dawn on a software Vulkan driver (lavapipe), compared with the CPU solver for all scenes and edge mixes.
- The page itself, loaded in jsdom on both backends: scene switching, adding, dragging and removing objects, every boundary condition, contour styles, vectors, grid and backend changes, and the link round trip, all with no script errors.
- The validation runs above.

**Not done:**

- No run on a real iPhone or any real GPU, so speed on a phone and Safari's WebGPU behaviour are untested.
- No real browser engine (Chrome or Safari) rendered the page, so the touch layout and dragging have not been tried by hand.
- On lavapipe, a software GPU on the CPU, the GPU path ran at about 50 million cell updates per second. A real phone GPU is likely faster, but that is untested.
