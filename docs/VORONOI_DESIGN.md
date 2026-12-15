# Voronoi mesh prototype: design (DRAFT)

**Status.** Prototype, started 2026-12-05 (the user: "lets start building it
as a separate prototype with the potential to put it in production"). Code in
`src/voronoi/`; stages V1, V2, V3a-f, V4a and V4b done (mesh, regional cut, transition ring, C kernels, edge reflection, fused C tendency, adiabatic 3-D core, column physics and edge zones; `docs/RESEARCH_LOG.md`, 2026-12-05). **Current mesh: `src/voronoi/meshes/ontario_1p5_12km_v2_rows.npz` (mesh D, adopted by the user 2026-12-05).** Nothing in
`src/voronoi/` is imported by `forecast.py`, `daily.sh` or any production
path. It moves to production only through the gates below and the user's
decision, the same way the non-hydrostatic core did (`docs/CAM_DESIGN.md`).

## Why

1. **Geometry (P-85).** The production dynamics treat the lat/lon box as a
   flat sheet with one dx, so east–west distances are +8 % / −9 % wrong at the
   south and north edges. A mesh built on the sphere has no such error.
   (Map factors on the existing grid would fix this more cheaply. The
   prototype is not justified by P-85 alone.)
2. **One mesh instead of a nest.** A variable-resolution centroidal Voronoi
   mesh (Ringler et al. 2008) can grade smoothly from ~12 km to ~3 km over the
   Northeast. That would replace the one-way 12 km → 3 km nest and the edge
   problems it brings (P-79). This is the main reason to do it.
3. **The study.** NWP1 was built from the equations with no reference to check
   against. A Voronoi core has one: MPAS (Skamarock et al. 2012) uses exactly
   this discretisation. The same AI building against a published reference is
   a contrast the study does not yet have.

## Design

- **Horizontal.** C-grid staggering on a spherical centroidal Voronoi
  tessellation (SCVT; Du et al. 1999): scalars at generators, normal velocity
  on edges, vorticity at Voronoi vertices. TRiSK operators (Thuburn et al.
  2009; Ringler et al. 2010), which keep steady geostrophic modes steady and
  let the Coriolis term do no work. MPAS field names, so the papers map onto
  the code.
- **Vertical.** Unchanged from NWP1: sigma levels from `SigmaLevels`, lid at
  200 hPa, the same column physics. Column code works on a 1-D list of cells
  as well as on a (y, x) array, so most of `src/dynamics` should carry over.
- **Regional.** The limited-area approach of MPAS (Skamarock et al. 2018): a
  regional cut of a spherical mesh, outer layers of cells specified from the
  driving data and relaxed, as the Davies zone does now.

## Constraints

- **The server allows no installs.** Everything that runs in a forecast is
  numpy (later the C/OpenMP path, as `nh3d_kernels.c`). Mesh generation may
  use more (SciPy or JIGSAW on the desktop) because a mesh is made once,
  saved as `.npz` and shipped.
- Code written for Python 3.9 and NumPy 1.24 (the server's versions).
- Same method as the rest of the project: predictions written before each
  test, one that can fail; tests beside every module, run as scripts.

## Stages and gates

| stage | what | gate to move on |
|---|---|---|
| **V1** | global quasi-uniform SCVT (icosahedral seed + Lloyd), connectivity, TRiSK operators | exact mimetic identities and geostrophic exactness to round-off; operator convergence measured (`v1_predictions.txt`) |
| **V2** | shallow water on the sphere, energy-conserving TRiSK form, RK3 | Williamson et al. (1992) cases 2, 5 and 6 at three resolutions: mass to round-off, energy drift and case-2 error converging; numbers compared with Ringler et al. (2010) |
| **V3** | regional variable-resolution mesh over the Northeast (12 → 3 km), boundary cell layers, relaxation | shallow-water case 2 on the regional mesh with exact edge data stays steady; no reflection at the resolution transition |
| **V4** | 3-D dry hydrostatic sigma core on the mesh | rest-over-terrain test; then forecast-only runs against the production 12 km on the same analyses, frozen and GFS edges, scored by `verify.py` |
| **V5** | NH core, physics hooks, `forecast.py --grid voronoi` | a holdout like test AN, decided by the user |

Each gate is a stopping point: if a stage cannot pass, the prototype stops
there and the record says why.

## What V1 and V2 found that changes the plan

- **Pentagons.** Errors do not converge in the maximum norm next to the 12
  pentagons of the icosahedral mesh (V1 divergence; V2 case 2, largest error
  0.87 deg from a pentagon at level 6). Away from them the scheme is second
  order. V3 therefore cuts the regional mesh so that no pentagon lies inside
  it.
- **Cost.** V2 costs 7.6x the C-grid shallow water per cell per step; 58 % of
  a tendency call is the PV flux (`perp_flux`). Before V4 that term needs a
  C kernel, as the NH core has (`nh3d_kernels.c`).
- **Owed.** A comparison of the V2 case-2 errors with the published tables of
  Ringler et al. (2010).

## Target resolution (user decisions, 2026-12-05)

- **Finest spacing 1.5 km** ("I want to make the smallest grid 1.5km"), not
  3 km. Halving the spacing gives 4x the cells per area and halves the time
  step for the whole mesh (no local time stepping), so the 1.5 km area must be
  limited. Rough sizes, scaled from the current moist 3 km run (~90 min on 26
  threads, budget 150 min) and assuming the Voronoi core reaches the speed of
  today's C kernels:

  | option | cells | cost vs 3 km today |
  |---|---|---|
  | whole Northeast at 1.5 km | ~790 000 | ~9x |
  | 400 x 400 km patch at 1.5 km, rest at 3 km | ~280 000 | ~3.3x |
  | 400 x 400 km patch at 1.5 km, grading to 12 km | ~135 000 | ~1.6x |

- **More cores** ("we can use more cores"). Read with the 2026-10-02 rule:
  past the 26-thread cap is allowed as long as other users can still get
  threads (nice 19, check the load first). The server has 2 x 26 physical
  cores (104 logical). Scaling past 26 threads has **not been measured**:
  the core is memory-bound and a run on the far socket was 33 % slower in
  N1, so doubling the threads will not halve the time. Measure it (the
  existing 3 km C kernels at 26, 39 and 52 threads, off-hours) before the
  patch is sized.
- **Up to 80 % of the cores** ("what about 80%", same day): about 42 of the
  52 physical cores. Rough estimate, unmeasured: 1.3-1.4x faster than 26
  threads (ideal 1.6x; the code is memory-bound and hyper-threads add little
  to it). That does not change which layout fits the 150 min budget: only
  the patch graded to 12 km (~1.7-1.8 h moist). Whether 80 % for hours, four
  times a day, still leaves the other users enough is a question for the
  server's admin.
- **The layout: option C, a 1.5 km patch graded to 12 km** ("lets do c with
  the patch centered on lake ontario and going as wide as syracuse"), then
  made exact: **the 1.5 km patch is the box 42.829864-44.115425 N,
  80.221209-75.493747 W** (about 143 x 382 km, 55 000 km^2). It holds all of
  Lake Ontario's south shore, Toronto, Buffalo, Rochester, Syracuse and most
  of Tug Hill. Outside the box the spacing grows smoothly to 12 km.
- **Size with that box** (12 km Northeast box elsewhere; cost relative to
  today's 3 km moist run, assuming the Voronoi core reaches today's C-kernel
  speed per cell, which it does not yet):

  | transition width | domain west edge | cells | spacing at west edge | cost |
  |---|---|---|---|---|
  | 150 km | 82 W | ~57 000 | 12 km, but the patch is 145 km from the edge | ~0.7x |
  | 200 km | 85 W | ~65 000 | 12 km | ~0.8x |
  | 300 km | 85 W | ~79 000 | 12 km | ~0.9x |

- **Domain west edge at 85 W** ("yes"): the patch's west side was only
  ~145 km from 82 W, inside the 180 km relaxation zone. Transition 200 km.
- **Built (V3a):** `src/voronoi/meshes/ontario_1p5_12km_v1.npz`, 95 631 cells
  on the globe, 64 683 in the domain, made by `mesh_vr.py` (SciPy, generation
  only). Hexagonal-lattice seeds where the spacing is uniform; the 1.5 km box
  is all hexagons except 29 cells at its edge.


## After V3b (2026-12-05)

- **Regional cut done and exact** (`regional.py`): 64 683 cells, 2 specified
  and 5 relaxed layers. Driven by exact data it halves the steady-flow error
  of the global variable mesh.
- **Edge reflection not yet measured.** The global reference used in V3b
  reflected waves itself (its mesh coarsens 300 km outside the domain). Redo
  against a reference with 12 km cells far beyond the domain.
- **Transition ring.** Largest errors (5-9 m in case 2) are 40-100 km
  outside the 1.5 km box and at the 5- and 7-sided cells (2.3x the hexagon
  error). Candidates: a gentler ramp, more Lloyd there, a defect-targeting
  optimiser.
- **Cost.** A day at 1.5 km took 45 min for the regional mesh in numpy on
  one core. The C kernel comes before any real-data run.

## After V3c-e (2026-12-05)

- **Edge:** 2 specified + 5 relaxed layers reflects at most 2.7 % of an
  outgoing gravity wave (V3e); 10 layers is no better. Kept.
- **C kernels** (`voronoi_kernels.c`, `ckernels.py`): equal to NumPy to
  1e-14 over 6 h; a step is 2.8x faster, still 4.6x the C-grid cost per
  cell. The rest of the cost is the bincount operators.
- **Transition ring:** seeding the ring as rows along the box outline (mesh
  D, `meshes/ontario_1p5_12km_v2_rows.npz`) cuts ring defects 43 %, leaves
  none in the 1.5 km box, and lowers every error measured (ring max -16 %,
  ring rms -23 %, box max -36 %). It missed the pre-set 20 % threshold, so
  mesh A stays the reference until the user decides. A wider ramp (300 km)
  made things worse.

## After V3f (2026-12-05)

- **Mesh D adopted** by the user despite the 20 % threshold.
- **Fused C tendency** (`vk_swe_tend`; `ckernels.CShallowWater`,
  `CRegionalShallowWater`): equal to NumPy to 1e-14 over 6 h; 2.75x the
  C-grid cost per cell on one thread, 1.24x at 4 threads; a simulated day
  of shallow water on mesh D takes ~140 s on the desktop's 4 threads.
- **Next: V4**, the 3-D dry hydrostatic sigma core on this mesh.

## V4 plan (2026-12-05)

| part | what | gate |
|---|---|---|
| **V4a** | adiabatic 3-D core (`sigma_core.py`) on global meshes: TRiSK horizontally, production column code vertically | rest over terrain to round-off; mass exact; JW06 steady state and baroclinic wave (**done**, 2026-12-05) |
| **V4b** | column physics reused from `src/dynamics` (Richardson mixing, drag, PAV convective adjustment; land surface and the land/sea z0 map moved to V4c), sponge, divergence damping, 2 + 5 edge zones for u, theta, pi | each scheme equal to the production function on the same columns; a regional run stays stable for 24 h (**done**, 2026-12-07, on a 6-24 km version of mesh D) |
| **V4c** | real data: analysis and GFS edge frames interpolated to mesh D, output matched to stations for `verify.py` | forecast-only runs against the production 12 km on the same analyses; scored as the project scores everything (**done**, 2026-12-08, on the 6-24 km test mesh with frozen edges: gate passed, box prediction C4 failed) |
| **V4d** | fused C kernel for the 3-D tendency | equal to NumPy to round-off; cost per cell-level per step (**kernel done**, 2026-12-07: correct, 4x one thread; cost gate not met) |

V4a found that diffusing theta along sigma surfaces makes wind over terrain
from a resting atmosphere; the Voronoi core diffuses theta minus a pressure
reference instead. The production core did it the old way (P-90); it was
measured there and switched to the same form on 2026-12-06 (test P90).

## After V4b (2026-12-07)

- **Physics coupling:** cell winds by least squares from the edge normal
  winds; production column functions called unchanged; tendencies back to
  edges by the MPAS rule. Rest over a mountain stays at rest to 4e-11 m/s
  for 24 h; the JW06 jet runs 24 h clean. Cost +28 % per step.
- **Short edges.** Variable meshes made by `mesh_vr.py` have a few very
  short Voronoi edges in the transition ring (mesh D: 37 below 0.1 of the
  cell spacing). V4a's del^4 diffusion of u went unstable there. Fixed by a
  per-edge coefficient from the edge's own stencil (`hyper_nu="stencil"`,
  the default in the V4b classes). It is not a no-op on uniform meshes
  (factor 0.4-1.8 per edge). An alternative is a mesh that has no such
  edges (edge-length optimisation after Lloyd); not tried.
- **Not yet run:** mesh D itself for a day (needs V4d), real data (V4c),
  land surface.

## After V4d (2026-12-07)

- **The kernel is right; the step is still too slow.** `vk_sigma_tend` equals
  NumPy to rounding and runs 4x faster on one thread, 1.9x more on two.
- **What a day on mesh D costs.** dt is 1.67 s (explicit Lamb-wave limit
  at 1.5 km), so a day is ~51,600 steps. With the C tendency the NumPy rest
  of a step is ~2 s: ~28 h per simulated day even if the tendency were
  free. Production's 3 km step is ~17-26 s.
- **Two things before mesh D can run daily:** (1) split-explicit time
  stepping: fast acoustic/Lamb substeps for pi and the pressure gradient
  inside a long advective step, as MPAS does (Skamarock et al. 2012);
  (2) the physics, edge zones and RK arithmetic in C.

## V4c and V4e (2026-12-07)

- **V4c (real data) was a server job**, finished 2026-12-08 (results below): `src/voronoi/v4c_job.sh`
  starts the Voronoi core from the exact production starting state
  (`forecast.py --dump-init`), on the 6-24 km test mesh cut to the 12 km
  grid's box, with the production land surface and Louis drag, and scores
  it pair for pair against production's dry run of the same 8 cycles.
- **V4e, split-explicit stepping, works.** Stable at 6x and 12x the
  explicit step, exact at rest, surface pressure within ~20 Pa of the
  unsplit run after 24 h. 2.6-3.3x cheaper per simulated hour (not the 3x+
  predicted at ns = 6). Mesh D at ns = 12: ~10 h per simulated day on one
  thread (projected). Next cost to remove: the NumPy column physics and wind
  reconstruction, into C.

## After V4f (2026-12-07)

- **Small steps fused into one C call per RK stage**: bit-identical to the
  per-call path, a mesh-D large step 9.5 s -> 5.25 s on one thread.
- **Mesh D for a day**, projected: ~6.3 h on one thread, ~4.4 h on two; at
  least ~2.4 h on any number of threads, because ~2 s of each large step
  (NumPy column physics, wind reconstruction, relaxation) does not use
  threads. That is the next cost to move to C.

## After V4c (2026-12-10)

- **Domain-wide, a tie.** Over all stations the Voronoi run equals the
  production 12 km: RMSE ratios 0.977-1.008 for 2 m T, 10 m u and v and
  MSLP, every 95 % cycle-bootstrap interval within 0.95-1.07. Gate (C2,
  C3) passed, with 24 km cells outside the box.
- **In the Lake Ontario box, worse (C4 failed).** 10 m wind 1.065
  [1.031, 1.094], 2 m T 1.057 [1.033, 1.086]; Voronoi better in 0 of 8
  cycles for wind. The box winds are faster (bias +1.27 -> +1.61 m/s) and
  the air warmer (+0.70 -> +0.96 K) than production's. The wind penalty is
  there from hour 1; the temperature penalty grows to 1.08 by hour 24.
- **MSLP bias nearly doubles everywhere** (-110 -> -194 Pa) while its RMSE
  ratio stays at 1.008: an offset, not weather.
- **To probe before more speed work on mesh D:** the land/water mask, z0
  and lake temperature on shoreline cells (carried from the 12 km maps);
  the mesh -> 12 km grid output step before `verify.py`, which smooths the
  6 km detail away; the surface-pressure offset.
- Record: `docs/RESEARCH_LOG.md`, 2026-12-10.

## After V4h (2026-12-15)

- **Physics in Fortran, exact.** Cell winds, drag, mixing, land surface,
  PAV, sponge, relaxation and the specified zone run in Fortran
  (`model.use_fortran(threads)`; `fphysics.py`, `fortran/`). They equal NumPy
  and production to 1e-12 or better; 24 h JW06 differs by 7e-11 m/s.
- **Cost gate failed.** Mesh D, ns = 12: 4.11 s per large step on one thread
  (V4f 5.31 s), 2.39 s on two. The C small steps (3.3 s) and tendency
  (1.7 s) are now ~90 % of a step; V4i ports them.
- **Built** with gfortran 16.2 and 11.4 in the cloud workspace; not yet
  built on the school server.

## After V4i (2026-12-15)

- **Tendency and small steps in Fortran, bit-identical to the C**
  (`fsigma.py`, `fortran/vk_tend.f90`, `fortran/vk_small.f90`;
  `use_fortran(threads, parts=("physics", "tendency", "small"))`).
- **Not faster.** With the same compiler the Fortran kernels run 1.10-1.16x
  the C's time. A mesh-D large step stays ~4-5 s on one thread here. Python
  overhead per large step is ~0.1 s, so V4j (one call per step) can save
  little; the cost is the small steps' arithmetic and memory traffic.
- **Open:** the 26-thread server timing (server down 2026-12-15); whether to
  do V4j as planned, keep the C kernels, or spend the effort on fewer passes
  per small step.

## Fortran core (design approved by the user 2026-12-15)

**User decisions.** "lets do fortran for the voronoi mesh"; scope "b in stages":
the whole Voronoi time step moves to Fortran, in stages.

**Why.** Speed enough for a daily mesh-D run, and code that maps line for line
onto MPAS (itself Fortran), the published reference this prototype is built
against. After V4f about 2 s of every large step on mesh D is NumPy that does
not use threads (column physics, wind reconstruction and projection, lateral
relaxation, step bookkeeping): a floor of ~2.4 h per simulated day on any
number of threads. Porting only the existing C kernels would not move it.

**Approaches considered.**
- A. Fortran only for the NumPy remainder; keep the C kernels. Fastest to the
  floor, but the core stays split across two compiled languages.
- **B (chosen).** The remainder first, then port the C tendency and small
  steps, then one Fortran call per large step. Python keeps mesh loading,
  setup, I/O, edge-frame reading and verification.
- C. Standalone Fortran model. Dropped: discards the Python tooling and the
  reuse of production column code and verification.

**Stages** (each with predictions written before code, as for V1-V4f):
- **V4h** Column physics, wind reconstruction/projection and lateral relaxation
  in a Fortran module. Gate: equal to the NumPy path to round-off; most of the
  ~2 s per large step removed.
- **V4i** The 3-D tendency and fused small steps ported from
  `voronoi_kernels.c`. Gate: equal to the C path bit for bit or to round-off.
- **V4j** The whole large step (RK stages, small steps, physics, relaxation)
  in one Fortran call. Gate: equal to the V4f path to round-off over 24 h;
  a mesh-D day measured at 26 and 42 threads.

**Constraints.**
- No installs on the school server: gfortran (gcc 11.5) and OpenMP are there.
  Python calls Fortran through ctypes and `bind(C)`, built at first use, as
  `cnh.py` builds the C kernels. Python 3.9, NumPy 1.24.
- The desktop has no working compiler: Fortran tests run on the server.
- Files on the school server stay under /data5/pierce/AINWP; Claude Science
  compute runs on the homelab science container, the school server over SSH.
- Runs share the server: nice 19, check load first, production first.
- Nothing here enters production; `forecast.py` imports nothing from
  `src/voronoi/`.

**Left to the builder.** Module layout under `src/voronoi/fortran/`, array
layout (Fortran column-major against NumPy's order, passed without copies),
OpenMP loop structure, how test thresholds are set in each prediction file.
The C path stays as the reference until the user retires it.

## Open questions for the user

- Mesh generation for V3 needs a general spherical Delaunay
  triangulation. SciPy on the desktop is enough; JIGSAW gives better graded
  meshes but is another install there.
- Cost. Unstructured indexing is slower than the array shifts of `CGrid`. V2
  will measure the cost per cell per step against `shallow_water.py`.
