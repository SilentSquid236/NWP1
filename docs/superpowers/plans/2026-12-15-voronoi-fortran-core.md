# Voronoi Fortran Core Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Move the whole large time step of the split-explicit Voronoi sigma core (`SplitRegionalVoronoiSigma`) from NumPy + C into Fortran/OpenMP, in three tested stages (V4h, V4i, V4j), so a mesh-D day is no longer held above ~2.4 h by single-threaded NumPy.

**Architecture:** Fortran modules under `src/voronoi/fortran/`, built into one shared library at first use by `fkernels.py` (gfortran, as `ckernels.load()` builds the C), called through ctypes via `bind(C)` entry points in `vk_api.f90`. Python keeps mesh loading, setup, lateral-data interpolation, I/O and verification. Each stage switches on with a model method (`use_fortran(threads, parts=...)`) and is checked against the path it replaces; the NumPy and C paths stay untouched as references.

**Tech Stack:** Fortran (F2008 standard) with OpenMP (gfortran from gcc 11.5), Python 3.9, NumPy 1.24, ctypes. Tests are scripts beside the module, as the rest of `src/voronoi/`.

**Spec:** `docs/VORONOI_DESIGN.md`, section "Fortran core (design approved by the user 2026-12-15)".

## Global Constraints

- No installs on the school server; gfortran and OpenMP are already there. Python 3.9, NumPy 1.24.
- Nothing in production imports `src/voronoi/`; `forecast.py`, `daily.sh`, `cam_cycle.sh` unchanged.
- Predictions for each stage written to `src/voronoi/v4X_predictions.txt` (md5 recorded) **before any code of that stage**; results in `v4X_result.txt` and `v4X_results.jsonl`; failures recorded as failures.
- Start from the current repository, not the desktop working copy alone: the V4g diagnostic work was done on the server, so `git fetch origin` and bring the working copy up to date before Task 1.
- Files on the school server stay under `/data5/pierce/AINWP`; no Claude files elsewhere there. Iteration and builds happen on the homelab science container; final gate measurements on the school server.
- Server runs: `nice -n 19`, check load and other users first, production cycles first.
- The C path (`voronoi_kernels.c`, `csigma.py`) stays as reference until the user retires it.
- Array layout: arrays are passed as NumPy stores them, C-contiguous float64 `(nz, n)`, seen by Fortran as `a(n, nz)` (index `a(i, k)`), no copies per call. Mesh index tables are converted once at setup to 1-based `int64` (pad / missing = 0).
- Agreement bounds (unless a prediction file states tighter): physics and kernels vs reference max abs difference ≤ 1e-12 relative to the field's max magnitude per call; 24 h runs within the bounds stated in each prediction file.

## Review Focus

1. **Production physics changes later.** The Fortran copies of `vertical_mixing`, `surface_drag`, `dry_convective_adjustment_pav` and the force-restore land surface must keep matching `src/dynamics`. Tests compare against the live production functions (imported, not frozen outputs), so a production change makes `test_v4h.py` fail. (Task 2, 3)
2. **Arrays in the wrong form through ctypes** (float32, a transposed or sliced view, a non-contiguous result of `u[-1:]`). Wrappers must convert or refuse, never read garbage. (Task 1)
3. **Padding and degenerate entries**: `-1` in `edgesOnCell`, `vmissing` vertices, cells where the least-squares fit is singular (`CellWinds.ok == False`), the specified zone. (Task 2, 5)
4. **Thread count changes the answer** (reductions ordered differently). Results at 1 and 4 threads must be bit-identical. (Task 2, 5, 7)
5. **Stale or missing build.** Editing a `.f90` must trigger a rebuild; a missing gfortran must raise one clear error naming it, never fall back silently. (Task 1)

---

## Stage V4h: column physics, winds and relaxation in Fortran

### Task 1: Build and load the Fortran library

**Files:**
- Create: `src/voronoi/fortran/vk_kinds.f90` (kinds `dp`, `i8`; physical constants set at runtime)
- Create: `src/voronoi/fortran/vk_api.f90` (all `bind(C)` entry points; this task: `vkf_version`, `vkf_set_threads`, `vkf_constants`)
- Create: `src/voronoi/fkernels.py`
- Create: `src/voronoi/test_fkernels.py`

**Interfaces:**
- Produces: `fkernels.load() -> ctypes.CDLL` (cached per process); `fkernels.f64(a) -> ndarray` (C-contiguous float64, converts or copies only when needed); `fkernels.idx1(a) -> ndarray` (int64, 1-based, `-1 -> 0`); `fkernels.ptr(a)`.
- Build: `gfortran -O3 -march=native -fopenmp -fPIC -shared -fno-range-check` over every `fortran/*.f90` in dependency order; output `$NWP_VK_CACHE` (default `~/.cache/nwp1_vk/`) `libvkf_<md5 of all sources + flags>.so`.
- `vkf_constants(rd, p0, kappa, g, cp)` from `constants.py`, as `vk_sigma_constants`.

- [ ] **Step 1: Write `test_fkernels.py`**: `test_build_and_version` (load, `vkf_version()` returns 1); `test_rebuild_on_edit` (copy sources to a temp dir, set `NWP_VK_SRC` to it, load, touch-edit one comment, load again: a new `.so` name); `test_missing_compiler` (`NWP_GFORTRAN=/nonexistent` → `RuntimeError` whose message contains `gfortran`); `test_f64_forms` (float32 input, transposed view and `a[-1:]` slice all come back C-contiguous float64 with equal values).
- [ ] **Step 2: Run** `python3 src/voronoi/test_fkernels.py` → fails (`ModuleNotFoundError: fkernels`).
- [ ] **Step 3: Implement** the three files above. `fkernels.load()` reads `NWP_VK_SRC` (default `src/voronoi/fortran`) and `NWP_GFORTRAN` (default `gfortran`).
- [ ] **Step 4: Run** the test on the science container → 4/4 pass. Also build once on the school server (`ssh`, in the repo copy after pull) → `vkf_version() == 1`.
- [ ] **Step 5: Sync** to the desktop working copy and git clone (nwp-sync skill: md5 check after copy, `git fetch origin` guard); the user commits and pushes.

### Task 2: Cell winds and edge projection

**Files:**
- Create: `src/voronoi/fortran/vk_winds.f90`
- Modify: `vk_api.f90` (`vkf_reconstruct`, `vkf_project`)
- Create: `src/voronoi/fphysics.py` (class `FCellWinds`)
- Create: `src/voronoi/test_v4h.py`

**Interfaces:**
- Consumes: `CellWinds` tables (`eoc`, `w_e`, `w_n`, `c0`, `c1`, `pe0`, `pn0`, `pe1`, `pn1`).
- Produces: `FCellWinds(cellwinds: CellWinds, threads: int)` with `.reconstruct(u) -> (ue, vn)` and `.project(ve, vn) -> u_e`, same shapes and meaning as `CellWinds`.

- [ ] **Step 1: Write the V4h prediction file** `v4h_predictions.txt` before any physics code: the gates of Tasks 2-5 with their numbers (below), md5 into the research log.
- [ ] **Step 2: Write tests** `test_winds_match` (V4b test mesh, random `u` (nz=40): `reconstruct` and `project` equal `CellWinds` to ≤ 1e-14 relative), `test_winds_singular_cells` (cells with `ok == False` give 0, as NumPy), `test_winds_threads` (1 vs 4 threads bit-identical).
- [ ] **Step 3: Run** → fail (`FCellWinds` missing).
- [ ] **Step 4: Implement**: OpenMP over cells for reconstruct and over edges for project; fixed summation order over a cell's edges (index order), no atomics.
- [ ] **Step 5: Run** → pass. **Sync.**

### Task 3: Drag and vertical mixing

**Files:**
- Create: `src/voronoi/fortran/vk_physics.f90` (`vk_surface_drag`, `vk_vertical_mixing`)
- Modify: `vk_api.f90` (`vkf_physics_tend`), `fphysics.py` (`FColumnPhysics`), `test_v4h.py`

**Interfaces:**
- Consumes: `FCellWinds`; levels (`sigma`, `sigma_half`, `dsigma`, `p_top`); `z0` (scalar or `(nCells,)`); `theta_surface` or None; `ri_crit`, `k_max`, `mixing_length`; `stability` in `{"cutoff", "louis"}`.
- Produces: `FColumnPhysics(model: VoronoiSigmaPhysics, threads)` with `.tendencies(u, theta, pi) -> (due, dvn, dth, ue, vn)`, same as `VoronoiSigmaPhysics.physics_tendencies`.

- [ ] **Step 1: Write tests** `test_drag_cutoff`, `test_drag_louis`, `test_mixing`, each against the imported production functions on the same columns (JW06 state at 6 h on the V4b test mesh, and the V4c real-data initial state from `forecast.py --dump-init` if present on the machine, else skipped with a printed reason): max diff ≤ 1e-12 relative. `test_physics_tend_full` against `physics_tendencies`. `test_physics_threads` (1 vs 4 identical).
- [ ] **Step 2: Run** → fail.
- [ ] **Step 3: Implement** column by column, one OpenMP loop over cells; read `turbulence.py` and `surface.py` and follow them operation for operation (same order of terms, same limiters), citing their line numbers in comments.
- [ ] **Step 4: Run** → pass. **Sync.**

### Task 4: Land surface step and dry convective adjustment

**Files:**
- Modify: `vk_physics.f90` (`vk_land_surface_step`, `vk_pav_adjust`), `vk_api.f90`, `fphysics.py` (`FColumnPhysics.adjust_columns`), `test_v4h.py`

**Interfaces:**
- Produces: `FColumnPhysics.land_surface(t_mid, dt, ...)` matching `VoronoiSigmaPhysics.step_land_surface` (ground temperature state stays in the production `ForceRestoreSurface` object's arrays, updated in place); `FColumnPhysics.adjust(u, theta, pi) -> (u_new, theta_new)` matching the convection part of `adjust`.

- [ ] **Step 1: Write tests** `test_land_surface` (one step from a V4c state at 15Z and 03Z: rate and `theta_g` vs production ≤ 1e-12 relative), `test_pav` (columns built unstable at several levels, plus a stable column unchanged: equal to `dry_convective_adjustment_pav(mix_momentum=True)` ≤ 1e-12), `test_adjust_full` (against `VoronoiSigmaPhysics.adjust`).
- [ ] **Step 2: Run** → fail.
- [ ] **Step 3: Implement**, following `land_surface.py` and `convection.py` step for step (PAV iterates to the same stopping rule).
- [ ] **Step 4: Run** → pass. **Sync.**

### Task 5: Wire V4h into the split step, and measure

**Files:**
- Modify: `src/voronoi/sigma_regional.py` (`VoronoiSigmaPhysics.use_fortran(threads, parts=("physics",))`; `slow_tendencies`, `adjust`, `step_land_surface` and the lateral relaxation call the Fortran pieces when on)
- Modify: `vk_api.f90` (`vkf_relax`: `du += rate*we*(ub-u)` and the theta, pi forms; `vkf_spec`: the specified-zone reset)
- Create: `src/voronoi/run_v4h.py`

**Interfaces:**
- Produces: `model.use_fortran(threads, parts)` where `parts ⊆ {"physics", "tendency", "small", "step"}`; Task 5 accepts only `"physics"`. Off by default.

- [ ] **Step 1: Write tests** in `test_v4h.py`: `test_v4h_step` (one large step, everything on, V4b test mesh, C tendency on both sides: Fortran physics vs NumPy physics ≤ 1e-12 relative); `test_v4h_24h` (24 h JW06, ns=6: lowest-level wind, surface pressure, theta differences within the prediction file's bound); `test_v4h_spec_zone` (specified cells and edges equal the lateral data after a step).
- [ ] **Step 2: Run** → fail.
- [ ] **Step 3: Implement** the switch; when on, `physics_tendencies`, `project`, relaxation and `_spec` go to Fortran.
- [ ] **Step 4: Run** → pass.
- [ ] **Step 5: Measure** with `run_v4h.py`: mesh D, ns=12, one and two threads on the science container, then 26 threads on the school server (nice 19, load checked). Pinned in the prediction file: one-thread large step ≤ 3.6 s (V4f: 5.25 s); time outside threaded code ≤ 0.5 s per large step.
- [ ] **Step 6: Record** (nwp-record-session skill): `v4h_result.txt`, jsonl, research log, prompt log, VORONOI_DESIGN "After V4h". **Sync.** Stop for the user's go-ahead to V4i.

## Stage V4i: tendency and small steps in Fortran

### Task 6: Port the 3-D tendency

**Files:**
- Create: `src/voronoi/fortran/vk_ops.f90` (TRiSK operators on 1-based tables), `src/voronoi/fortran/vk_tend.f90` (`vk_sigma_tend`, modes PGF=1, MASS=2, SLOW=4, all=7, as the C)
- Modify: `vk_api.f90` (`vkf_sigma_tend`)
- Create: `src/voronoi/fsigma.py` (`FSigmaTendency`, same constructor and call as `CSigmaTendency`), `src/voronoi/test_v4i.py`

**Interfaces:**
- Produces: `FSigmaTendency(model, threads)(u, theta, pi, mode=7) -> (du, dtheta, dpi)`.

- [ ] **Step 1: Write** `v4i_predictions.txt` (md5 recorded) before code.
- [ ] **Step 2: Write tests** `test_tend_modes` (each mode, `hyper_nu` stencil and off, `theta_diffusion` tref and level_mean: vs `CSigmaTendency` ≤ 1e-12 relative, PGF with "stencil" ≤ 3e-12 as V4e found for C), `test_tend_rest` (rest over the 1500 m mountain: du = 0 to ≤ 1e-11 m/s/s), `test_tend_threads`.
- [ ] **Step 3: Run** → fail.
- [ ] **Step 4: Implement**, translating `vk_sigma_tend` from `voronoi_kernels.c` routine by routine, MPAS names kept; work arrays allocated once in a module-level type, not per call.
- [ ] **Step 5: Run** → pass. **Sync.**

### Task 7: Port the fused small steps

**Files:**
- Create: `src/voronoi/fortran/vk_small.f90`
- Modify: `vk_api.f90` (`vkf_sigma_small`), `fsigma.py` (`FSigmaTendency.small`, same arguments as `CSigmaTendency.small`), `sigma_regional.py` (`use_fortran` accepts `"tendency"`, `"small"`), `test_v4i.py`

- [ ] **Step 1: Write tests** `test_small_stage` (one stage, ns=6 and 12, vs `CSigmaTendency.small` ≤ 1e-12), `test_v4i_24h` (JW06 24 h, ns=6, physics+tendency+small in Fortran vs the V4f path, within the prediction file's bound), `test_small_threads`.
- [ ] **Step 2: Run** → fail.
- [ ] **Step 3: Implement**; the specified-zone reset happens after the mass step, as V4f corrected.
- [ ] **Step 4: Run** → pass. Measure mesh-D large step at 1, 2 threads (container) and 26 (server). **Record, sync.** Stop for the user's go-ahead to V4j.

## Stage V4j: the whole large step in one call

### Task 8: Large step in Fortran

**Files:**
- Create: `src/voronoi/fortran/vk_step.f90` (`vk_large_step`: three RK stages, slow tendency, small steps, relaxation, spec, land surface, PAV, time bookkeeping; lateral data passed in as the three frames `lbc(t0)`, `lbc(t0+dt/3)`, `lbc(t0+dt/2)`, `lbc(t0+dt)` precomputed in Python)
- Modify: `vk_api.f90` (`vkf_large_step`), `fsigma.py` (`FStepper(model, threads).step()`), `sigma_regional.py` (`"step"` part: `SplitRegionalVoronoiSigma.step` calls `FStepper`), create `src/voronoi/test_v4j.py`, `src/voronoi/run_v4j.py`

- [ ] **Step 1: Write** `v4j_predictions.txt` before code, including the thread-scaling numbers predicted for 26 and 42 threads.
- [ ] **Step 2: Write tests** `test_step_one` (one large step vs V4i path ≤ 1e-12), `test_v4j_24h` (rest over mountain stays ≤ 1e-10 m/s; JW06 within bound vs V4f), `test_step_threads` (1 vs 4 identical), `test_sponge_ref` (u_ref captured at first step, as Python).
- [ ] **Step 3: Run** → fail.
- [ ] **Step 4: Implement**; state arrays updated in place in the model's NumPy buffers.
- [ ] **Step 5: Run** → pass.
- [ ] **Step 6: Measure** a full mesh-D day on the school server at 26 and 42 threads (nice 19, load checked, outside production cycle windows), plus one V4c real-data case scored against the V4f path with `v4c_score.py`.
- [ ] **Step 7: Record** (results, research log, prompt log, token ledger, VORONOI_DESIGN "After V4j"), **sync**, and ask the user whether to retire the C path.
