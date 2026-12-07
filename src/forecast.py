"""
End-to-end forecast driver: initialise from HRRR, integrate our own physics,
verify against observations, archive the result.

    python src/forecast.py --start 2026-08-01T00 --hours 24

WHICH CORE THIS RUNS

The SIGMA core, on terrain-following levels. It used to build a `Primitive3D`
on pressure levels, which was the core measured to diverge in two to three
hours from real analyses (P-14 in docs/PROBLEMS.md) -- so the only core a real
forecast could reach was the broken one, while the one that reaches 12/12 h
could only be run on idealised states. `src/dynamics/interpolate.py` closes
that gap: HRRR arrives isobaric, the model works in sigma, and the conversion
now happens on the way in.

Three things happen to the analysis before the first step, and the order was
measured rather than assumed (see docs/RESEARCH_LOG.md, 2026-09-02):

  1. interpolate on to sigma levels over the real terrain
  2. FILTER -- remove variance at wavelengths the grid cannot carry
  3. REBALANCE -- filtering u, v and theta separately reintroduces divergence

Measured on the idealised equivalent: no filter 1/12 h, filter only 11/12 h,
filter then rebalance 12/12 h.

WHAT THE FORECAST IS BUILT FROM (since 2026-09-22)

  initial conditions   OBSERVATIONS valid at the cycle time (src/analysis/,
                       written by src/ingest_obs.py as obs_analysis_f00.npz).
                       Where soundings are missing, the upper air is this
                       model's previous forecast. No HRRR.
  boundary conditions  the initial analysis, HELD FIXED for the whole run.
                       Nothing observed after the cycle time may enter, so
                       there is nothing else to relax toward. A single
                       driving frame is exactly that: BoundaryDriver returns
                       it at every time.
  verification truth   observations only, after the forecast window closes.

  --source hrrr        the old path (live_hrrr_f*.npz from ingest_hrrr.py,
                       hourly HRRR analyses at the edges) is still readable,
                       as a labelled baseline and nothing more.

The forecast in between is ours: our equations, our numerics, our errors.
"""

import argparse
import faulthandler
import os
import signal
import sys
import time
from datetime import datetime, timedelta
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import resources
RESOURCE_PLAN = resources.apply()

# See src/verify.py for why: `kill -USR1 <pid>` dumps a traceback without
# stopping the run, and needs nothing installed.
faulthandler.enable()
if hasattr(signal, "SIGUSR1"):
    faulthandler.register(signal.SIGUSR1)

import numpy as np

import config
sys.path.insert(0, str(Path(__file__).resolve().parent / "dynamics"))
sys.path.insert(0, str(Path(__file__).resolve().parent / "verification"))

from grid import CGrid
from vertical import PressureLevels, theta_from_T, T_from_theta
from sigma import SigmaLevels
from primitive_sigma import PrimitiveSigma
from backend import xp_of, to_numpy
from interpolate import pressure_to_sigma, surface_pressure_from_heights
from initialization import filter_initial_state
from boundaries import DaviesRelaxation, BoundaryDriver
from subgrid import StochasticPerturbation, balance_initial_state
from convection import dry_convective_adjustment, unstable_fraction


# ---------------------------------------------------------------------------
# HRRR state -> model state
# ---------------------------------------------------------------------------

FEATURE_KEYS = ("features", "hrrr_features")


def load_state(path):
    """
    Load one ingested field set (.npz): an observation analysis written by
    src/ingest_obs.py (key "features") or an HRRR frame (key "hrrr_features").
    """
    z = np.load(path, allow_pickle=False)
    key = next((k for k in FEATURE_KEYS if k in z.files), None)
    if key is None:
        raise KeyError(f"{path} has none of {FEATURE_KEYS}; it has {z.files}")
    return z[key], {k: z[k] for k in z.files if k not in FEATURE_KEYS}


def driving_frames(run_dir, edge_frames=None):
    """
    The frames for a run, observation analysis first.

    An observation run has ONE frame, obs_analysis_f00.npz, and so frozen
    boundaries; an HRRR run has live_hrrr_f00..fNN. A directory holding both
    is refused -- which source drove a forecast must never be a guess.

    edge_frames (--edge-frames, prompt 266, test GE): a directory of
    gfs_edge_f01..fNN.npz from tools/gfs_edges.py. The initial state is still
    the observation analysis; these frames drive only the edge relaxation from
    hour 1 on. They are read only when asked for, never found by globbing the
    run dir, so the dry run that becomes the next first guess cannot pick them up.
    """
    run_dir = Path(run_dir)
    key = lambda q: int(q.stem.split("_f")[-1])
    obs = sorted(run_dir.glob("obs_analysis_f*.npz"), key=key)
    hrrr = sorted(run_dir.glob("live_hrrr_f*.npz"), key=key)
    if obs and hrrr:
        raise SystemExit(f"{run_dir} holds both observation and HRRR frames; "
                         f"refusing to guess which drives the run")
    if edge_frames:
        gfs = sorted(Path(edge_frames).glob("gfs_edge_f*.npz"), key=key)
        if not obs or hrrr:
            raise SystemExit(f"--edge-frames needs obs_analysis_f00.npz in {run_dir} and no HRRR frames")
        if not gfs or [key(q) for q in gfs] != list(range(1, len(gfs) + 1)):
            raise SystemExit(f"--edge-frames {edge_frames}: need gfs_edge_f01..fNN unbroken")
        return obs[:1] + gfs, f"observations (initial state) + GFS edges from {edge_frames}"
    return (obs, "observations") if obs else (hrrr, "hrrr")


def hrrr_channels(fields, channels=None):
    """Pull the named channels out of an ingested [C, L, Y, X] array."""
    channels = list(channels or config.CHANNELS)
    idx = {c: i for i, c in enumerate(channels)}
    for need in ("TMP", "UGRD", "VGRD", "HGT"):
        if need not in idx:
            raise KeyError(
                f"channel {need} missing from {channels}. HGT is required: "
                f"the sigma conversion locates the surface by finding the "
                f"pressure at which the analysis height equals the terrain.")
    return (fields[idx["TMP"]].astype(float),
            fields[idx["UGRD"]].astype(float),
            fields[idx["VGRD"]].astype(float),
            fields[idx["HGT"]].astype(float))


def hrrr_to_sigma_state(fields, lev, terrain, p_surface=None, channels=None):
    """
    Convert an ingested HRRR field set to a sigma-coordinate model state.

    Returns (pi, u, v, theta). Temperature becomes potential temperature on
    the way in: theta is the model's variable and is conserved by dry
    adiabatic motion, so interpolating it does not invent heating the way
    interpolating T through a deep layer does.
    """
    T, u, v, z = hrrr_channels(fields, channels)
    p_pa = np.asarray(config.PRESSURE_LEVELS, dtype=float) * 100.0
    return pressure_to_sigma(u, v, T, z, p_pa, terrain, lev,
                             p_surface=p_surface)


def load_terrain(run_dir, shape):
    """
    Terrain and, if present, surface pressure for the run.

    Refuses to substitute flat ground. A forecast over a flat Northeast is not
    a degraded forecast, it is a different experiment, and silently running it
    is how a result gets misread later.
    """
    path = Path(run_dir) / "terrain.npz"
    if not path.exists():
        raise SystemExit(
            f"No terrain.npz in {run_dir}.\n"
            f"The sigma core is a terrain-following model; running it over "
            f"flat ground in this domain would not be a meaningful forecast.\n"
            f"Re-run: python src/ingest_hrrr.py --start ... "
            f"(it fetches terrain once per run).")
    z = np.load(path, allow_pickle=False)
    terrain = z["terrain"].astype(float)
    p_sfc = z["p_surface"].astype(float) if "p_surface" in z.files else None
    if terrain.shape != shape:
        raise SystemExit(
            f"terrain.npz is {terrain.shape} but the fields are {shape}. "
            f"They were ingested with different --stride settings.")
    return terrain, p_sfc


def build_grid(fields, levels, domain=None):
    """
    Construct the model grid to match the ingested field dimensions.

    Grid spacing is derived from the domain extent and array shape rather than
    assumed, so a change to the subset bounds cannot silently desynchronise
    the dynamics from the data.
    """
    domain = domain or config.DOMAIN
    _, _, ny, nx = fields.shape

    lat0 = 0.5 * (domain["lat_min"] + domain["lat_max"])
    dy = (domain["lat_max"] - domain["lat_min"]) * 111_132.0 / ny
    dx = (domain["lon_max"] - domain["lon_min"]) * 111_320.0 * \
        np.cos(np.radians(lat0)) / nx

    # Beta-plane centred on the domain.
    omega = 7.2921e-5
    f0 = 2 * omega * np.sin(np.radians(lat0))
    beta = 2 * omega * np.cos(np.radians(lat0)) / 6_371_000.0

    return CGrid(nx, ny, dx, dy, f0=f0, beta=beta, edge_mode="replicate")


FRAME_MAX_SWEEPS = 1000   # a one-off per frame, so run to convergence


def stabilise_frame(theta, u, v, pi, lev, columns=None):
    """
    Remove static instability from a boundary frame, once (P-63).

    Uses the same mass-weighted adjustment the model applies after every
    step, but run to convergence. Returns (theta, u, v, info); a frame that is
    already stable comes back unchanged. Raises if it does not converge,
    because an edge that stays unstable would bring P-63 straight back.

    columns (CAM stage S5d): a 2-D boolean mask of the columns that matter
    -- the relaxation zone. The adjustment is column by column, so only those
    columns are adjusted; the others are returned as they were. At 3 km a
    whole-frame adjustment took 16 s per hourly frame.
    """
    if columns is not None:
        cols = np.flatnonzero(np.asarray(columns).ravel())
        nz = theta.shape[0]
        sub = lambda a: np.ascontiguousarray(a.reshape(a.shape[0], -1)[:, cols])[:, None, :]
        th_s, u_s, v_s = sub(theta), sub(u), sub(v)
        pi_s = np.ascontiguousarray(np.asarray(pi).ravel()[cols])[None, :]
        th_s, u_s, v_s, info = stabilise_frame(th_s, u_s, v_s, pi_s, lev)
        out = []
        for full, part in ((theta, th_s), (u, u_s), (v, v_s)):
            a = np.array(full, copy=True)
            a.reshape(nz, -1)[:, cols] = part[:, 0, :]
            out.append(a)
        return out[0], out[1], out[2], info
    info = {"unstable_before": unstable_fraction(theta), "sweeps": 0,
            "unstable_after": 0.0}
    if info["unstable_before"] == 0:
        return theta, u, v, info
    theta, u, v, info = dry_convective_adjustment(
        theta, u, v, pi, lev, max_sweeps=FRAME_MAX_SWEEPS)
    if info["unstable_after"] > 0:
        raise RuntimeError(f"boundary frame still {info['unstable_after']:.2e} "
                           f"unstable after {info['sweeps']} sweeps")
    return theta, u, v, info

def balanced_winds(fields, grid, terrain, channels=None, smooth_km=50.0,
                   agl_low=500.0, agl_high=1500.0, info=None, mask_ground=True, weight=1.0):
    """
    Replace the analysed winds above the boundary layer by the geostrophic
    wind of the analysed heights, on the pressure levels, before the sigma
    conversion (P-76, edge test E2).

        u_g = -(g / f) dZ/dy,   v_g = (g / f) dZ/dx

    with f the model's own (beta-plane) Coriolis parameter at the cell centres
    and Z smoothed by a Gaussian of `smooth_km` first (the gradient of a
    gap-filled height field is noisy at the grid scale). Below `agl_low` m
    above the terrain the analysed (observed) winds are kept, above
    `agl_high` m the geostrophic wind is used, linear in height between.

    WHY. The analysis builds heights from sea-level pressure (dense ASOS) and
    winds mostly from sparse soundings; the two do not balance. At this domain
    size the pressure adjusts to the wind within the first hour (test E1, the
    edge diagnostic: the interior loses half its pressure contrast while the
    relaxed edges keep it). A wind in balance with the heights keeps the
    pressure pattern instead.
    """
    from scipy.ndimage import gaussian_filter
    channels = list(channels or config.CHANNELS)
    ci = {c: i for i, c in enumerate(channels)}
    out = np.array(fields, dtype=float, copy=True)
    Z = out[ci["HGT"]]
    u, v = out[ci["UGRD"]], out[ci["VGRD"]]
    sig = (smooth_km * 1e3 / grid.dy, smooth_km * 1e3 / grid.dx)
    f = np.asarray(grid.f_h, dtype=float)
    G0_ = 9.80665
    ter = np.asarray(terrain, dtype=float)
    ratio = []
    means = []
    for k in range(Z.shape[0]):
        agl = Z[k] - ter
        if mask_ground:
            # E3: smooth only heights above the ground (normalised convolution).
            # Below the terrain the pressure-level heights are extrapolated, and
            # smoothing them into the neighbouring columns gave spurious winds
            # around the mountains (E2: v bias -1.5 m/s at mountain stations).
            m = (agl > 0.0).astype(float)
            num = gaussian_filter(np.where(agl > 0.0, Z[k], 0.0), sig, mode="nearest")
            den = gaussian_filter(m, sig, mode="nearest")
            Zs = np.where(den > 1e-3, num / np.maximum(den, 1e-3), Z[k])
        else:
            Zs = gaussian_filter(Z[k], sig, mode="nearest")
        dzdy, dzdx = np.gradient(Zs, grid.dy, grid.dx)
        ug, vg = -G0_ / f * dzdy, G0_ / f * dzdx
        w = weight * np.clip((agl - agl_low) / (agl_high - agl_low), 0.0, 1.0)   # 1 = geostrophic
        above = agl > agl_high
        if above.any():
            sa = np.hypot(u[k], v[k])[above].mean()
            sg = np.hypot(ug, vg)[above].mean()
            ratio.append((k, float(sa), float(sg)))
            means.append((k, float(u[k][above].mean()), float(v[k][above].mean()),
                          float(ug[above].mean()), float(vg[above].mean())))
        u[k] = (1.0 - w) * u[k] + w * ug
        v[k] = (1.0 - w) * v[k] + w * vg
    if info is not None:
        info["speed_analysis_vs_geostrophic"] = ratio
        info["mean_uv_analysis_vs_geostrophic"] = means
    return out


def rh_on_sigma(fields, lev, pi, channels=None):
    """The analysis RH channel (%) on the model's sigma levels (CAM stage S7):
    linear in ln p, held beyond the end levels."""
    from interpolate import interp_log_p
    channels = list(channels or config.CHANNELS)
    if "RH" not in channels:
        raise SystemExit(f"--moist needs an RH channel; the frames have {channels}")
    rh = np.asarray(fields[channels.index("RH")], dtype=float)
    p_pa = np.asarray(config.PRESSURE_LEVELS, dtype=float) * 100.0
    return np.clip(interp_log_p(rh, p_pa, lev.pressure(pi), extrapolate="hold"), 0.0, 100.0)


def qv_from_rh_sigma(rh, theta, pi, lev):
    """Vapour mixing ratio on sigma levels from RH (%) and theta (S7)."""
    from moisture import qv_from_rh
    from sigma import P0, KAPPA
    p = lev.pressure(pi)
    return qv_from_rh(rh, theta * (p / P0) ** KAPPA, p)


def state_to_boundary(u, v, theta, pi=None):
    """Package a model state as boundary-driver input."""
    out = {"u": u, "v": v, "theta": theta}
    if pi is not None:
        out["pi"] = pi
    return out


# ---------------------------------------------------------------------------
# Boundary relaxation for the 3D core
# ---------------------------------------------------------------------------

class Relaxation3D:
    """
    Davies (1976) relaxation applied to a 3D state.

    The 2D weight field is reused at every level: the lateral boundary is a
    vertical wall, so the taper depends only on horizontal distance from the
    edge.
    """

    PI_MODES = ("full", "mean", "none")

    def __init__(self, grid, width=10, alpha_max=1.0, profile="cosine", pi_mode="full",
                 thermo_width=None, thermo_sigma=None, sigma=None):
        self.inner = DaviesRelaxation(grid, width, alpha_max, profile)
        self.alpha = self.inner.alpha[None, :, :]
        self.alpha2d = self.alpha[0]          # one array, so torch caches it once
        self.width = width
        # P-79 / E6: theta and q may be relaxed over a narrower zone than
        # u, v and pi. None = the same zone (the behaviour before 2026-10-10).
        self.thermo_width = thermo_width
        if thermo_width is not None:
            if thermo_width > width:
                raise ValueError("the thermodynamic zone must not be wider than the dynamic one")
            narrow = DaviesRelaxation(grid, thermo_width, alpha_max, profile).alpha[None, :, :]
            self.alpha2d_thermo = narrow[0]
            self.thermo_levels = None
            if thermo_sigma is not None:
                # P-79 / E6c: the narrow zone only near the ground. Above sigma
                # top theta and q are relaxed with the full (wide) weights,
                # below sigma bottom with the narrow ones, linear in between.
                # thermo_levels[k] is the narrow share at level k.
                top, bot = thermo_sigma
                s = np.asarray(sigma, dtype=float)
                self.thermo_levels = np.clip((s - top) / (bot - top), 0.0, 1.0)
                w = self.thermo_levels[:, None, None]
                self.alpha_thermo = (1.0 - w) * self.alpha + w * narrow
            else:
                self.alpha_thermo = narrow
        else:
            self.alpha_thermo = self.alpha
            self.alpha2d_thermo = None
            self.thermo_levels = None
        # SURFACE PRESSURE AT THE EDGES (P-76). "full" relaxes pi toward the
        # frame point by point (the behaviour to 2026-10-07). "mean" relaxes
        # only the zone's weighted mean of pi toward the frame's, so the edge
        # pressure PATTERN is free to follow the interior while the mass in
        # the zone is held. "none" leaves pi free at the edges (winds, theta
        # and q are still relaxed).
        if pi_mode not in self.PI_MODES:
            raise ValueError(f"pi_mode must be one of {self.PI_MODES}, not {pi_mode!r}")
        self.pi_mode = pi_mode

    def pi_target(self, pi_model, pi_frame):
        """The pi the zone is relaxed toward, for the chosen pi_mode (None:
        do not relax pi)."""
        if self.pi_mode == "none":
            return None
        if self.pi_mode == "full":
            return pi_frame
        a = np.asarray(to_numpy(self.alpha2d), dtype=float)
        d = float((a * (np.asarray(to_numpy(pi_frame), float) - np.asarray(to_numpy(pi_model), float))).sum()
                  / a.sum())
        return pi_model + d

    def apply(self, model, ext):
        # Backend-neutral: for torch the weights and the driving state are
        # converted (and cached) so a NumPy array never meets a tensor.
        xp = xp_of(model.u)
        a = xp.asarray(self.alpha)
        if "u" in ext:
            model.u += a * (xp.asarray(ext["u"]) - model.u)
        if "v" in ext:
            model.v += a * (xp.asarray(ext["v"]) - model.v)
        if "theta" in ext:
            at = xp.asarray(self.alpha_thermo)
            model.theta += at * (xp.asarray(ext["theta"]) - model.theta)
        # Surface pressure is PROGNOSTIC in the sigma core, so it has to be
        # relaxed at the edges too. Leaving it free while relaxing the wind
        # drives the boundary column toward a mass field the incoming flow
        # does not support.
        if "pi" in ext:
            tgt = self.pi_target(model.pi, xp.asarray(ext["pi"]))
            if tgt is not None:
                model.pi += xp.asarray(self.alpha2d) * (tgt - model.pi)

    @property
    def interior_fraction(self):
        return self.inner.interior_fraction


Z0_LAND_DEFAULT = 1.0     # m, land roughness since 2026-10-03 (test AM)
Z0_SEA_DEFAULT = 0.0002   # m, water roughness since 2026-10-03 (test AM)

U_CEILING = 150.0     # m/s -- the range limit on observed wind; beyond it
                      # the state is not weather and the run is over (P-52)


def _land_mask(terrain):
    """Land = raw ETOPO terrain above 0 m; falls back to the run terrain."""
    # LAND FROM THE UNSMOOTHED TERRAIN (P-65). The run's terrain.npz is
    # slope-limited, and the smoothing spreads land heights out over the
    # sea: 15.5 % of it is exactly 0 m against 31.9 % of the raw ETOPO grid
    # (ocean clipped to 0). "terrain > 0" on it called half the ocean land.
    raw = Path(config.DATA_ROOT) / "static" / f"terrain_etopo_{terrain.shape[0]}x{terrain.shape[1]}.npz"
    if raw.exists():
        return np.load(raw)["terrain"] > 0.0, raw.name
    land_src = "the smoothed run terrain (no raw ETOPO file; coastal sea counted as land)"
    print(f"  WARNING: {raw} not found; land mask from {land_src}")
    return terrain > 0.0, land_src


def run_forecast(model, driver, relax, duration, dt=None, output_every=None,
                 progress=True, deadline_s=None, info=None, snapshot_dtype=None):
    """
    Integrate with boundary relaxation, collecting output states.

    Returns a list of (valid_seconds, u, v, theta, pi) snapshots.

    Two ways to stop early, both recorded in `info["stopped"]`:

      deadline  wall clock since the call exceeded `deadline_s`. The hours
                already reached are kept, so a cut-short run can still be
                archived and verified (the 1.5 h budget, prompt 98).
      diverged  checked at the progress cadence, not only on the hour: a
                non-finite value or |u| > U_CEILING. P-52 was a run that kept
                refining a meaningless state for a quarter of an hour; with a
                fixed dt it would not slow down, but it would still spend the
                rest of its budget on nothing.
    """
    info = {} if info is None else info
    info["stopped"] = "completed"
    dt = dt or model.max_dt()
    interval = output_every or duration

    # OUTPUT TIMES ON THE HOUR (P-64). When the output interval divides the
    # run, take a whole number of (slightly shorter) steps per interval, so
    # every snapshot falls exactly on its target. Before this the 6 h
    # snapshot sat 7.8 s past 6 h (one step's overshoot), the next cycle's
    # ingest asks for 6 h to within 3.6 s, and so no cycle ever used the
    # previous forecast as its first guess.
    n_out = duration / interval
    if round(n_out) >= 1 and abs(n_out - round(n_out)) < 1e-9:
        per_out = int(np.ceil(interval / dt - 1e-9))
        n_steps = per_out * int(round(n_out))
    else:
        n_steps = int(np.ceil(duration / dt))
    dt = duration / n_steps

    # Emit on TARGET TIMES, not on a step count. Deriving a stride as
    # int(interval / dt) truncates, so snapshots drift steadily earlier than
    # requested -- an hourly output at dt=771 s would land at 0.86 h, 1.71 h,
    # 2.57 h. Crossing a target time is exact regardless of dt.
    targets = list(np.arange(interval, duration + 1e-9, interval))
    if not targets or targets[-1] < duration - 1e-9:
        targets.append(duration)

    snapshots = []
    next_i = 0

    # PROGRESS EVERY FEW SECONDS, NOT EVERY FORECAST HOUR.
    #
    # At dt ~ 15 s a forecast hour is 240 steps and several minutes of wall
    # clock. Printing only on the hour means minutes of silence, which is
    # indistinguishable from a hang -- and that is exactly how the first real
    # run was reported. The ETA is what turns "it is stuck" into "it has 40
    # minutes to go".
    t_start = time.time()
    every_n = max(1, n_steps // 200)
    xp = xp_of(model.u)
    torch_run = xp.name == "torch"

    if getattr(model, "water_budget", False) and getattr(model, "moist", False):
        model.water0 = model._water_total()          # P-81 water budget (NWP_WATER_BUDGET=1)
    for k in range(n_steps):
        model.step(dt)
        if hasattr(model, "relax_with_driver"):
            model.relax_with_driver(relax, driver, model.time)
        elif hasattr(model, "relax_with"):
            model.relax_with(relax, driver.at(model.time))
        else:
            relax.apply(model, driver.at(model.time))

        if k % every_n == 0:
            # Both components: the P-56 runaways are in v first, and a guard
            # on u alone let one reach 91 m/s unreported (P-57).
            if torch_run:
                finite = bool(xp.isfinite(model.u).all()) and bool(xp.isfinite(model.v).all())
                umax = float(max(xp.abs(model.u).max(), xp.abs(model.v).max())) \
                    if finite else float("inf")
            else:
                umax = float(max(np.nanmax(np.abs(model.u)),
                                 np.nanmax(np.abs(model.v))))
                finite = np.isfinite(model.u).all() and np.isfinite(model.v).all()
            if not finite or umax > U_CEILING:
                print(f"\n  DIVERGED at t+{model.time/3600:.2f} h "
                      f"(max|u,v| {umax:.0f} m/s) -- stopping", flush=True)
                info["stopped"] = f"diverged at {model.time/3600:.2f} h"
                break
            if deadline_s is not None and time.time() - t_start > deadline_s:
                print(f"\n  DEADLINE reached at t+{model.time/3600:.2f} h "
                      f"after {(time.time()-t_start)/60:.1f} min -- stopping",
                      flush=True)
                info["stopped"] = f"deadline at {model.time/3600:.2f} h"
                break

        if progress and k and k % every_n == 0:
            el = time.time() - t_start
            rate = (k + 1) / el
            eta = (n_steps - k - 1) / rate
            print(f"    step {k+1}/{n_steps}  "
                  f"t+{model.time/3600:4.2f} h  "
                  f"{rate:.1f} steps/s  "
                  f"elapsed {el/60:.1f} min  ETA {eta/60:.1f} min",
                  end="\r", flush=True)

        # The LAST step always writes the final target. model.time is a sum of
        # n_steps floats and can end a few ns short of `duration`, so a 1e-9 s
        # tolerance never fired there: every run lost its last snapshot (24 h
        # runs ended at 23.75 h; found 2026-09-26 in the test X verification).
        #
        # Half a step of tolerance: with the step count above, a target is a
        # whole number of steps away and model.time reaches it to round-off
        # (P-64). The snapshot is then stamped with the target itself.
        if next_i < len(targets) and (model.time >= targets[next_i] - 0.5 * dt
                                      or k == n_steps - 1):
            target = targets[next_i]
            next_i += 1
            snap = [to_numpy(a) if torch_run else a.copy()
                    for a in (model.u, model.v, model.theta, model.pi)]
            if snapshot_dtype is not None:
                # S5e: kept at the output precision (float32 for the 3 km
                # run), so the 24 snapshots take half the memory. The file
                # is the same: _write_forecast casts to this dtype anyway.
                snap = [np.asarray(a, dtype=snapshot_dtype) for a in snap]
            stamp = target if abs(model.time - target) < 1e-6 * dt else model.time
            snapshots.append((stamp, *snap))
            if getattr(model, "land_surface", None) is not None:
                info.setdefault("tg", []).append(np.array(model.land_surface.Tg, copy=True))
            if getattr(model, "moist", False):
                # S7: mixing ratios and accumulated rain at the output times
                info.setdefault("q", []).append(
                    np.asarray(model.q(), dtype=snapshot_dtype or np.float64))
                info.setdefault("rain", []).append(np.array(model.rain, dtype=np.float32))
            if progress:
                print(" " * 96, end="\r")      # clear the progress line
                su, sv, sth, spi = snap
                ps = model.lev.p_top + spi
                print(f"  +{model.time/3600:5.1f} h  "
                      f"max|u| {np.abs(su).max():6.1f} m/s  "
                      f"max|v| {np.abs(sv).max():6.1f}  "
                      f"theta {sth.min():.1f}-{sth.max():.1f} K  "
                      f"p_s {ps.min()/100:.0f}-{ps.max()/100:.0f} hPa  "
                      f"max|sigma_dot| {float(xp.abs(model.sigma_dot()).max()):.2e}"
                      + (f"  max qc {float(info['q'][-1][1].max()) * 1e3:.2f} g/kg"
                         f"  rain max {float(model.rain.max()):.1f} mm"
                         if getattr(model, "moist", False) else ""))
            if progress and getattr(model, "water_budget", False) and getattr(model, "water0", None) is not None:
                # domain-mean mm: change of water in the air = edge relaxation
                # - rain + hole filling + residual (outer-edge flux + numerics)
                ncol = float(np.asarray(model.rain).size)
                dW = (model._water_total() - model.water0) / ncol
                rel, rn, fil = model.water_relax / ncol, float(np.sum(model.rain)) / ncol, model.q_lost / ncol
                print(f"           water (domain-mean mm): change {dW:+.3f}  edge relaxation {rel:+.3f}  "
                      f"rain {-rn:+.3f}  hole filling {fil:+.3f}  residual {dW - rel + rn - fil:+.3f}")
            if not (np.isfinite(snap[0]).all() and np.isfinite(snap[1]).all()):
                print("  FORECAST DIVERGED -- stopping")
                info["stopped"] = f"diverged at {model.time/3600:.2f} h"
                break

    info["wall_s"] = time.time() - t_start
    return snapshots


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main():
    # Bind memory to the NUMA node of a pinned run before any large array or
    # thread pool exists (RESEARCH_LOG 2026-10-11: a run pinned to node 1 had
    # most of its memory on node 0 and ran 1.4-1.7x slower). No numerical effect.
    try:
        from numa_bind import bind_to_cpu_nodes
        print("  " + bind_to_cpu_nodes(), flush=True)
    except Exception as e:  # never let placement stop a forecast
        print(f"  numa bind     : skipped ({e})", flush=True)
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--run-dir", required=True,
                   help="Directory of ingested live_hrrr_f*.npz files")
    p.add_argument("--hours", type=int, default=12)
    p.add_argument("--output-every", type=float, default=1.0,
                   help="Snapshot interval in hours")
    # DEFAULTS CHANGED 2026-09-26 (P-56 tests P and W, P-60 tests V and W):
    # width 15, alpha 0.1 and divergence damping C = 0.0064. Both real cases
    # (06Z 2026-09-23 calm, 12Z 2026-09-25 jet) then run 24 h clean. The old
    # behaviour is --relax-width 10 --relax-alpha 1 --div-damp 0.
    p.add_argument("--relax-width", type=int, default=15)
    p.add_argument("--relax-width-km", type=float, default=None,
                   help="relaxation zone width in km (overrides --relax-width: cells = "
                        "round(km / dx)). 180 km is the 12 km default of 15 cells (P-79, test E6)")
    p.add_argument("--relax-thermo-width-km", type=float, default=None,
                   help="relax theta and q over this narrower zone (km); u, v and pi keep the "
                        "full width. Default: the same zone (P-79, test E6b)")
    p.add_argument("--relax-thermo-sigma", default=None,
                   help="TOP,BOTTOM (sigma): with --relax-thermo-width-km, use the narrow theta/q "
                        "zone only below BOTTOM and the full zone above TOP, linear between "
                        "(P-79, test E6c; e.g. 0.80,0.90)")
    p.add_argument("--relax-dt-ref", type=float, default=None,
                   help="NH core: the step (s) the Davies weights refer to, so the edge "
                        "e-folding time is the same on every grid. Default: the hydrostatic "
                        "CFL step (17.1 s at 12 km, ~4 s at 3 km). 17.1 at 3 km gives the "
                        "12 km time scale (P-79, test E6)")
    p.add_argument("--relax-pi", choices=Relaxation3D.PI_MODES, default="full",
                   help="edge relaxation of surface pressure (P-76): full = point by point "
                        "(default, the behaviour to 2026-10-07), mean = only the zone mean, "
                        "none = free")
    p.add_argument("--backend", choices=("numpy", "torch"), default="numpy",
                   help="array backend for the core: numpy (one core) or "
                        "torch (multi-threaded CPU, same float64 physics)")
    p.add_argument("--threads", type=int, default=8,
                   help="torch threads (the Xeon's measured sweet spot is ~8)")
    p.add_argument("--relax-alpha", type=float, default=0.1,
                   help="Relaxation weight per step at the outer edge "
                        "(the cosine ramp scales from it); 0 < alpha <= 1")
    p.add_argument("--dt-factor", type=float, default=1.0,
                   help="Multiply the CFL timestep (P-60 test T; must be in (0, 1])")
    p.add_argument("--hyper-factor", type=float, default=1.0,
                   help="Multiply the recommended hyperdiffusion coefficient "
                        "(P-60 test T)")
    p.add_argument("--theta-diffusion", choices=("tref", "level_mean"), default=None,
                   help="What the del^4 diffusion of theta acts on in the sigma core "
                        "(P-90, test P90): theta minus theta_ref(p) (tref), or theta "
                        "minus its mean on each sigma surface (level_mean, the model "
                        "before 2026-12). Default: tref, the core default since 2026-12-06")
    p.add_argument("--div-damp", type=float, default=0.0064,
                   help="Divergence damping, as C in nu = C dx dy / dt "
                        "(Skamarock and Klemp 1992); 0 is off (P-60 tests V, W)")
    p.add_argument("--ri-crit", type=float, default=None,
                   help="Richardson number below which vertical mixing acts "
                        "(default: turbulence.RI_CRIT, 0.25; P-60 test S)")
    p.add_argument("--no-mixing", action="store_true",
                   help="Turn off turbulent vertical mixing (diagnosis only)")
    p.add_argument("--core", choices=("hydrostatic", "nh"), default="hydrostatic",
                   help="Dynamical core: the hydrostatic sigma model (default) or the "
                        "non-hydrostatic mass-coordinate core (nh3d.py; CAM stage S2; NumPy only)")
    p.add_argument("--nh-backend", choices=("numpy", "c"), default="numpy",
                   help="With --core nh: NumPy (the reference) or compiled C kernels with "
                        "OpenMP (nh3d_kernels.c, built with gcc at first use; CAM stage S4). "
                        "--threads sets the OpenMP thread count")
    p.add_argument("--nh-physics", choices=("stage", "step"), default="stage",
                   help="With --core nh: evaluate the physics in every RK stage (default) or "
                        "once per step, held over the stages (CAM stage S5)")
    p.add_argument("--edge-frames", default=None,
                   help="directory of gfs_edge_f01..fNN.npz (tools/gfs_edges.py): GFS drives the "
                        "edge relaxation from hour 1; the initial state stays the observation "
                        "analysis (prompt 266, test GE). Default: edges held at the analysis")
    p.add_argument("--boundary-forecast", default=None,
                   help="Nest: lateral boundaries from this coarser forecast.npz of the "
                        "same domain and cycle, interpolated to this grid every hour "
                        "(nest.py; CAM stage S5). Default: the analysis held fixed")
    p.add_argument("--advection", choices=("centred2", "upwind3"), default="upwind3",
                   help="Horizontal advection: third-order upwind-biased (default since "
                        "2026-10-03; Wicker and Skamarock 2002; P-67 tests AL, AN) or "
                        "second-order centred (the old default)")
    p.add_argument("--land-surface", dest="land_surface", action="store_true", default=None,
                   help="Force-restore ground temperature with a surface energy "
                        "budget (land_surface.py; P-59, tests AK, AM, AN). ON by default "
                        "since 2026-10-03 for the hydrostatic core and since CAM "
                        "stage S6 (2026-10-05) for --core nh; off with --surface-heating")
    p.add_argument("--no-land-surface", dest="land_surface", action="store_false",
                   help="Turn the land surface off (the pre-2026-10-03 configuration)")
    p.add_argument("--z0", type=float, default=None,
                   help="One roughness length everywhere, m (test AJ). Without it the "
                        "default since 2026-10-03 is a land/sea map: --z0-land 1.0, "
                        "--z0-sea 0.0002 (test AM). --z0 0.1 is the old default")
    p.add_argument("--z0-land", type=float, default=None,
                   help="Roughness over land, m (default 1.0 unless --z0 is given; "
                        "land from the raw ETOPO mask)")
    p.add_argument("--z0-sea", type=float, default=None,
                   help="Roughness over water, m (default 0.0002 unless --z0 is given)")
    p.add_argument("--no-drag", action="store_true",
                   help="Turn off surface drag (diagnosis only; test AJ)")
    p.add_argument("--sponge-levels", type=int, default=None,
                   help="Levels below the lid in the wind sponge (P-60 test R); "
                        "default 5 at 20 levels (the measured choice), scaled with "
                        "--levels to keep the same depth in sigma")
    p.add_argument("--sponge-ref-tau-h", type=float, default=None,
                   help="Let the sponge reference follow the wind with this time "
                        "constant (h) instead of holding the initial state (test J2, "
                        "P-82/P-49). Default: frozen, as before")
    p.add_argument("--radiative-top", action="store_true",
                   help="Radiative upper boundary (src/dynamics/radiation.py, P-49/P-50; "
                        "test J2). NumPy backend only. Default off")
    p.add_argument("--levels", type=int, default=None,
                   help="Number of sigma levels (default: the analysis's pressure-level "
                        "count, 20). CAM stage S5 uses 40")
    p.add_argument("--sigma-stretch", type=float, default=1.4,
                   help="exponent of the sigma level placement (default 1.4; EQUATIONS 1.2)")
    p.add_argument("--sigma-form", choices=("power", "surface"), default="power",
                   help="power (default): sigma_h = (h/N)^s, layers thinnest at the lid and "
                        "thickest at the ground; surface: sigma_h = 1 - (1 - h/N)^s, thinnest at "
                        "the ground (P-84, test L1)")
    p.add_argument("--stochastic", action="store_true",
                   help="Enable SPPT-style tendency perturbations (Buizza et al. 1999)")
    p.add_argument("--seed", type=int, default=None)
    # DEFAULTS CHANGED 2026-10-10 (P-76, test E4): mirror + exact. The periodic
    # FFTs put about 20 hPa/h of mass convergence and a temperature ringing into
    # the outer cells, which the frames re-imposed every step (the edge ring).
    # The old behaviour is --init-filter periodic --init-balance hybrid.
    p.add_argument("--init-filter", choices=("periodic", "mirror"), default="mirror",
                   help="lowpass of the initial state and frames: mirror = FFT of the even "
                        "reflection, no wrap-around ringing at the edges (default since "
                        "2026-10-10, P-76 test E4); periodic = plain FFT (the behaviour before)")
    p.add_argument("--init-balance", choices=("hybrid", "exact", "exact-sym", "exact-free"), default="exact",
                   help="divergence removal of the initial state and frames: exact-free = "
                        "minimum-norm bounded solve, no boundary face held fixed (test J4, P-83); exact-sym = "
                        "exact, after taking each level's net divergence evenly from all four "
                        "edges (test J3, P-83); exact = sparse "
                        "solve on the bounded grid, zero divergence in every cell (default since "
                        "2026-10-10, P-76 test E4); hybrid = periodic FFT plus 60 polish passes "
                        "(the behaviour before)")
    p.add_argument("--no-balance", action="store_true",
                   help="Skip initial divergence removal. The forecast will "
                        "almost certainly blow up; useful only for showing "
                        "why the balancing step exists.")
    p.add_argument("--conv-scheme", choices=("sweep", "pav"), default="pav",
                   help="Convective adjustment: pav (pool-adjacent-violators, "
                        "exact in one pass; the default since test AC, P-63) "
                        "or sweep (segment mixing, cap 20; the old model)")
    p.add_argument("--surface-heating", action="store_true",
                   help="Prescribed diurnal surface heat flux from solar "
                        "elevation over land (P-59; src/dynamics/diurnal.py)")
    p.add_argument("--sh-fraction", type=float, default=0.2,
                   help="Share of clear-sky sunshine into sensible heat")
    p.add_argument("--sh-tau", type=float, default=0.75,
                   help="Clear-sky transmission")
    p.add_argument("--sh-night", type=float, default=-30.0,
                   help="Steady ground cooling flux, W/m2 (negative)")
    p.add_argument("--dump-init", default=None, metavar="PATH",
                   help="Save the prepared initial state, boundary frames, terrain, "
                        "z0 and land maps and the land-surface ground temperature to "
                        "PATH (.npz) and exit without integrating. For the Voronoi "
                        "prototype's test V4c, which starts from exactly this state; "
                        "nothing changes without the flag")
    p.add_argument("--persistence", action="store_true",
                   help="Write the prepared initial state at every output "
                        "time instead of integrating: the do-nothing "
                        "reference forecast for verification (P-59)")
    p.add_argument("--no-conv-momentum", action="store_true",
                   help="The convective adjustment mixes theta only, not u and v "
                        "(diagnosis, P-67)")
    p.add_argument("--raw-boundaries", action="store_true",
                   help="Do not convectively adjust the boundary frames "
                        "(the behaviour before P-63; comparison only)")
    p.add_argument("--init-winds", choices=("analysis", "geostrophic", "geostrophic-e2"),
                   default="analysis",
                   help="P-76 test E2: 'geostrophic' replaces the analysed winds more than "
                        "1500 m above the ground (blended from 500 m) by the geostrophic wind "
                        "of the analysed heights, in the initial state and the analysis frames")
    p.add_argument("--init-winds-weight", type=float, default=1.0,
                   help="with --init-winds geostrophic: the geostrophic share above 1500 m "
                        "(1 = replace the analysed wind, 0.5 = half and half; test E4)")
    p.add_argument("--ice", action="store_true", default=False,
                   help="with --moist: simple ice (P-81; Dudhia 1989 / WSM3 style) -- below 0 C cloud "
                        "water is cloud ice and rain is snow (saturation over ice, slow snow fall, "
                        "melting at the freezing level). Default off (warm rain only)")
    p.add_argument("--moist-edge-fade-h", type=float, default=None,
                   help="P-81: in a run that is not nested, fade the edge frames' water vapour from "
                        "the analysis toward its domain-mean profile (per level) with this e-folding "
                        "time in hours, so the inflow stops carrying the cycle-time humidity all day. "
                        "Default: off (the analysis vapour is held for the whole run)")
    p.add_argument("--moist", action="store_true",
                   help="CAM stage S7: carry water vapour, cloud and rain (warm-rain Kessler "
                        "microphysics) in the NH core; vapour from the analysis RH, "
                        "boundaries from the frames' RH or the coarse forecast's q")
    p.add_argument("--out", default=None, help="Where to write forecast .npz")
    p.add_argument("--output-dtype", choices=("auto", "f64", "f32"), default="auto",
                   help="precision of the written fields (default auto: float32 for grids "
                        f"above {LARGE_GRID} columns, i.e. the 3 km run; float64 otherwise)")
    p.add_argument("--output-level", type=int, default=None, choices=range(0, 10),
                   metavar="0-9", help="zlib level for the output (0 = none); default: "
                   "np.savez_compressed for float64, level 1 for float32")
    p.add_argument("--deadline-min", type=float, default=None,
                   help="Stop integrating after this many minutes of wall "
                        "clock and write the hours reached (cycle budget)")
    args = p.parse_args()
    args._parsed = dict(vars(args))   # as parsed, for the version sidecar (run_version.py)

    # DEFAULTS CHANGED 2026-10-03 (user decision after the holdout, test AN):
    # upwind3 advection, the force-restore land surface, and a land/sea
    # roughness map. The old configuration is
    #   --advection centred2 --no-land-surface --z0 0.1
    if args.z0 is None:
        if args.z0_land is None and args.z0_sea is None:
            args.z0_land, args.z0_sea = Z0_LAND_DEFAULT, Z0_SEA_DEFAULT
        args.z0 = 0.1
    if args.land_surface is None:
        # On for both cores since CAM stage S6 (user decision 2026-10-05:
        # the NH core gets the land surface before moisture).
        args.land_surface = not args.surface_heating

    run_dir = Path(args.run_dir)
    if args.edge_frames and args.boundary_forecast:
        raise SystemExit("--edge-frames and --boundary-forecast both set the edges; give one")
    files, source = driving_frames(run_dir, args.edge_frames)
    if not files:
        print(f"No obs_analysis_f*.npz or live_hrrr_f*.npz in {run_dir}. "
              f"Run src/ingest_obs.py (or ingest_hrrr.py) first.")
        return 1

    print("NWP forecast")
    print(config.describe())
    print(resources.describe(RESOURCE_PLAN))
    print(f"  driving frames : {len(files)} from {run_dir} ({source})")
    if len(files) == 1 and not args.boundary_forecast:
        print("  boundaries     : held at the initial state for the whole run "
              "(nothing observed later may enter)")
    print()

    levels = PressureLevels(config.PRESSURE_LEVELS)
    # Number of SIGMA levels, deliberately the same count as the analysis has
    # pressure levels -- not because they must match, but because a different
    # count would silently change the vertical resolution of every result
    # measured so far.
    nlev = config.N_LEVELS if args.levels is None else int(args.levels)
    if nlev < 4:
        raise SystemExit(f"--levels {nlev}: need at least 4")
    lev = SigmaLevels(nlev, stretch=args.sigma_stretch, form=args.sigma_form)
    if args.sponge_levels is None:
        # Same depth in sigma as the measured 5 of 20: the top quarter of the
        # half levels, which with the 1.4 stretch is sigma < 0.14 either way.
        if args.sigma_form == "power" and args.sigma_stretch == 1.4:
            args.sponge_levels = max(1, int(round(5 * nlev / 20)))
        else:
            # Other placements (P-84, test L1): the count whose lowest sponge
            # half level is nearest the same sigma depth, (5/20)**1.4 = 0.144,
            # so the sponge covers the same air whatever the grid.
            target = (5.0 / 20.0) ** 1.4
            args.sponge_levels = max(1, int(np.argmin(np.abs(lev.sigma_half - target))))
        print(f"  sponge levels  : {args.sponge_levels} (sigma < {lev.sigma_half[args.sponge_levels]:.3f})")

    fields0, meta0 = load_state(files[0])
    grid = build_grid(fields0, levels)
    print(f"  grid           : {grid}")
    if args.relax_width_km is not None:
        args.relax_width = max(1, int(round(1000.0 * args.relax_width_km / min(grid.dx, grid.dy))))
        print(f"  relax width    : {args.relax_width_km:g} km -> {args.relax_width} cells")
    print(f"  vertical       : {lev}")

    terrain, p_sfc = load_terrain(run_dir, fields0.shape[-2:])
    print(f"  terrain        : {terrain.min():.0f}-{terrain.max():.0f} m"
          + ("" if p_sfc is None else "   (surface pressure from HRRR)"))

    if args.init_winds.startswith("geostrophic"):
        winfo = {}
        fields0 = balanced_winds(fields0, grid, terrain, info=winfo,
                                 mask_ground=(args.init_winds == "geostrophic"),
                                 weight=args.init_winds_weight)
        r_ = winfo["speed_analysis_vs_geostrophic"]
        print(f"  initial winds  : geostrophic share {args.init_winds_weight:g} above 1500 m AGL (blend from 500 m); mean speed "
              "analysis/geostrophic by level: "
              + ", ".join(f"{a:.1f}/{g:.1f}" for _, a, g in r_[::max(1, len(r_) // 6)]) + " m/s")
        mm_ = winfo["mean_uv_analysis_vs_geostrophic"]
        print("                   mean (u, v) analysis -> geostrophic by level: "
              + ", ".join(f"({a:+.1f},{b:+.1f})->({c:+.1f},{d_:+.1f})" for _, a, b, c, d_ in mm_[::max(1, len(mm_) // 6)]))
    pi0, u0, v0, th0 = hrrr_to_sigma_state(fields0, lev, terrain,
                                           p_surface=p_sfc)
    if args.moist:
        if args.core != "nh":
            raise SystemExit("--moist needs --core nh")
        rh0 = rh_on_sigma(fields0, lev, pi0)

    # Boundary frames. Each is put through the SAME conversion as the initial
    # state -- if the edges were prepared differently from the interior, the
    # relaxation would drive one toward the other every step.
    times, states = [], []
    n_unstable_frames, frame_sweeps, frame_frac = 0, 0, 0.0
    for i, f in enumerate(files[:args.hours + 1]):
        fl, _ = load_state(f)
        if args.init_winds.startswith("geostrophic"):
            fl = balanced_winds(fl, grid, terrain, mask_ground=(args.init_winds == "geostrophic"),
                                weight=args.init_winds_weight)
        pi_b, u, v, th = hrrr_to_sigma_state(fl, lev, terrain,
                                             p_surface=p_sfc)
        if not args.no_balance:
            u, v, th = filter_initial_state(u, v, th, grid, mirror=(args.init_filter == "mirror"))
            u, v, _ = balance_initial_state(u, v, grid, verbose=False, method=args.init_balance)
        # ADJUST THE DRIVING STATE ONCE (P-63). The model removes static
        # instability after every step, but the relaxation then pulls the
        # edge columns back toward the frame. A frame with an unstable layer
        # (a daytime superadiabatic surface layer, test Z2: all of it within
        # 14 cells of the edge, the lowest two interfaces) re-creates the
        # instability every step, and the adjustment ran to its sweep cap on
        # every call. The frame gets the same adjustment the model applies,
        # run to convergence, so the edges drive toward a state the model
        # itself can hold.
        if not args.raw_boundaries:
            th, u, v, cinfo = stabilise_frame(th, u, v, pi_b, lev)
            if cinfo["unstable_before"] > 0:
                n_unstable_frames += 1
                frame_sweeps = max(frame_sweeps, cinfo["sweeps"])
                frame_frac = max(frame_frac, cinfo["unstable_before"])
        times.append(i * 3600.0)
        states.append(state_to_boundary(u, v, th, pi_b))
        if args.moist:
            rh_last = rh_on_sigma(fl, lev, pi_b)
            states[-1]["qv"] = qv_from_rh_sigma(rh_last, th, pi_b, lev)
    if args.moist and args.moist_edge_fade_h and not args.boundary_forecast:
        # P-81 (2026-10-13): the edges of an observation-only run hold the
        # analysis, so a moist inflow (a tropical plume at 00Z) is imported at
        # full strength for the whole run; the 12 km water budget had the outer
        # faces bringing in 2.5x the domain's rain. The frames' qv now relaxes
        # toward the analysis's domain-mean RELATIVE HUMIDITY, level by level,
        # with each frame column's own temperature and pressure.
        # (Test R1, 2026-10-13: fading the mixing ratio instead supersaturated
        # every edge column colder than the domain mean, and the relaxation
        # injected vapour that rained out: 217 -> 1306 mm. RH cannot exceed
        # 100 % this way.)
        H = float(args.moist_edge_fade_h) * 3600.0
        rh0 = np.clip(np.asarray(rh_last, dtype=float), 0.0, 100.0)
        rm = rh0.reshape(rh0.shape[0], -1).mean(axis=1)[:, None, None]
        base = dict(states[-1])
        t_last = times[-1]
        new_t, new_s = [], []
        for h in range(1, args.hours + 1):
            t = t_last + h * 3600.0
            s = dict(base)
            rh_t = rm + (rh0 - rm) * np.exp(-(t - t_last) / H)
            s["qv"] = qv_from_rh_sigma(rh_t, th, pi_b, lev)
            new_t.append(t); new_s.append(s)
        times += new_t; states += new_s
        assert float(np.max(rh_t)) <= 100.0 + 1e-9
        print(f"  edge vapour    : RH fades toward the analysis domain-mean RH per level, e-folding "
              f"{args.moist_edge_fade_h:g} h (P-81); level means {float(rm.min()):.0f}-{float(rm.max()):.0f} %")
    if args.boundary_forecast:
        # NESTED RUN (CAM stage S5): the edges follow a coarser forecast of the
        # same cycle, hour by hour, instead of the analysis held fixed. Hour 0
        # is this run's own initial state; later hours come from nest.py.
        import nest
        nf = nest.frames_from_forecast(args.boundary_forecast, terrain, lev.sigma, args.hours,
                                       moist=args.moist, dst_domain=config.DOMAIN)
        times, states = times[:1], states[:1]
        # Only the relaxation zone (plus one cell) ever reads a frame.
        zone = Relaxation3D(grid, width=args.relax_width, alpha_max=args.relax_alpha).alpha2d > 0
        zone_d = zone.copy()
        zone_d[1:] |= zone[:-1]; zone_d[:-1] |= zone[1:]; zone_d[:, 1:] |= zone[:, :-1]; zone_d[:, :-1] |= zone[:, 1:]
        n_moist_frames = 0
        for fr_ in nf:
            t, u, v, th, pi_b = fr_[:5]
            if t <= 0.0:
                continue
            if not args.raw_boundaries:
                th, u, v, cinfo = stabilise_frame(th, u, v, pi_b, lev, columns=zone_d)
                if cinfo["unstable_before"] > 0:
                    n_unstable_frames += 1
                    frame_sweeps = max(frame_sweeps, cinfo["sweeps"])
                    frame_frac = max(frame_frac, cinfo["unstable_before"])
            times.append(t)
            states.append(state_to_boundary(u, v, th, pi_b))
            if len(fr_) > 5 and fr_[5]:
                states[-1].update(fr_[5])          # S7: qv, qc, qr of the coarse run
                n_moist_frames += 1
        print(f"  nested in      : {args.boundary_forecast} ({len(nf)} hourly frames"
              + (f", {n_moist_frames} with moisture)" if args.moist else ")"))
        if args.moist and n_moist_frames == 0:
            print("  NOTE: the coarse forecast has no moisture; the edges keep the "
                  "initial vapour (frame 0) and the model's own cloud and rain")
        if times[-1] < args.hours * 3600.0 - 1e-6:
            print(f"  NOTE: the coarse forecast ends at {times[-1] / 3600:.2f} h; the edges are "
                  f"held at its last frame after that")
    driver = BoundaryDriver(times, states)
    print(f"  boundaries     : {driver}")
    if args.raw_boundaries:
        print("  frame adjust   : off (--raw-boundaries)")
    else:
        print(f"  frame adjust   : {n_unstable_frames} of {len(states)} frames "
              f"unstable (max {frame_frac:.2e} of interfaces), "
              f"converged in <= {frame_sweeps} sweeps")

    stoch = None
    if args.stochastic:
        stoch = StochasticPerturbation(grid, amplitude=0.3, tau=6 * 3600,
                                       length_scale=300e3, seed=args.seed)
        print(f"  stochastic     : {stoch}")

    if not 0 <= args.sponge_levels < lev.nz:
        raise SystemExit(f"--sponge-levels {args.sponge_levels} is outside 0..{lev.nz - 1}")
    if args.ri_crit is not None and not args.ri_crit > 0:
        raise SystemExit(f"--ri-crit {args.ri_crit} must be positive")
    if not 0.0 < args.dt_factor <= 1.0:
        raise SystemExit(f"--dt-factor {args.dt_factor} is outside (0, 1]")
    if not args.hyper_factor >= 0.0:
        raise SystemExit(f"--hyper-factor {args.hyper_factor} is negative")
    hyper = None
    if args.hyper_factor != 1.0:
        from subgrid import recommended_hyper_coeff
        hyper = args.hyper_factor * recommended_hyper_coeff(grid)
    z0 = args.z0
    z0_note = f"z0 = {args.z0:g} m"
    if args.z0_land is not None or args.z0_sea is not None:
        zl = args.z0 if args.z0_land is None else args.z0_land
        zs = args.z0 if args.z0_sea is None else args.z0_sea
        if not (zl > 0 and zs > 0):
            raise SystemExit("--z0-land and --z0-sea must be positive")
        land_z0, src_z0 = _land_mask(terrain)
        z0 = np.where(land_z0, zl, zs)
        z0_note = f"z0 = {zl:g} m over land, {zs:g} m over water ({src_z0})"
    args._z0_map = z0              # written with the forecast, for verify.py --z0-operator model
    model = PrimitiveSigma(grid, lev, terrain=terrain, stochastic=stoch,
                           sponge_levels=args.sponge_levels, hyper=hyper,
                           ri_crit=args.ri_crit, mixing=not args.no_mixing,
                           drag=not args.no_drag, z0=z0,
                           radiative_top=args.radiative_top,
                           sponge_ref_tau=(args.sponge_ref_tau_h * 3600.0
                                           if args.sponge_ref_tau_h else None))
    if args.hyper_factor != 1.0:
        print(f"  hyperdiffusion : x{args.hyper_factor:g} ({model.hyper:.3g})")
    if not args.z0 > 0:
        raise SystemExit(f"--z0 {args.z0} must be positive")
    if args.div_damp < 0:
        raise SystemExit(f"--div-damp {args.div_damp} is negative")
    print(f"  mixing         : "
          + ("off" if args.no_mixing else f"on below Ri {model.ri_crit:g}"))
    print(f"  drag           : "
          + ("off" if args.no_drag else f"on, {z0_note}"))
    print(f"  sponge         : {args.sponge_levels} levels below the lid"
          + (f", reference follows the wind (tau {args.sponge_ref_tau_h:g} h; test J2)"
             if args.sponge_ref_tau_h else ""))
    if args.radiative_top:
        print("  upper boundary : radiative (radiation.py; test J2)")
    if args.surface_heating:
        from diurnal import DiurnalHeating
        if not all(k in meta0 for k in ("lat", "lon", "run_time")):
            raise SystemExit("--surface-heating needs lat, lon and run_time in the "
                             f"driving frame; {files[0].name} has {sorted(meta0)}")
        start = np.datetime64(str(np.asarray(meta0["run_time"])), "s").astype(datetime)
        land, land_src = _land_mask(terrain)
        model.surface_heating = DiurnalHeating(
            np.asarray(meta0["lat"]), np.asarray(meta0["lon"]), land, start,
            f_sensible=args.sh_fraction, tau=args.sh_tau, h_night=args.sh_night)
        print(f"  surface heat   : {model.surface_heating}")
    model.conv_scheme = args.conv_scheme
    model.advection = args.advection
    if args.theta_diffusion is not None:
        model.theta_diffusion = args.theta_diffusion
    if getattr(model, "theta_diffusion", None) is not None:
        print(f"  theta diffusion: {model.theta_diffusion} (P-90)")
    if args.advection != "centred2":
        print(f"  advection      : {args.advection} (horizontal)")
    model.conv_mix_momentum = not args.no_conv_momentum
    if args.no_conv_momentum:
        print("  convection     : momentum NOT mixed (--no-conv-momentum)")
    print(f"  convection     : {args.conv_scheme}"
          + (" (cap 20 sweeps)" if args.conv_scheme == "sweep"
             else " (pool-adjacent-violators, one pass)"))

    # PREPARE THE INITIAL STATE. Order measured, not assumed.
    #
    #   filter    -- white grid-scale variance is amplified by advection
    #                faster than hyperdiffusion removes it. Measured
    #                threshold: 0.30 m/s survives 12 h, 0.60 m/s does not.
    #   rebalance -- filtering u, v and theta separately puts divergence back
    #                into a balanced state.
    #
    # Measured on the idealised equivalent: none 1/12 h, filter only 11/12 h,
    # filter then rebalance 12/12 h. Note that the filter-only case has HIGHER
    # divergence than the unfiltered one and still survives ten hours longer:
    # wavenumber content is the controlling variable, not divergence.
    if not args.no_balance:
        u0, v0, th0 = filter_initial_state(u0, v0, th0, grid, mirror=(args.init_filter == "mirror"))
        u0, v0, binfo = balance_initial_state(u0, v0, grid, method=args.init_balance)
        print(f"  init edges     : filter {args.init_filter}, balance {args.init_balance}")
        if binfo.get("omega_after_Pa_s", 0.0) > 5.0:
            print("  WARNING: initial divergence is still large; expect a "
                  "noisy first hour.")

    # Assign COPIES. The relaxation updates the model state in place, and the
    # same arrays are still referenced by the boundary frames; sharing them
    # would let the first relaxation step quietly rewrite the driving data.
    model.pi = pi0.copy()
    model.u, model.v, model.theta = u0.copy(), v0.copy(), th0.copy()
    if args.core == "nh":
        # STAGE S2: the non-hydrostatic core behind the same interface. The
        # hydrostatic model built above supplies the grid, terrain and physics
        # settings; its prepared state is loaded with w = 0 and a hydrostatic phi.
        from nh3d import NHModel
        if args.surface_heating:
            raise SystemExit("--core nh does not support --surface-heating; it uses --land-surface")
        if args.backend == "torch":
            print("  NOTE: --core nh runs on NumPy; --backend torch ignored")
            args.backend = "numpy"
        hydro = model
        model = NHModel(hydro, backend=args.nh_backend, threads=args.threads,
                        physics_every=args.nh_physics)
        if args.moist:
            # S7: vapour from the analysis RH at the prepared temperature
            qv0 = qv_from_rh_sigma(rh0, th0, pi0, lev)
            model.set_state(u0, v0, th0, pi0, q={"qv": qv0})
            model.ice = bool(args.ice)
            print(f"  moisture       : qv, qc, qr (Kessler warm rain{' + simple ice' if args.ice else ''}); initial qv "
                  f"{qv0.min() * 1e3:.2f}-{qv0.max() * 1e3:.2f} g/kg from RH "
                  f"{rh0.min():.0f}-{rh0.max():.0f} %")
        else:
            model.set_state(u0, v0, th0, pi0)
        if args.nh_backend == "c":
            print(f"  NH kernels     : compiled C (nh3d_kernels.c), {model.core.threads} OpenMP threads")
        if args.nh_physics == "step":
            print("  NH physics     : once per step, held over the RK stages")
        if args.relax_dt_ref is not None:
            # P-79 / test E6: the edge e-folding time in SECONDS, the same on
            # every grid. By default the reference is the hydrostatic CFL step,
            # 17.1 s at 12 km but ~4 s at 3 km, so the 3 km edges were relaxed
            # four times faster than the 12 km edges.
            if not args.relax_dt_ref > 0:
                raise SystemExit("--relax-dt-ref must be positive")
            model.relax_dt_ref = float(args.relax_dt_ref)
        print(f"  core           : non-hydrostatic (nh3d.py, ns {model.core.ns}, dt <= {model.dt_max:g} s; "
              f"edge relaxation rescaled to the hydrostatic step {model.relax_dt_ref:.1f} s)")

    if args.land_surface:
        if args.surface_heating:
            raise SystemExit("--land-surface replaces --surface-heating; use one")
        if not all(k in meta0 for k in ("lat", "lon", "run_time")):
            raise SystemExit("--land-surface needs lat, lon and run_time in the "
                             f"driving frame; {files[0].name} has {sorted(meta0)}")
        from land_surface import ForceRestoreSurface
        from surface import lowest_level_height
        from sigma import P0, KAPPA
        start = np.datetime64(str(np.asarray(meta0["run_time"])), "s").astype(datetime)
        land, land_src = _land_mask(terrain)
        p1 = lev.p_top + float(np.asarray(lev.sigma)[-1]) * pi0
        z1 = lowest_level_height(th0, pi0, lev)
        model.land_surface = ForceRestoreSurface(
            np.asarray(meta0["lat"]), np.asarray(meta0["lon"]), land, start,
            th0[-1] * (p1 / P0) ** KAPPA, z1, z0=z0)
        model.theta_surface = model.land_surface.Tg / ((lev.p_top + pi0) / P0) ** KAPPA
        print(f"  land surface   : {model.land_surface} (land from {land_src}); "
              f"drag stability Louis (1979)")

    ps = model.surface_pressure
    print(f"  initial state  : max|u| {np.abs(model.u).max():.1f} m/s, "
          f"p_s {ps.min()/100:.0f}-{ps.max()/100:.0f} hPa, "
          f"max|sigma_dot| {np.abs(model.sigma_dot()).max():.2e} 1/s")

    if not 0.0 < args.relax_alpha <= 1.0:
        raise SystemExit(f"--relax-alpha {args.relax_alpha} is outside (0, 1]")
    thermo_w = None
    if args.relax_thermo_width_km is not None:
        thermo_w = max(1, int(round(1000.0 * args.relax_thermo_width_km / min(grid.dx, grid.dy))))
        if thermo_w >= args.relax_width:
            thermo_w = None
    tsig = None
    if args.relax_thermo_sigma and thermo_w is not None:
        tsig = tuple(float(x) for x in args.relax_thermo_sigma.split(","))
        if not (len(tsig) == 2 and 0.0 < tsig[0] < tsig[1] <= 1.0):
            raise SystemExit("--relax-thermo-sigma takes TOP,BOTTOM with 0 < TOP < BOTTOM <= 1")
    relax = Relaxation3D(grid, width=args.relax_width,
                         alpha_max=args.relax_alpha, pi_mode=args.relax_pi, thermo_width=thermo_w,
                         thermo_sigma=tsig, sigma=lev.sigma)
    if thermo_w is not None:
        print(f"  relax thermo   : theta and q over {thermo_w} cells "
              f"({args.relax_thermo_width_km:g} km)"
              + (f" below sigma {tsig[1]:g}, the full zone above sigma {tsig[0]:g}" if tsig else "")
              + f"; u, v, pi over {args.relax_width}")
    print(f"  relaxation     : width {args.relax_width}, "
          f"alpha {args.relax_alpha:g} at the edge, "
          f"interior {relax.interior_fraction:.0%}, surface pressure {args.relax_pi}")
    if args.div_damp > 0:
        # nu from the CFL step of the LOADED initial state. (Before 2026-09-26
        # this ran before the state was assigned, when u = v = 0 and theta was
        # unset, so dt came out 24.5 s instead of 15.8 s on the Q case and nu
        # was 0.64 of the intended C dx dy / dt. Test V's logs print the nu
        # actually used, which is what its record quotes.)
        dt0 = model.max_dt()
        model.div_damp = args.div_damp * grid.dx * grid.dy / dt0
        rate = 4.0 * model.div_damp / grid.dx ** 2
        print(f"  div. damping   : C {args.div_damp:g}, nu {model.div_damp:.3g} m2/s "
              f"(2dx e-folds in {1.0 / rate / 60.0:.1f} min, 10dx in "
              f"{1.0 / (rate * np.sin(np.pi / 10) ** 2) / 60.0:.0f} min)")
    print(f"  timestep       : {model.max_dt():.1f} s "
          f"(external wave ~290 m/s sets this)\n")

    if args.persistence:
        # THE DO-NOTHING REFERENCE (P-59). The prepared initial state --
        # same conversion, filter and balance as the model starts from -- is
        # written at every output time, so verification scores it exactly
        # the way it scores the model. Skill means beating this.
        interval = args.output_every * 3600
        duration = args.hours * 3600
        times = list(np.arange(interval, duration + 1e-9, interval))
        if not times or times[-1] < duration - 1e-9:
            times.append(duration)
        snaps = [(float(t), to_numpy(model.u).copy(), to_numpy(model.v).copy(),
                  to_numpy(model.theta).copy(), to_numpy(model.pi).copy())
                 for t in times]
        info = {"stopped": "persistence", "wall_s": 0.0}
        if model.land_surface is not None:
            # Held like everything else: the ground temperature at the cycle
            # time, so the similarity operator can score persistence too.
            info["tg"] = [np.array(model.land_surface.Tg, copy=True) for _ in times]
        if getattr(model, "moist", False):
            # S7: the initial vapour held too (the dewpoint persistence reference)
            info["q"] = [model.q().copy() for _ in times]
            info["rain"] = [np.zeros(model.pi.shape, np.float32) for _ in times]
        print(f"  persistence    : initial state written at {len(snaps)} times, "
              f"no integration\n")
        return _write_forecast(args, run_dir, snaps, info, lev, terrain, meta0, source)

    if args.dump_init:
        # V4c (src/voronoi/v4c_predictions.txt): the state a forecast would
        # start from, written once, so another model can start from it too.
        land_d, _ = _land_mask(terrain)
        ls = getattr(model, "land_surface", None)
        np.savez_compressed(
            args.dump_init,
            u=to_numpy(model.u), v=to_numpy(model.v), theta=to_numpy(model.theta),
            pi=to_numpy(model.pi), terrain=terrain, sigma=lev.sigma, p_top=lev.p_top,
            lat=meta0.get("lat"), lon=meta0.get("lon"),
            run_time=meta0.get("run_time", np.array("")),
            z0=np.broadcast_to(np.asarray(args._z0_map, dtype=float), np.shape(terrain)).copy(),
            land=np.asarray(land_d, bool),
            Tg=(np.asarray(ls.Tg) if ls is not None else np.zeros(0)),
            T2=(np.asarray(ls.T2) if ls is not None else np.zeros(0)),
            frame_times=np.asarray(driver.times, float),
            frame_u=np.stack([to_numpy(s_["u"]) for s_ in driver.states]),
            frame_v=np.stack([to_numpy(s_["v"]) for s_ in driver.states]),
            frame_theta=np.stack([to_numpy(s_["theta"]) for s_ in driver.states]),
            frame_pi=np.stack([to_numpy(s_.get("pi", model.pi)) for s_ in driver.states]),
            dx=grid.dx, dy=grid.dy, source=np.array(source))
        print(f"  dump-init      : wrote {args.dump_init} ({len(driver.times)} frames); "
              f"not integrating")
        return 0

    if args.backend == "torch":
        n = model.to_backend("torch", threads=args.threads)
        print(f"  backend        : torch, {n} threads (float64)\n")
    else:
        print("  backend        : numpy (one core)\n")

    info = {}
    dt_run = None
    if args.dt_factor != 1.0:
        dt_run = args.dt_factor * model.max_dt()
        print(f"  timestep used  : {dt_run:.1f} s (x{args.dt_factor:g})\n")
    out_dtype = _output_mode(args, np.shape(to_numpy(model.pi)))[0]
    snaps = run_forecast(model, driver, relax, args.hours * 3600, dt=dt_run,
                         output_every=args.output_every * 3600,
                         deadline_s=(None if args.deadline_min is None
                                     else 60.0 * args.deadline_min),
                         info=info,
                         snapshot_dtype=(None if out_dtype == np.float64 else out_dtype))
    if not snaps:
        print(f"\nNo forecast hour completed ({info.get('stopped')}); "
              f"nothing written.")
        return 1
    return _write_forecast(args, run_dir, snaps, info, lev, terrain, meta0, source)


# OUTPUT SIZE (CAM stage S5e). At 3 km x 40 levels a 24 h run is 3.4 GB of
# float64 fields; np.savez_compressed (zlib level 6, one core) took ~7 min of
# the 90 min cycle in test S5c2. For grids above LARGE_GRID columns, "auto"
# writes float32 (theta to ~2e-5 K, pi to ~0.01 Pa: far below what ASOS
# verification resolves) with zlib level 1. Smaller grids (the 12 km run)
# keep float64 and np.savez_compressed, unchanged.
LARGE_GRID = 100_000


def _output_mode(args, shape):
    """(dtype, zlib level or None for np.savez_compressed) for the output."""
    want = getattr(args, "output_dtype", "auto") or "auto"
    large = int(np.prod(shape[-2:])) > LARGE_GRID
    if want == "auto":
        want = "f32" if large else "f64"
    level = getattr(args, "output_level", None)
    if level is None and want == "f32":
        level = 1
    return (np.float32 if want == "f32" else np.float64), level


def _savez_level(path, level, **arrays):
    """np.savez with a chosen zlib level (0 = stored, no compression)."""
    import zipfile
    comp = zipfile.ZIP_STORED if level == 0 else zipfile.ZIP_DEFLATED
    kw = {} if level == 0 else {"compresslevel": int(level)}
    with zipfile.ZipFile(path, "w", compression=comp, allowZip64=True, **kw) as zf:
        for name, a in arrays.items():
            with zf.open(name + ".npy", "w", force_zip64=True) as f:
                np.lib.format.write_array(f, np.asanyarray(a), allow_pickle=True)


def _write_forecast(args, run_dir, snaps, info, lev, terrain, meta0, source):
    """Write the snapshots in the format verify.py and make_maps.py read."""
    out = Path(args.out or (run_dir / "forecast.npz"))
    dtype, level = _output_mode(args, np.shape(snaps[0][1]))
    t_w = time.time()
    save = np.savez_compressed if level is None else \
        (lambda path, **kw: _savez_level(path, level, **kw))
    try:                       # a sidecar from an earlier attempt must not outlive it
        import run_version
        run_version.clear(out)
    except Exception:          # noqa: BLE001 -- versioning never stops a forecast
        pass
    # Written to a temporary name, then renamed (resource audit 2026-12-01):
    # a killed write can no longer leave a truncated file at the final name
    # that later steps would skip as done, and a rewrite gets a new inode, so
    # verify.py's hard-linked archive copy of an earlier run keeps its content.
    # The name ends in .npz because np.savez_compressed would append it.
    tmp = out.with_name(f".{out.stem}.tmp{os.getpid()}.npz")
    try:
        save(
            tmp,
            times_s=np.array([s[0] for s in snaps]),
            u=np.stack([s[1] for s in snaps]).astype(dtype, copy=False),
            v=np.stack([s[2] for s in snaps]).astype(dtype, copy=False),
            theta=np.stack([s[3] for s in snaps]).astype(dtype, copy=False),
            pi=np.stack([s[4] for s in snaps]).astype(dtype, copy=False),
            output_dtype=np.array(np.dtype(dtype).name),
            sigma=lev.sigma,
            p_top=lev.p_top,
            terrain=terrain,
            lat=meta0.get("lat"), lon=meta0.get("lon"),
            run_time=meta0.get("run_time", np.array("")),
            source=np.array(source),
            hours_requested=args.hours,
            stopped=np.array(info.get("stopped", "")),
            wall_s=info.get("wall_s", np.nan),
            **({"tg": np.stack(info["tg"])} if info.get("tg") else {}),
            # the drag's roughness length (m), so verification can use the model's own
            **({"z0": np.broadcast_to(np.asarray(args._z0_map, dtype=np.float32), np.shape(terrain)).copy()}
               if getattr(args, "_z0_map", None) is not None else {}),
            **({"qv": np.stack([q[0] for q in info["q"]]).astype(dtype, copy=False),
                "qc": np.stack([q[1] for q in info["q"]]).astype(dtype, copy=False),
                "qr": np.stack([q[2] for q in info["q"]]).astype(dtype, copy=False),
                "rain": np.stack(info["rain"])} if info.get("q") else {}),
        )
        os.replace(tmp, out)
    finally:
        if tmp.exists():
            tmp.unlink()
    print(f"\nWrote {len(snaps)} snapshots -> {out}  ({info.get('stopped')}, "
          f"{info.get('wall_s', float('nan'))/60:.1f} min)")
    print(f"  output         : {np.dtype(dtype).name}, "
          f"{'zlib 6 (savez_compressed)' if level is None else f'zlib {level}'}, "
          f"{out.stat().st_size / 1e6:.0f} MB in {time.time() - t_w:.0f} s")
    # Which model made this file (track "Versioning", 2026-12-01): a sidecar
    # <out stem>.version.json that verify.py carries into every match. No effect
    # on the forecast; any failure is a warning.
    try:
        import run_version
        run_version.stamp(out, args, run_version.grid_of(np.shape(terrain), nz=len(lev.sigma)),
                          extra={"cycle": str(meta0.get("run_time", "")),
                                 "run_dir": run_dir.name, "source": source,
                                 "stopped": info.get("stopped", ""), "snapshots": len(snaps),
                                 "hours_reached": float(snaps[-1][0]) / 3600.0})
    except Exception as e:     # noqa: BLE001
        print(f"  WARNING: version sidecar skipped ({type(e).__name__}: {e})")
    print("Next: verify once the forecast window has closed "
          "(src/verify_pending.py).")
    stopped = info.get("stopped", "")
    # Output is written in every case; the code says how the run ended, so the
    # cycle script's log shows a cut-short or diverged run as such.
    return 0 if stopped in ("completed", "persistence") else \
        (2 if stopped.startswith("deadline") else 3)


if __name__ == "__main__":
    raise SystemExit(main())
