"""
Which model made this forecast: a version sidecar written beside it.

    forecast_nhm.npz  ->  forecast_nhm.version.json
    forecast.npz      ->  forecast.version.json

WHY (2026-12-01, track "Versioning")

Verification runs one to two days after the forecast (src/verify_pending.py),
so the git commit at VERIFY time is not the forecast's. The version has to be
captured when the forecast is WRITTEN, and carried into every match by
verify.py. Without it, output bias correction and the systematic-error report
cannot tell one model configuration from the next except by a hand-kept
table of eras (model_eras.csv).

WHAT IS RECORDED

  git          short commit and dirty flag (tracked files only) of the repo
               this file lives in; null when git is absent or fails
  env          every NWP_* environment variable, path values reduced to
               basenames
  argv         the forecast command line, absolute paths reduced to basenames
  args         the parsed options (defaults included), paths reduced
  grid         label ("12km", "3km"), nx, ny, nz, dx_km
  fingerprint  sha1 (12 hex) of the sorted options and NWP_* switches and the
               grid label, WITHOUT what differs from one run of the same model
               to the next: the run directory, the output path, the deadline,
               thread counts, data/cache/lock paths, map and budget settings.
               Two cycles of one configuration share a fingerprint; changing
               any switch changes it.

NWP_* variables reach the forecast only when they are EXPORTED (crontab
variable lines are; a plain shell assignment in a script is not). Switches the
cycle scripts turn into command-line options (NWP_GFS_EDGES -> --edge-frames)
are in args either way.

THE RULE: this module must never make a forecast fail. `stamp` catches
everything and returns None after printing a warning.

stdlib only (it runs on the server, where nothing can be installed).
"""

import csv
import hashlib
import json
import os
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

SCHEMA = 1
REPO = Path(__file__).resolve().parent.parent

# Options that differ between runs of the same model, or only set resources:
# recorded, never fingerprinted. --hours and --deadline-min only truncate a run.
RUN_SPECIFIC_ARGS = {"run_dir", "out", "deadline_min", "threads", "hours"}
# NWP_* variables of the same kind: paths, resources, budgets, maps, locks,
# verification choices, emulator training. Any other NWP_* variable counts as
# a model switch, so a switch added later is fingerprinted without a code change.
OPERATIONAL_ENV = {
    "NWP_DATA_ROOT", "NWP_CBUILD", "NWP_CAM_LOCK", "NWP_CACHE_DIR",
    "NWP_CHECKPOINT_DIR", "NWP_HERBIE_DIR", "NWP_REPO",
    "NWP_THREADS", "NWP_CAM_THREADS", "NWP_RESOURCE_FRACTION", "NWP_ADAPTIVE",
    "NWP_MIN_CORES", "NWP_MAX_MBPS", "NWP_NUMA_BIND", "NWP_CYCLE_BUDGET_MIN",
    "NWP_DEFER_MAPS", "NWP_CAM_MAPS", "NWP_MAP_CPUS", "NWP_SKIP_12KM",
    "NWP_12KM_PRODUCT", "NWP_MODEL_ERAS",
    "NWP_BATCH_SIZE", "NWP_EPOCHS", "NWP_LR",
}


def sidecar_path(forecast_path):
    """forecast_nhm.npz -> forecast_nhm.version.json (same directory)."""
    p = Path(forecast_path)
    return p.with_name(p.stem + ".version.json")


def _reduce(value):
    """A path-like string -> its basename; lists and dicts element-wise."""
    if isinstance(value, (list, tuple)):
        return [_reduce(v) for v in value]
    if isinstance(value, dict):
        return {k: _reduce(v) for k, v in value.items()}
    if isinstance(value, str) and ("/" in value or "\\" in value):
        if value.startswith("--") and "=" in value:          # --opt=/a/b
            k, v = value.split("=", 1)
            return f"{k}={_reduce(v)}"
        if " " in value:                                     # "--x /a/b --y 1"
            return " ".join(_reduce(t) for t in value.split(" "))
        return os.path.basename(value.rstrip("/\\")) or value
    return value


def _jsonable(value):
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    try:                                    # numpy scalars
        return value.item()
    except Exception:                       # noqa: BLE001
        return repr(value)


def git_state(repo=REPO, timeout=10):
    """(short commit, dirty) of the repo, or (None, None) if git fails."""
    try:
        def run(*a):
            r = subprocess.run(["git", "-C", str(repo)] + list(a), capture_output=True,
                               text=True, timeout=timeout)
            if r.returncode != 0:
                raise RuntimeError(r.stderr.strip()[:200])
            return r.stdout
        commit = run("rev-parse", "--short", "HEAD").strip() or None
        dirty = bool(run("status", "--porcelain", "--untracked-files=no").strip())
        return commit, dirty
    except Exception:                       # noqa: BLE001 -- absent, not a repo, timeout
        return None, None


def nwp_env(environ=None):
    environ = os.environ if environ is None else environ
    return {k: _reduce(v) for k, v in sorted(environ.items()) if k.startswith("NWP_")}


def grid_of(shape, nz=None, domain=None):
    """Grid label from the horizontal shape (ny, nx) and the domain's extent."""
    import math
    ny, nx = int(shape[-2]), int(shape[-1])
    if domain is None:
        try:
            import config
            domain = config.DOMAIN
        except Exception:                   # noqa: BLE001
            domain = {"lat_min": 37.0, "lat_max": 47.5, "lon_min": -82.0, "lon_max": -66.0}
    lat0 = 0.5 * (domain["lat_min"] + domain["lat_max"])
    dx_km = (domain["lon_max"] - domain["lon_min"]) * 111.320 * math.cos(math.radians(lat0)) / nx
    return {"label": f"{int(round(dx_km))}km", "nx": nx, "ny": ny,
            "nz": None if nz is None else int(nz), "dx_km": round(dx_km, 3)}


def fingerprint(args, env, grid_label):
    """sha1 (12 hex) of the model-defining options, switches and grid."""
    basis = {"args": {k: v for k, v in sorted(args.items()) if k not in RUN_SPECIFIC_ARGS},
             "env": {k: v for k, v in sorted(env.items()) if k not in OPERATIONAL_ENV},
             "grid": grid_label}
    return hashlib.sha1(json.dumps(basis, sort_keys=True).encode("utf-8")).hexdigest()[:12]


def build(forecast_path, args, grid, argv=None, environ=None, extra=None, repo=REPO):
    """The sidecar as a dict (nothing written)."""
    parsed = getattr(args, "_parsed", None)
    if parsed is None:
        parsed = vars(args) if not isinstance(args, dict) else args
    opts = {k: _reduce(_jsonable(v)) for k, v in sorted(parsed.items()) if not k.startswith("_")}
    env = nwp_env(environ)
    commit, dirty = git_state(repo)
    p = Path(forecast_path)
    rec = {
        "schema": SCHEMA,
        "written_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "forecast_file": p.name,
        "forecast_bytes": p.stat().st_size if p.exists() else None,
        "git": {"commit": commit, "dirty": dirty},
        "grid": grid,
        "env": env,
        "argv": _reduce(list(sys.argv[1:] if argv is None else argv)),
        "args": opts,
        "fingerprint": fingerprint(opts, env, grid.get("label")),
        "fingerprint_excludes": {"args": sorted(RUN_SPECIFIC_ARGS),
                                 "env": sorted(OPERATIONAL_ENV)},
    }
    if extra:
        rec.update({k: _jsonable(v) for k, v in extra.items()})
    return rec


def clear(forecast_path):
    """Remove an old sidecar before its forecast is rewritten (never raises)."""
    try:
        sidecar_path(forecast_path).unlink()
    except Exception:                       # noqa: BLE001 -- absent is the usual case
        pass


def stamp(forecast_path, args, grid, argv=None, environ=None, extra=None, repo=REPO):
    """Write the sidecar beside forecast_path. Never raises; None on failure."""
    try:
        rec = build(forecast_path, args, grid, argv, environ, extra, repo)
        out = sidecar_path(forecast_path)
        tmp = out.with_name(out.name + ".tmp")
        with open(tmp, "w", newline="\n") as f:
            json.dump(rec, f, indent=2, sort_keys=True)
            f.write("\n")
        os.replace(tmp, out)
        print(f"  version        : {out.name}  fp {rec['fingerprint']}  "
              f"commit {rec['git']['commit']}{'+dirty' if rec['git']['dirty'] else ''}")
        return out
    except Exception as e:                  # noqa: BLE001 -- never fail a forecast
        print(f"  WARNING: version sidecar not written ({type(e).__name__}: {e})")
        return None


# ---------------------------------------------------------------------------
# Verification side: read a sidecar, or reconstruct the era for old runs
# ---------------------------------------------------------------------------

# The verified 12 km product is the moist forecast_nhm.npz from this cycle on
# (model_eras.csv, E4); a dry 12 km forecast.npz after it is NOT what the era
# table describes (verification_12dry).
MOIST_PRODUCT_FROM = 2026102100


def read_sidecar(forecast_path):
    """The sidecar beside forecast_path if it belongs to that file, else None.

    A sidecar whose recorded size differs from the forecast's is stale (the
    forecast was rewritten and the new sidecar failed): it is not trusted.
    """
    sc = sidecar_path(forecast_path)
    if not sc.exists():
        return None
    rec = json.loads(sc.read_text())
    p = Path(forecast_path)
    if rec.get("forecast_file") not in (None, p.name):
        raise ValueError(f"sidecar names {rec.get('forecast_file')}, not {p.name}")
    if rec.get("forecast_bytes") is not None and p.exists() and rec["forecast_bytes"] != p.stat().st_size:
        raise ValueError(f"sidecar records {rec['forecast_bytes']} bytes, file has {p.stat().st_size}")
    return rec


def eras_file(extra_dirs=()):
    """model_eras.csv: $NWP_MODEL_ERAS, else docs/, else the given dirs."""
    cands = [os.environ.get("NWP_MODEL_ERAS"), REPO / "docs" / "model_eras.csv"]
    cands += [Path(d) / "model_eras.csv" for d in extra_dirs]
    for c in cands:
        if c and Path(c).is_file():
            return Path(c)
    return None


def era_of(grid_label, cycle, forecast_file=None, path=None):
    """(era or None, how) for a grid label and cycle (int YYYYMMDDHH)."""
    if path is None:
        return None, "no model_eras.csv"
    with open(path, newline="") as f:
        rows = sorted((r for r in csv.DictReader(f) if r.get("grid") == grid_label),
                      key=lambda r: int(r["first_cycle"]))
    if not rows:
        return None, f"no {grid_label} rows in {Path(path).name}"
    if grid_label == "12km" and forecast_file == "forecast.npz" and cycle >= MOIST_PRODUCT_FROM:
        return None, "dry 12 km run: the era table describes the verified product forecast_nhm.npz"
    for r in rows:
        if int(r["first_cycle"]) <= cycle <= int(r["last_cycle"]):
            return r["era"], "in_range"
    if cycle > int(rows[-1]["last_cycle"]):
        return rows[-1]["era"], "after_table_end"
    return None, "between or before listed eras"


def model_version(forecast_path, run_time, shape=None, nz=None, data_dirs=()):
    """(model_version for run.json, compact 'ver' for each match). Never raises.

    With a sidecar: source "sidecar" and the sidecar's fields. Without one (every
    run before this module): source "reconstructed" with the era looked up in
    model_eras.csv by grid and cycle, or source "unknown" when no era is found.
    """
    try:
        try:
            rec = read_sidecar(forecast_path)
            bad = None
        except Exception as e:              # noqa: BLE001 -- unreadable or stale
            rec, bad = None, f"{type(e).__name__}: {e}"
        if rec is not None:
            mv = dict(rec, source="sidecar")
            g = rec.get("git") or {}
            ver = {"fp": rec.get("fingerprint"), "commit": g.get("commit"), "dirty": g.get("dirty")}
            return mv, ver
        mv = {"source": "unknown"}
        if bad:
            mv["sidecar_rejected"] = bad
        name = Path(forecast_path).name
        grid = grid_of(shape, nz) if shape is not None else None
        path = eras_file(data_dirs)
        cycle = int(run_time.strftime("%Y%m%d%H"))
        era, how = era_of(grid["label"], cycle, name, path) if grid else (None, "grid unknown")
        mv.update({"source": "reconstructed" if era else "unknown",
                   "era": era, "era_basis": how, "grid": grid, "forecast_file": name,
                   "eras_file": path.name if path else None})
        return mv, {"fp": None, "era": era}
    except Exception as e:                  # noqa: BLE001 -- never fail a verification
        return {"source": "unknown", "error": f"{type(e).__name__}: {e}"}, {"fp": None}
