"""
Tests for the forecast version sidecar (src/run_version.py) and its use in
verify.py.

What must hold:
  * forecast.py's writer leaves a sidecar beside the forecast, and the file it
    writes is byte-for-byte the same arrays with or without versioning;
  * two runs of one configuration (different run dirs, output paths, deadlines,
    threads, times) share a fingerprint; changing an NWP_* switch or an option
    changes it, and operational variables (paths, threads) do not;
  * git missing or failing, an unwritable sidecar, a stale or corrupt sidecar:
    nothing raises;
  * verify.py puts the sidecar into run.json and a compact 'ver' into every
    match, and reconstructs an era (or says unknown) for runs without one.

Offline, numpy + stdlib. Run:  python src/test_run_version.py
"""
import json
import os
import subprocess
import sys
import tempfile
import time
from datetime import datetime
from pathlib import Path
from types import SimpleNamespace

import numpy as np
np.seterr(all="ignore")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE / "dynamics"))
sys.path.insert(0, str(HERE / "verification"))

import run_version as RV
import test_verify as TV          # its fake forecast and ASOS payload
import verify as V

results = []


def report(name, ok, detail):
    results.append(ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}\n        {detail}")


# A parsed forecast.py namespace, as production's moist 12 km product would have it.
PARSED = {"run_dir": None, "hours": 24, "output_every": 1.0, "core": "nh", "nh_backend": "c",
          "advection": "upwind3", "nh_physics": "step", "levels": 40, "threads": 26,
          "moist": True, "ice": False, "out": None, "init_balance": "exact-free",
          "edge_frames": None, "boundary_forecast": None, "deadline_min": 30.0,
          "output_dtype": "auto", "output_level": None, "relax_width": 15}


def fake_args(run_dir, out, deadline, threads, **over):
    d = dict(PARSED, run_dir=str(run_dir), out=str(out), deadline_min=deadline,
             threads=threads, edge_frames=str(Path(run_dir) / "gfs_edges"))
    d.update(over)
    a = SimpleNamespace(**d)
    a._parsed = dict(d)
    return a


def write_with_forecast_py(run_dir, out, deadline, threads, block_versioning=False):
    """Call forecast._write_forecast on a tiny fake run; return its exit code."""
    import forecast as F
    lev = SimpleNamespace(sigma=np.linspace(0.05, 0.95, 4), p_top=5000.0)
    terrain = np.zeros((6, 7))
    snaps = [(3600.0 * k, np.full((4, 6, 7), 1.0 * k), np.zeros((4, 6, 7)),
              np.full((4, 6, 7), 300.0), np.full((6, 7), 95000.0)) for k in (1, 2)]
    meta0 = {"lat": np.zeros(6), "lon": np.zeros(7), "run_time": np.array("2026-12-01T00")}
    args = fake_args(run_dir, out, deadline, threads)
    argv0 = sys.argv
    sys.argv = ["forecast.py", "--run-dir", str(run_dir), "--out", str(out),
                "--deadline-min", str(deadline), "--threads", str(threads), "--core", "nh"]
    saved = sys.modules.get("run_version")
    if block_versioning:
        sys.modules["run_version"] = None           # `import run_version` now raises
    try:
        return F._write_forecast(args, Path(run_dir), snaps, {"stopped": "completed", "wall_s": 1.0},
                                 lev, terrain, meta0, "observations")
    finally:
        sys.argv = argv0
        if block_versioning:
            sys.modules["run_version"] = saved


def npz_arrays(path):
    z = np.load(path, allow_pickle=False)
    return {k: z[k] for k in z.files if k != "wall_s"}


# ---------------------------------------------------------------------------
def test_sidecar_written_and_fingerprint_stable():
    with tempfile.TemporaryDirectory() as d:
        a = Path(d) / "x" / "tensors_3d" / "obs_20261201_00"
        b = Path(d) / "elsewhere" / "obs_20261201_06"
        a.mkdir(parents=True), b.mkdir(parents=True)
        ra = write_with_forecast_py(a, a / "forecast_nhm.npz", 30, 26)
        time.sleep(1.1)                              # a different timestamp
        rb = write_with_forecast_py(b, b / "forecast_nhm.npz", 17.5, 8)
        sa = json.loads((a / "forecast_nhm.version.json").read_text())
        sb = json.loads((b / "forecast_nhm.version.json").read_text())
        no_abs = not any((d in str(t)) for t in sa["argv"] + list(map(str, sa["args"].values())))
        ok = (ra == 0 and rb == 0 and sa["fingerprint"] == sb["fingerprint"]
              and sa["written_utc"] != sb["written_utc"] and sa["run_dir"] != sb["run_dir"]
              and sa["forecast_file"] == "forecast_nhm.npz" and sa["grid"]["nz"] == 4
              and sa["forecast_bytes"] == (a / "forecast_nhm.npz").stat().st_size
              and sa["args"]["edge_frames"] == "gfs_edges" and no_abs)
        report("forecast.py writer leaves a sidecar; fingerprint equal across paths, times, deadlines, threads",
               ok, f"fp {sa['fingerprint']} / {sb['fingerprint']}; written {sa['written_utc']} / "
                   f"{sb['written_utc']}; argv {sa['argv']}; no absolute paths: {no_abs}")


def test_forecast_file_unchanged_by_versioning():
    with tempfile.TemporaryDirectory() as d:
        a, b = Path(d) / "obs_20261201_00", Path(d) / "ref" / "obs_20261201_00"
        a.mkdir(parents=True), b.mkdir(parents=True)
        ra = write_with_forecast_py(a, a / "forecast.npz", 30, 26)
        rb = write_with_forecast_py(b, b / "forecast.npz", 30, 26, block_versioning=True)
        za, zb = npz_arrays(a / "forecast.npz"), npz_arrays(b / "forecast.npz")
        same = sorted(za) == sorted(zb) and all(np.array_equal(za[k], zb[k]) for k in za)
        ok = (ra == rb == 0 and same and (a / "forecast.version.json").exists()
              and not (b / "forecast.version.json").exists())
        report("forecast arrays identical with and without versioning; import failure is not fatal",
               ok, f"{len(za)} arrays compared, identical {same}; exit codes {ra}, {rb}; "
                   f"sidecar only where versioning ran")


def test_fingerprint_follows_switches_not_operations():
    base = {"NWP_DATA_ROOT": "/data5/pierce/AINWP/data", "NWP_12KM_MOIST": "1",
            "NWP_GFS_EDGES": "abs", "NWP_CAM_THREADS": "26", "PATH": "/usr/bin"}
    args = dict(PARSED, run_dir="/r/obs_20261201_00", out="/r/obs_20261201_00/forecast_nhm.npz")
    grid = {"label": "12km"}

    def fp(env, **over):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "forecast_nhm.npz"
            p.write_bytes(b"x")
            return RV.build(p, dict(args, **over), grid, argv=[], environ=env)["fingerprint"]

    f0 = fp(base)
    f_ops = fp(dict(base, NWP_DATA_ROOT="/elsewhere", NWP_CAM_THREADS="52", NWP_CBUILD="/tmp/cb"))
    f_switch = fp(dict(base, NWP_VOID_BLEND="300,600,0.5"))
    f_value = fp(dict(base, NWP_GFS_EDGES="ramp"))
    f_arg = fp(base, init_balance="exact")
    f_other = fp(dict(base, OMP_PLACES="cores"))
    ok = (f0 == f_ops == f_other and len({f0, f_switch, f_value, f_arg}) == 4)
    report("fingerprint changes with an NWP_* switch or an option, not with paths or threads",
           ok, f"base {f0}, operational {f_ops}, +NWP_VOID_BLEND {f_switch}, "
               f"NWP_GFS_EDGES=ramp {f_value}, --init-balance exact {f_arg}")


def test_git_failure_does_not_raise():
    with tempfile.TemporaryDirectory() as d:
        not_repo = RV.git_state(Path(d) / "no_such_repo")
        real_run = subprocess.run

        def broken(*a, **k):
            raise FileNotFoundError("git")
        subprocess.run = broken
        try:
            no_git = RV.git_state()
            p = Path(d) / "forecast.npz"
            p.write_bytes(b"x")
            out = RV.stamp(p, dict(PARSED), {"label": "12km"}, argv=[])
            rec = json.loads(out.read_text()) if out else {}
        finally:
            subprocess.run = real_run
        unwritable = RV.stamp(Path(d) / "missing_dir" / "forecast.npz", dict(PARSED), {"label": "12km"})
        RV.clear(Path(d) / "never_there.npz")
        ok = (not_repo == (None, None) and no_git == (None, None) and out is not None
              and rec.get("git") == {"commit": None, "dirty": None} and unwritable is None)
        report("git absent/failing gives null commit; an unwritable sidecar returns None, no raise",
               ok, f"not a repo {not_repo}; git missing {no_git}; sidecar git {rec.get('git')}; "
                   f"unwritable -> {unwritable}")


def test_git_state_of_a_real_repo():
    """Commit and dirty flag from a throw-away repo (skipped without a working git)."""
    try:
        if subprocess.run(["git", "--version"], capture_output=True, timeout=10).returncode != 0:
            raise OSError("git --version failed")
    except Exception as e:                       # noqa: BLE001
        print(f"  [SKIP] git state of a real repo\n        no working git here ({e})")
        return
    with tempfile.TemporaryDirectory() as d:
        g = ["git", "-C", d, "-c", "user.name=t", "-c", "user.email=t@t", "-c", "commit.gpgsign=false"]
        subprocess.run(["git", "init", "-q", d], check=True)
        (Path(d) / "a.py").write_text("x = 1\n")
        subprocess.run(g + ["add", "a.py"], check=True)
        subprocess.run(g + ["commit", "-q", "-m", "one"], check=True)
        head = subprocess.run(["git", "-C", d, "rev-parse", "--short", "HEAD"],
                              capture_output=True, text=True).stdout.strip()
        clean = RV.git_state(d)
        (Path(d) / "untracked.txt").write_text("scratch")
        untracked = RV.git_state(d)
        (Path(d) / "a.py").write_text("x = 2\n")
        dirty = RV.git_state(d)
    ok = clean == (head, False) and untracked == (head, False) and dirty == (head, True)
    report("git state: short commit; dirty only for modified tracked files", ok,
           f"HEAD {head}; clean {clean}; with untracked file {untracked}; modified {dirty}")


def test_verify_with_sidecar():
    with tempfile.TemporaryDirectory() as d:
        fc, root, paths = TV.prepared(d)
        sc = RV.stamp(fc, dict(PARSED), RV.grid_of((TV.NY, TV.NX), 20), argv=[])
        want = json.loads(sc.read_text())
        matches, _ = V.verify(fc, root, run_time=TV.RUN, report_only=True, verbose=False)
        meta = json.loads(paths["meta"].read_text())
        recs = [json.loads(l) for l in paths["matches"].read_text().splitlines() if l.strip()]
        vers = {json.dumps(r.get("ver"), sort_keys=True) for r in recs}
        mv = meta.get("model_version", {})
        ok = (len(recs) > 0 and mv.get("source") == "sidecar"
              and mv.get("fingerprint") == want["fingerprint"] and len(vers) == 1
              and recs[0]["ver"]["fp"] == want["fingerprint"] and "commit" in recs[0]["ver"])
        report("verify: run.json carries the sidecar, every match carries ver {fp, commit}",
               ok, f"{len(recs)} matches, ver {recs[0].get('ver') if recs else None}; "
                   f"run.json source {mv.get('source')}")


def test_verify_without_sidecar():
    old = os.environ.get("NWP_MODEL_ERAS")
    with tempfile.TemporaryDirectory() as d:
        label = RV.grid_of((TV.NY, TV.NX))["label"]          # the fake grid's label
        eras = Path(d) / "eras.csv"
        eras.write_text("grid,era,first_cycle,last_cycle,n_cycles,n_pairs,change\n"
                        f"{label},T1,2026090100,2026091018,1,1,test era\n")
        try:
            os.environ["NWP_MODEL_ERAS"] = str(eras)
            (Path(d) / "a").mkdir()
            fc, root, paths = TV.prepared(Path(d) / "a")
            V.verify(fc, root, run_time=TV.RUN, report_only=True, verbose=False)
            mv1 = json.loads(paths["meta"].read_text())["model_version"]
            rec1 = json.loads(paths["matches"].read_text().splitlines()[0])

            os.environ["NWP_MODEL_ERAS"] = str(Path(d) / "absent.csv")   # docs/ has no such grid
            (Path(d) / "b").mkdir()
            fc, root, paths = TV.prepared(Path(d) / "b")
            RV.sidecar_path(fc).write_text("{not json")                 # corrupt sidecar
            V.verify(fc, root, run_time=TV.RUN, report_only=True, verbose=False)
            mv2 = json.loads(paths["meta"].read_text())["model_version"]
            rec2 = json.loads(paths["matches"].read_text().splitlines()[0])
        finally:
            if old is None:
                os.environ.pop("NWP_MODEL_ERAS", None)
            else:
                os.environ["NWP_MODEL_ERAS"] = old
        ok = (mv1.get("source") == "reconstructed" and mv1.get("era") == "T1"
              and rec1.get("ver") == {"fp": None, "era": "T1"}
              and mv2.get("source") == "unknown" and "sidecar_rejected" in mv2
              and rec2.get("ver", {}).get("fp") is None)
        report("verify without a sidecar: era reconstructed from model_eras.csv, else unknown; corrupt sidecar not fatal",
               ok, f"with eras file: {mv1.get('source')} {mv1.get('era')} ({mv1.get('era_basis')}); "
                   f"without: {mv2.get('source')} ({mv2.get('era_basis')}; rejected: {mv2.get('sidecar_rejected', '')[:40]})")


def test_stale_sidecar_rejected():
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "forecast_nhm.npz"
        p.write_bytes(b"first attempt")
        RV.stamp(p, dict(PARSED), {"label": "12km"}, argv=[])
        p.write_bytes(b"rewritten, longer forecast")        # sidecar not rewritten
        mv, ver = RV.model_version(p, datetime(2026, 12, 1, 0), shape=(6, 7))
        ok = mv.get("source") != "sidecar" and "sidecar_rejected" in mv and ver.get("fp") is None
        report("a sidecar whose size no longer matches its forecast is not trusted",
               ok, f"source {mv.get('source')}; {mv.get('sidecar_rejected')}")


def test_era_lookup_on_the_real_table():
    path = RV.REPO / "docs" / "model_eras.csv"
    if not path.exists():
        report("era lookup on docs/model_eras.csv", False, "docs/model_eras.csv missing")
        return
    got = {
        "12km 2026111500 nhm": RV.era_of("12km", 2026111500, "forecast_nhm.npz", path),
        "12km 2026101500 dry": RV.era_of("12km", 2026101500, "forecast.npz", path),
        "12km 2026111500 dry": RV.era_of("12km", 2026111500, "forecast.npz", path),
        "12km 2026120100 nhm": RV.era_of("12km", 2026120100, "forecast_nhm.npz", path),
        "12km 2026100300 gap": RV.era_of("12km", 2026100300, "forecast.npz", path),
        "3km 2026110100": RV.era_of("3km", 2026110100, "forecast.npz", path),
    }
    want = {"12km 2026111500 nhm": "E6", "12km 2026101500 dry": "E2", "12km 2026111500 dry": None,
            "12km 2026120100 nhm": "E6", "12km 2026100300 gap": None, "3km 2026110100": "C4"}
    ok = all(got[k][0] == want[k] for k in want) and got["12km 2026120100 nhm"][1] == "after_table_end"
    report("era lookup: in range, after the table, dry 12 km after E4, gaps",
           ok, "; ".join(f"{k} -> {v[0]}" for k, v in got.items()))


def test_grid_labels():
    import config
    from analysis.geo import grid_shape              # the shapes ingest_obs.py builds
    g12 = RV.grid_of(grid_shape(config.DOMAIN, 12_000.0))
    g3 = RV.grid_of(grid_shape(config.DOMAIN, 3_000.0))
    ok = g12["label"] == "12km" and g3["label"] == "3km"
    report("grid label from the shape and the domain", ok,
           f"{g12['ny']}x{g12['nx']} -> {g12['label']} ({g12['dx_km']} km); "
           f"{g3['ny']}x{g3['nx']} -> {g3['label']} ({g3['dx_km']} km)")


if __name__ == "__main__":
    print("\nForecast version sidecar\n" + "=" * 66)
    for fn in (test_sidecar_written_and_fingerprint_stable,
               test_forecast_file_unchanged_by_versioning,
               test_fingerprint_follows_switches_not_operations,
               test_git_failure_does_not_raise,
               test_git_state_of_a_real_repo,
               test_verify_with_sidecar,
               test_verify_without_sidecar,
               test_stale_sidecar_rejected,
               test_era_lookup_on_the_real_table,
               test_grid_labels):
        try:
            fn()
        except Exception as e:
            report(fn.__name__, False, f"raised {type(e).__name__}: {e}")
    print("=" * 66)
    n = sum(results)
    print(f"{n}/{len(results)} passed\n")
    raise SystemExit(0 if n == len(results) else 1)
