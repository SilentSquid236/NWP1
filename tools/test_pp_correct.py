"""
Tests for tools/pp_correct.py (production output bias correction).

Run:  python tools/test_pp_correct.py

Each test builds a throw-away data root with synthetic verification
archives. The negative tests matter most: no correction without evidence,
a model change resets the state, a verification is never folded in twice,
and a run of another era is not corrected with this era's bias.
The exact equivalence with the PP1 backtest (90 replayed 3 km cycles, max
difference 0) was checked on 2026-12-01 with the real table; it needs the
PP1 artifacts and is recorded in docs/RESEARCH_LOG.md, not repeated here.
"""

import contextlib
import importlib.util
import io
import json
import os
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
results = []


def report(name, ok, detail=""):
    results.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"\n        {detail}" if detail else ""))


def fresh(eras_rows=None):
    """Import pp_correct against a new temporary data root."""
    root = Path(tempfile.mkdtemp(prefix="ppc_test_"))
    eras = root / "model_eras.csv"
    rows = eras_rows or [("3km", "C4", 2026102518), ("3km", "C5", 2026110612)]
    eras.write_text("grid,era,first_cycle,last_cycle,n_cycles,n_pairs,change\n" +
                    "".join(f"{g},{e},{c},,,,x\n" for g, e, c in rows))
    os.environ["NWP_DATA_ROOT"] = str(root)
    os.environ["NWP_MODEL_ERAS"] = str(eras)
    spec = importlib.util.spec_from_file_location("ppc_t", HERE / "pp_correct.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m, root


def write_cycle(root, stamp, bias, nst=30, fp=None, seed=0, var="DPT"):
    rng = np.random.default_rng(seed)
    d = root / "verification_3km" / stamp
    d.mkdir(parents=True, exist_ok=True)
    with open(d / "matches.jsonl", "w", newline="\n") as f:
        for s in range(nst):
            for lead in range(1, 25):
                ob = 270.0 + rng.normal()
                fc = ob + bias + 0.0 * rng.normal()
                for off, extra in ((5.0, 0.0), (25.0, 9.0)):     # nearest report must win
                    f.write(json.dumps(dict(station=f"S{s}", source="asos", variable=var,
                                            lead_hours=float(lead), forecast=fc + extra,
                                            observation=ob, time_offset_min=off)) + "\n")
    rj = {} if fp is None else {"model_version": {"source": "sidecar", "fingerprint": fp}}
    (d / "run.json").write_text(json.dumps(rj))


def quiet(m, argv):
    with contextlib.redirect_stdout(io.StringIO()) as so:
        rc = m.main(argv)
    return rc, so.getvalue()


def apply(m, root, stamp):
    rd = root / "tensors_3km" / f"obs_{stamp}"
    rd.mkdir(parents=True, exist_ok=True)
    quiet(m, ["apply", "--grid", "3km", "--cycle", stamp, "--run-dir", str(rd)])
    return json.loads((rd / "postproc.json").read_text())["corrections"][0]


def state(m):
    return json.loads(m.state_path(m.production()[0]).read_text())


print("tools/pp_correct.py")

# 1. the filter is the repository class
sys.path.insert(0, str(HERE.parent / "src" / "postproc"))
from bias_correction import KalmanBiasCorrector            # noqa: E402
m, root = fresh()
k = KalmanBiasCorrector(process_var=0.05, obs_var=1.0, max_correction=99, min_samples=1)
b, P, n = np.zeros(1), np.ones(1), np.zeros(1)
seq = [1.3, -0.2, 2.5, 0.7, 1.1, 3.0, -1.0]
for e in seq:
    k.update("x", e, 0.0)
    m.kf_update(b, P, n, np.array([e]), 0.05, 1.0)
report("same equations as KalmanBiasCorrector", abs(k.bias["x"] - b[0]) < 1e-12,
       f"class {k.bias['x']:.6f}  tool {b[0]:.6f}")

# 2. learns a planted domain bias, keyed by cycle hour; nearest report wins
m, root = fresh()
for day in range(10, 25):
    write_cycle(root, f"202611{day}_06", +1.5, seed=day)
    write_cycle(root, f"202611{day}_18", -0.8, seed=100 + day)
quiet(m, ["update"])
c06, c18 = apply(m, root, "20261126_06"), apply(m, root, "20261126_18")
o06 = np.array(c06["offset_by_lead"]); o18 = np.array(c18["offset_by_lead"])
report("planted 06Z +1.5 K and 18Z -0.8 K biases learned separately",
       np.all(np.abs(o06 - 1.5) < 0.05) and np.all(np.abs(o18 + 0.8) < 0.05),
       f"06Z mean {o06.mean():+.3f}, 18Z mean {o18.mean():+.3f} (+9 K far reports ignored)")
c00 = apply(m, root, "20261126_00")
report("no evidence for 00Z -> no correction", all(o is None for o in c00["offset_by_lead"]))

# 3. idempotent: a second update ingests nothing and changes nothing
s1 = state(m)
quiet(m, ["update"])
s2 = state(m)
report("second update folds nothing in twice", s1["b"] == s2["b"] and s1["n"] == s2["n"],
       f"n(06Z, lead 1) = {s2['n'][1][0]}")

# 4. too few stations -> that cycle does not count
m, root = fresh()
write_cycle(root, "20261110_06", 2.0, nst=10)
quiet(m, ["update"])
report("cycle with < 20 stations is not used", all(o is None for o in apply(m, root, "20261111_06")["offset_by_lead"]))

# 5. era change resets; unstamped -> stamped does not; fingerprint change does
m, root = fresh()
for day in range(1, 5):
    write_cycle(root, f"202611{day:02d}_06", 3.0, seed=day)          # C4
quiet(m, ["update"])
c = apply(m, root, "20261107_06")                                    # a C5 run
report("run of a new era is not corrected with the old era's bias",
       all(o is None for o in c["offset_by_lead"]), c.get("note", ""))
write_cycle(root, "20261107_06", 1.0, seed=7)                        # first C5 verification
quiet(m, ["update"])
s = state(m)
report("era change resets the state", s["era"] == "C5" and len(s["resets"]) == 1 and s["n"][1][0] == 1,
       f"resets {s['resets']}")
write_cycle(root, "20261108_06", 1.0, seed=8, fp="aaaaaaaaaaaa")
quiet(m, ["update"])
s = state(m)
report("first stamped run of the same era does not reset", len(s["resets"]) == 1 and s["fp"] == "aaaaaaaaaaaa"
       and s["n"][1][0] == 2)
write_cycle(root, "20261109_06", 1.0, seed=9, fp="bbbbbbbbbbbb")
quiet(m, ["update"])
s = state(m)
report("new model fingerprint resets", len(s["resets"]) == 2 and s["n"][1][0] == 1, f"fp {s['fp']}")

# 6. cap
m, root = fresh()
for day in range(10, 25):
    write_cycle(root, f"202611{day}_12", 9.0, seed=day)
quiet(m, ["update"])
o = apply(m, root, "20261126_12")["offset_by_lead"]
report("offset capped at 5 K", max(o) == 5.0, f"max offset {max(o)}")

# 7. live score uses the offsets written at forecast time
m, root = fresh()
for day in range(10, 16):
    write_cycle(root, f"202611{day}_06", 2.0, seed=day)
quiet(m, ["update"])
apply(m, root, "20261117_06")
write_cycle(root, "20261117_06", 2.0, seed=17)
quiet(m, ["update"])
rows = (root / "status" / "postproc_scores.csv").read_text().strip().split("\n")
last = dict(zip(rows[0].split(","), rows[-1].split(",")))
report("live score: raw vs corrected for the run that carried postproc.json",
       len(rows) == 2 and float(last["rmse_cor"]) < 0.2 * float(last["rmse_raw"]),
       f"cycle {last['cycle']}: RMSE raw {last['rmse_raw']} corrected {last['rmse_cor']}")
md = (root / "status" / "postproc.md").read_text()
report("status page written", md.startswith("# Output bias correction: live scores"))

print(f"\n{sum(results)}/{len(results)} passed")
sys.exit(0 if all(results) else 1)
