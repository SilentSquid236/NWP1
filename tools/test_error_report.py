#!/usr/bin/env python3
"""Tests for tools/error_report.py on synthetic tables with known answers.

    python3 tools/test_error_report.py
"""
import json
import os
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import error_report as er  # noqa: E402

PASS = []
VARS = ["TMP", "DPT", "UGRD", "VGRD", "PMSL", "APCP1H"]


def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}  {detail}")


def make_table(seed=1, days=14, nst=20, plant=None, drop_cycle=None, drop_frac=0.0,
               missing_cycle=None, pmsl_pa=True, day_sd=0.3, row_sd=1.0):
    """
    Synthetic pp table: days x 4 cycles from 2026-11-01 00Z, leads 1..24,
    nst stations. Error = day-shared noise (sd day_sd) + row noise (sd row_sd),
    plus plant(var, cycle_hour, lead, station, day) -> extra error.
    """
    rng = np.random.default_rng(seed)
    lat = rng.uniform(38.0, 46.5, nst).astype(np.float32)
    lon = rng.uniform(-81.0, -67.0, nst).astype(np.float32)
    elev = rng.uniform(0.0, 800.0, nst).astype(np.float32)
    cycles = []
    for d in range(days):
        for h in (0, 6, 12, 18):
            c = 2026110100 + (d // 30) * 0 + d * 100 + h
            cycles.append(c)
    cycles = [c for c in cycles if c != missing_cycle]
    cols = {k: [] for k in ("cycle", "station", "var", "lead", "fc", "ob", "off_min")}
    day_noise = {}
    for c in cycles:
        day = c // 100
        for vi, v in enumerate(VARS[:5]):
            if (day, v) not in day_noise:
                day_noise[(day, v)] = rng.normal(0.0, day_sd)
            n = nst * 24
            st = np.repeat(np.arange(nst), 24)
            lead = np.tile(np.arange(1, 25), nst)
            base = {"TMP": 280.0, "DPT": 272.0, "UGRD": 3.0, "VGRD": -2.0, "PMSL": 1015.0}[v]
            ob = base + rng.normal(0.0, 3.0, n)
            err = day_noise[(day, v)] + rng.normal(0.0, row_sd, n)
            if plant is not None:
                err = err + np.array([plant(v, c % 100, l, s, day) for l, s in zip(lead, st)])
            fc = ob + err
            if v == "PMSL" and pmsl_pa:
                fc, ob = fc * 100.0, ob * 100.0
            keep = np.ones(n, bool)
            if c == drop_cycle:
                keep = rng.random(n) > drop_frac
            cols["cycle"].append(np.full(keep.sum(), c, np.int64))
            cols["station"].append(st[keep].astype(np.int32))
            cols["var"].append(np.full(keep.sum(), vi, np.int8))
            cols["lead"].append(lead[keep].astype(np.int8))
            cols["fc"].append(fc[keep].astype(np.float32))
            cols["ob"].append(ob[keep].astype(np.float32))
            cols["off_min"].append(np.full(keep.sum(), 5.0, np.float32))
    tab = {k: np.concatenate(v) for k, v in cols.items()}
    tab.update(st_id=np.array([f"S{i:02d}" for i in range(nst)]), st_lat=lat, st_lon=lon,
               st_elev=elev, var_names=np.array(VARS))
    return tab


def write(root, tab, name="pp_12km.npz", eras=None):
    path = os.path.join(root, name)
    np.savez(path, **tab)
    ep = os.path.join(root, "model_eras.csv")
    with open(ep, "w", newline="\n") as fh:
        fh.write("grid,era,first_cycle,last_cycle,n_cycles,n_pairs,change\n")
        for row in (eras or [("12km", "X1", 2026100100, 2026103118, "old"),
                             ("12km", "X2", 2026110100, 2026111418, "test era")]):
            fh.write(",".join(str(x) for x in row) + "\n")
    return path, ep


PROBLEMS = """# Problem register
## Status vocabulary
# OPEN
## P-86 \u2014 The deep-soil temperature is set from the cycle-time air temperature, so the 2 m error depends on when the run started

**Category** B \u00b7 **Status** OPEN

**Symptom.** The mean 2 m T error depends on the cycle hour far more than on the lead.

## P-97 \u2014 Cycle-hour 2 m temperature soil error fixed long ago

**Category** B \u00b7 **Status** FIXED

**Symptom.** 2 m temperature soil cycle-hour warm cold error (fixed; must not be linked).

## P-88 \u2014 GFS edges: a sea-level pressure shock in the first hour and a -1 hPa bias

**Symptom.** MSLP is low near the edges during the first hour.

# FIXED
## P-10 \u2014 The 2 m temperature cycle hour soil bug

**Symptom.** Old 2 m temperature soil cycle-hour problem.
"""


def run(root, tab, extra=(), name="pp_12km.npz"):
    path, ep = write(root, tab, name)
    pp = os.path.join(root, "PROBLEMS.md")
    with open(pp, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(PROBLEMS)
    out = os.path.join(root, "r.md")
    js = os.path.join(root, "r.json")
    rc = er.main([path, "--eras", ep, "--days", "7", "--out", out, "--json", js,
                  "--problems", pp, "--boot", "400", "--seed", "7", *extra])
    return rc, open(out, encoding="utf-8").read(), json.load(open(js))


def flagged(js, key, dim=None, stratum=None):
    return [f for f in js["flags"] if f["key"] == key and (dim is None or f["dim"] == dim)
            and (stratum is None or f["stratum"] == stratum)]


def main():
    # 1. planted cycle-hour bias: +1.5 K on 18Z runs only
    with tempfile.TemporaryDirectory() as root:
        tab = make_table(plant=lambda v, ch, l, s, d: 1.5 if (v == "TMP" and ch == 18) else 0.0)
        rc, md, js = run(root, tab)
        f18 = flagged(js, "TMP", "cycle hour", "18Z")
        check("planted 18Z T bias is flagged", rc == 0 and len(f18) == 1,
              f"{f18[0]['bias']:+.3f} K" if f18 else "not flagged")
        check("its bias is near the planted 1.5 K", f18 and abs(f18[0]["bias"] - 1.5) < 0.3)
        others = [f for f in flagged(js, "TMP", "cycle hour") if f["stratum"] != "18Z"]
        check("other cycle hours are not flagged", not others, str([f["stratum"] for f in others]))
        check("window-wide T (+0.375 K, below threshold) is not a station flag",
              not js["stations"].get("TMP"), f"{len(js['stations'].get('TMP', []))} stations")
        check("mechanism class is soil/surface initialisation",
              f18 and f18[0]["mechanism"] == "soil/surface initialisation")
        check("problem link is P-86 by keyword (FIXED entries ignored)",
              "P-86" in md and "P-10" not in md)
        check("a FIXED status inside the OPEN section is not linked", "P-97" not in md)
        check("an entry with no status line in the OPEN section counts as open",
              [p["id"] for p in er.read_problems(os.path.join(root, "PROBLEMS.md"))] == ["P-86", "P-88"])
        check("the report says links are keyword matches", "keyword match" in md)
        check("P-numbers in proposed tests carry their status", "P-86 [OPEN]" in md)
        check("default era is the era of the latest cycle (X2)", js["meta"]["era"] == "X2")
        check("previous window of the same era is compared",
              js["previous_overall"] is not None and "2026110100 .. 2026110718" in js["meta"]["prev_label"],
              js["meta"]["prev_label"])
        check("only the requested outputs were written",
              sorted(os.listdir(root)) == sorted(["PROBLEMS.md", "model_eras.csv", "pp_12km.npz",
                                                  "r.json", "r.md"]))

    # 2. pure noise: nothing flagged
    with tempfile.TemporaryDirectory() as root:
        rc, md, js = run(root, make_table(seed=2))
        nst = sum(len(v) for v in js["stations"].values())
        check("pure noise flags no stratum cell", len(js["flags"]) == 0, f"{len(js['flags'])} flags")
        check("pure noise flags no station", nst == 0, f"{nst} stations")
        check("report says nothing met the rule", "No pattern met the flag rule" in md)

    # 3. one wild day does not make a systematic pattern (same-sign rule)
    with tempfile.TemporaryDirectory() as root:
        # quiet background (day-shared sd 0.05 K) so that only the wild day carries a
        # signal; with sd 0.3 K some seeds put +0.3..+1.1 K on four other days, which
        # is a real day-level signal, not the case under test
        tab = make_table(seed=3, day_sd=0.05,
                         plant=lambda v, ch, l, s, d: 8.0 if (v == "DPT" and d == 20261112) else 0.0)
        rc, md, js = run(root, tab)
        r = js["overall"]["DPT"]
        check("a single +8 K day lifts the window mean above threshold", r["bias"] > 0.5,
              f"{r['bias']:+.2f}")
        check("but it is not flagged (held on 1 of 7 days)", not flagged(js, "DPT", "lead band"),
              f"held {js['strata']['lead band']['DPT']['1-6 h']['held']:.2f}")

    # 4. low-count and missing cycles
    with tempfile.TemporaryDirectory() as root:
        tab = make_table(seed=4, drop_cycle=2026111206, drop_frac=0.8, missing_cycle=2026111312)
        rc, md, js = run(root, tab)
        low = [c["cycle"] for c in js["health"]["low_cycles"]]
        check("low-count cycle detected", low == [2026111206], str(low))
        check("missing cycle detected", js["health"]["missing_cycles"] == [2026111312],
              str(js["health"]["missing_cycles"]))
        check("health appears in the markdown", "2026111206" in md and "2026111312" in md)

    # 5. PMSL Pa -> hPa
    with tempfile.TemporaryDirectory() as root:
        tab = make_table(seed=5, plant=lambda v, ch, l, s, d: 1.0 if v == "PMSL" else 0.0,
                         pmsl_pa=True)
        rc, md, js = run(root, tab)
        b = js["overall"]["PMSL"]["bias"]
        check("PMSL in Pa is reported in hPa (+1 hPa planted)", abs(b - 1.0) < 0.3, f"{b:+.3f} hPa")
        check("its RMSE is in hPa too", 0.5 < js["overall"]["PMSL"]["rmse"] < 3.0,
              f"{js['overall']['PMSL']['rmse']:.3f}")
        check("PMSL +1 hPa is flagged", flagged(js, "PMSL", "lead band"))
        check("hPa input is not divided again",
              abs(er.pmsl_to_hpa(np.array([1013.0]))[0] - 1013.0) < 1e-9
              and abs(er.pmsl_to_hpa(np.array([101300.0]))[0] - 1013.0) < 1e-9)

    # 6. wind: speed and vector come from paired U and V
    s = {"cyc": np.array([2026110100] * 2), "st": np.array([0, 0]), "lead": np.array([1, 2]),
         "e": np.zeros(2)}
    tab = {"var_names": VARS, "var": np.array([2, 2, 3, 3], np.int8),
           "cycle": np.array([2026110100] * 4, np.int64), "station": np.zeros(4, np.int32),
           "lead": np.array([1, 2, 1, 2], np.int8),
           "fc": np.array([3.0, 3.0, 6.0, 6.0], np.float32), "ob": np.array([3.0, 3.0, 4.0, 4.0], np.float32),
           "off_min": np.zeros(4, np.float32)}
    smp, _ = er.build_samples(tab, np.ones(4, bool))
    check("vector error is 2 m/s", np.allclose(smp["VEC"]["e"], 2.0))
    check("speed error is |(3,6)| - |(3,4)|", np.allclose(smp["SPD"]["e"], np.hypot(3, 6) - 5.0))

    # 7. solar elevation: local noon vs night at 75 W
    se = er.sin_solar_elevation(np.array([42.0, 42.0]), np.array([-75.0, -75.0]),
                                np.array(["2026-11-15T17", "2026-11-15T05"], dtype="datetime64[h]"))
    check("17Z at 75 W is day, 05Z is night", se[0] > 0.3 and se[1] < -0.3, f"{se}")

    # 8. the bootstrap is seedable
    with tempfile.TemporaryDirectory() as root:
        tab = make_table(seed=6)
        _, _, a = run(root, tab)
        _, _, b = run(root, tab)
        check("same seed gives the same CI", a["overall"]["TMP"]["ci"] == b["overall"]["TMP"]["ci"])

    print(f"\n{sum(PASS)}/{len(PASS)} passed")
    return 0 if all(PASS) else 1


if __name__ == "__main__":
    sys.exit(main())
