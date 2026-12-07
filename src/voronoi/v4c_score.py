"""
Test V4c, C3 and C4 (v4c_predictions.txt, md5 67b9c9af): Voronoi forecasts
against the production dry 12 km on the same cycles, matched pairs only.

    python v4c_score.py CONTROL_ARCHIVE VORONOI_ARCHIVE [--json OUT]

Each archive is a verify.py --archive root (one <YYYYMMDD_HH>/matches.jsonl
per cycle). A pair is the same cycle, station, variable, valid time and
lead, surface observations only (pressure None). RMSE of 2 m T (TMP), 10 m
u and v (UGRD, VGRD) and MSLP (PMSL), over all stations and over stations
inside the 1.5 km box (42.829864-44.115425 N, 80.221209-75.493747 W).
"""
import argparse
import json
from pathlib import Path

import numpy as np

BOX = (42.829864, -80.221209, 44.115425, -75.493747)
VARS = ("TMP", "UGRD", "VGRD", "PMSL")


def load(root):
    out = {}
    for f in sorted(Path(root).glob("*/matches.jsonl")):
        cyc = f.parent.name
        for line in open(f):
            line = line.strip()
            if not line:
                continue
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            if r.get("pressure") is not None or r.get("variable") not in VARS:
                continue
            key = (cyc, r["station"], r["variable"], r["time"], r["lead_hours"])
            out[key] = r
    return out


def rmse(e):
    e = np.asarray(e, float)
    return float(np.sqrt(np.mean(e ** 2))) if e.size else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("control")
    ap.add_argument("voronoi")
    ap.add_argument("--json", default=None)
    a = ap.parse_args()
    C, V = load(a.control), load(a.voronoi)
    keys = sorted(set(C) & set(V))
    res = {"pairs": len(keys), "control_only": len(set(C) - set(V)),
           "voronoi_only": len(set(V) - set(C)), "cycles": sorted({k[0] for k in keys})}
    for region in ("all", "box"):
        for var in VARS + ("WIND",):
            vs = ("UGRD", "VGRD") if var == "WIND" else (var,)
            sel = [k for k in keys if k[2] in vs]
            if region == "box":
                sel = [k for k in sel
                       if BOX[0] <= C[k]["lat"] <= BOX[2] and BOX[1] <= C[k]["lon"] <= BOX[3]]
            ec = [C[k]["error"] for k in sel]
            ev = [V[k]["error"] for k in sel]
            rc, rv = rmse(ec), rmse(ev)
            res[f"{region}_{var}"] = dict(n=len(sel), rmse_production=rc, rmse_voronoi=rv,
                                          ratio=rv / rc if rc else float("nan"),
                                          bias_production=float(np.mean(ec)) if ec else float("nan"),
                                          bias_voronoi=float(np.mean(ev)) if ev else float("nan"))
    print(f"pairs {res['pairs']} (control only {res['control_only']}, voronoi only "
          f"{res['voronoi_only']}), cycles {len(res['cycles'])}")
    print(f"{'region':>6} {'var':>5} {'n':>7} {'RMSE prod':>10} {'RMSE vor':>10} {'ratio':>7} "
          f"{'bias prod':>10} {'bias vor':>10}")
    for region in ("all", "box"):
        for var in VARS + ("WIND",):
            r = res[f"{region}_{var}"]
            print(f"{region:>6} {var:>5} {r['n']:>7} {r['rmse_production']:10.3f} "
                  f"{r['rmse_voronoi']:10.3f} {r['ratio']:7.3f} {r['bias_production']:+10.3f} "
                  f"{r['bias_voronoi']:+10.3f}")
    if a.json:
        Path(a.json).write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
