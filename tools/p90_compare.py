"""
Test P90 part 2: how far apart are the two arms' forecasts?  For every cycle
run by p90_job.sh, the rms and max difference (tref - level_mean) of each
field the two forecast.npz files share, by output hour, next to the rms of
the field's own change from the first output (a scale for the difference).

    python p90_compare.py SCRATCH_P90_DIR
"""
import sys
from pathlib import Path

import numpy as np

d = Path(sys.argv[1])
rows = {}
for f0 in sorted((d / "level_mean").glob("*/forecast.npz")):
    f1 = d / "tref" / f0.parent.name / "forecast.npz"
    if not f1.exists():
        continue
    a, b = np.load(f0, allow_pickle=True), np.load(f1, allow_pickle=True)
    for k in a.files:
        if k not in b.files:
            continue
        x, y = np.asarray(a[k]), np.asarray(b[k])
        if x.dtype.kind != "f" or x.shape != y.shape or x.ndim < 3:
            continue
        diff = np.sqrt(np.nanmean((y - x) ** 2))
        dmax = np.nanmax(np.abs(y - x))
        change = np.sqrt(np.nanmean((x[-1] - x[0]) ** 2))
        rows.setdefault(k, []).append((f0.parent.name, diff, dmax, change))

print(f"{'field':>12} {'cycle':>12} {'rms diff':>10} {'max diff':>10} {'rms change f00->end':>20}")
for k, rr in rows.items():
    for c, r, m, ch in rr:
        print(f"{k:>12} {c:>12} {r:10.3g} {m:10.3g} {ch:20.3g}")
