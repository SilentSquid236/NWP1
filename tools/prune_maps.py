#!/usr/bin/env python3
"""Delete map/viewer folders of old cycles on the school server (user decision 2026-12-01: keep 2 weeks).

Only folders named exactly ``maps`` directly inside ``<data>/tensors_3km/obs_YYYYMMDD_HH/`` and
``<data>/tensors_3d/obs_YYYYMMDD_HH/`` are removed, and only when the cycle time in the folder
name is more than --days old. Forecasts, analyses, observations and verification are never
touched. Maps are derived products: src/make_maps.py redraws a cycle's maps from its
forecast file (~10 min on 2 CPUs for 3 km). The wx site keeps its own copies under its own
retention; this script never contacts it.

    python tools/prune_maps.py --dry-run     # list what would go, with sizes
    python tools/prune_maps.py               # delete; one line per folder in data/logs/prune_maps.log
"""
import argparse
import os
import re
import shutil
import sys
from datetime import datetime, timedelta, timezone

STAMP = re.compile(r"^obs_(\d{8})_(\d{2})$")


def tree_bytes(path):
    n = 0
    for dp, dn, fn in os.walk(path):
        for f in fn:
            try:
                n += os.lstat(os.path.join(dp, f)).st_size
            except OSError:
                pass
    return n


def candidates(data, days, now):
    cut = now - timedelta(days=days)
    for grid in ("tensors_3km", "tensors_3d"):
        base = os.path.join(data, grid)
        if not os.path.isdir(base):
            continue
        for name in sorted(os.listdir(base)):
            m = STAMP.match(name)
            if not m:
                continue
            cycle = datetime.strptime(m.group(1) + m.group(2), "%Y%m%d%H").replace(tzinfo=timezone.utc)
            maps = os.path.join(base, name, "maps")
            if cycle >= cut or os.path.islink(maps) or not os.path.isdir(maps):
                continue
            real = os.path.realpath(maps)
            if real != os.path.join(os.path.realpath(base), name, "maps"):
                continue                              # never follow a link out of the tree
            yield grid, name, cycle, maps


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", default=os.environ.get("NWP_DATA_ROOT", "/data5/pierce/AINWP/data"))
    ap.add_argument("--days", type=float, default=14)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    if a.days < 7:
        sys.exit("refusing --days < 7")
    now = datetime.now(timezone.utc)
    logp = os.path.join(a.data, "logs", "prune_maps.log")
    log = None if a.dry_run else open(logp, "a")
    tot = {"tensors_3km": [0, 0], "tensors_3d": [0, 0]}
    for grid, name, cycle, maps in candidates(a.data, a.days, now):
        b = tree_bytes(maps)
        tot[grid][0] += 1; tot[grid][1] += b
        if a.dry_run:
            print(f"would delete {grid}/{name}/maps  {b/1e6:8.0f} MB")
            continue
        shutil.rmtree(maps)
        log.write(f"{now:%FT%TZ} deleted {grid}/{name}/maps {b} bytes\n"); log.flush()
    verb = "would free" if a.dry_run else "freed"
    for grid, (n, b) in tot.items():
        print(f"{grid}: {n} maps folders, {verb} {b/1e9:.1f} GB (cycles older than {a.days:g} days)")


if __name__ == "__main__":
    main()
