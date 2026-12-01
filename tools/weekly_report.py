#!/usr/bin/env python3
"""
Weekly systematic-error report: extract the verification table, then report.

    python3 tools/weekly_report.py            # cron, once a week (Monday 05:40 UTC)

1. tools/pp_extract.py rebuilds data/postproc/extract/pp_{12km,3km}.npz from
   the verification archives (read-only on them; about 4 min, one core).
2. tools/error_report.py writes, per grid, the current era over the last
   7 days and over the whole era:
       data/status/error_report_<grid>.md / .json        (last 7 days)
       data/status/error_report_<grid>_era.md / .json    (whole current era)
The report only PROPOSES tests. Nothing here changes a model setting.
A failed step is logged and the next one still runs; the exit status is the
first failure. stdlib only (the two tools need numpy).
"""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = Path(os.environ.get("NWP_DATA_ROOT", str(ROOT / "data")))
PY = sys.executable or "python3"


def run(cmd):
    print("+", " ".join(str(c) for c in cmd), flush=True)
    return subprocess.run([str(c) for c in cmd]).returncode


def main():
    out = DATA / "postproc" / "extract"
    status = DATA / "status"
    status.mkdir(parents=True, exist_ok=True)
    eras = ROOT / "docs" / "model_eras.csv"
    rc_all = run([PY, ROOT / "tools" / "pp_extract.py", out])
    if rc_all:
        return rc_all
    for grid in ("12km", "3km"):
        table = out / f"pp_{grid}.npz"
        for tag, extra in (("", ["--days", "7"]), ("_era", ["--days", "0"])):
            rc = run([PY, ROOT / "tools" / "error_report.py", table, "--eras", eras,
                      "--grid", grid, *extra,
                      "--out", status / f"error_report_{grid}{tag}.md",
                      "--json", status / f"error_report_{grid}{tag}.json"])
            rc_all = rc_all or rc
    return rc_all


if __name__ == "__main__":
    sys.exit(main())
