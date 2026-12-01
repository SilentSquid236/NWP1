#!/usr/bin/env python3
"""
Output bias correction in production: learn from verifications, correct new runs.

    python3 tools/pp_correct.py update            # after daily.sh verify
    python3 tools/pp_correct.py apply --grid 3km --cycle 2026-11-29T18 --run-dir DIR
    python3 tools/pp_correct.py status            # print the state, change nothing

WHAT SHIPS (test PP1, user decision 2026-12-01)
Only the arms in CORRECTORS with status 'production'. At present that is one:
3 km 2 m dewpoint, a domain-wide Kalman bias on (cycle hour, lead) with
q = 0.05, obs_var 1 K^2, min_samples 1, cap 5 K (PP1 held-out RMSE ratio
0.963, E5/C4 0.986, all five registered rules passed). 2 m T on both grids and
12 km dewpoint are being re-tested in PP1b; wind and MSLP did not help.
Adding an arm here is a model decision: it needs a passed, pre-registered test.

HOW IT WORKS
update  For every grid that has a production arm, read the verification
        archive (data/verification_3km/<cycle>/matches.jsonl for 3 km), take
        each cycle not yet ingested, oldest first, and:
          1. score it live: if that run's postproc.json exists (written at
             forecast time, so out of sample by construction), compare raw
             and corrected against the observations and append a row per
             arm to data/status/postproc_scores.csv;
          2. fold its errors into the arm's state (Kalman update, the same
             equations as src/postproc/bias_correction.KalmanBiasCorrector);
          3. reset the state first if the cycle belongs to a different model
             (era label from docs/model_eras.csv, or a different model-version
             fingerprint in run.json; a first stamped run after unstamped
             ones of the same era does not reset).
        Then write data/status/postproc.md (last 7 days, raw vs corrected).
apply   Write <run-dir>/postproc.json for one run: per production arm, the
        offset to subtract for every lead (null where the arm declines), the
        era, and which verified cycles the state had seen. It does not touch
        the forecast file; maps and other products apply the offset
        themselves (corrected = raw - offset). For a domain-wide arm the
        offset is the same at every grid point and station.

CAUSALITY. A cycle is verified only after its 24 h window plus 2 h latency,
at the verify cron slots (05:10, 11:10, 17:10, 23:10 UTC). The 3 km run that
apply follows finishes between those slots, so the state it reads is exactly
the PP1 backtest's production rule: cycle c' is usable for c iff the first
slot at or after c' + 26 h is no later than c + 2 h.

Observations only: every error is (forecast - ASOS observation). Corrections
are applied to OUTPUT only and never enter the model state. A failure here
never changes a forecast or a verification; daily.sh and cam_cycle.sh call it
with '|| true'.

stdlib + numpy only (server rule).
"""

import argparse
import csv
import datetime as dt
import json
import math
import os
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
DATA = Path(os.environ.get("NWP_DATA_ROOT", str(ROOT / "data")))

# One entry per corrector arm. 'status': production arms are applied and
# scored; anything else is ignored. Units are the archive's (K for DPT/TMP).
CORRECTORS = [
    dict(name="td3_dom", grid="3km", var="DPT", arm="DOM", q=0.05, obs_var=1.0,
         min_samples=1, cap=5.0, min_stations=20, status="production",
         test="PP1 (pp1_predictions.txt md5 f136eef2a8eae825b913528c55b4cd21)"),
]

ARCHIVE = {"12km": "verification", "3km": "verification_3km"}
SCHEMA = 1


# ---------------------------------------------------------------------------
# small helpers
# ---------------------------------------------------------------------------
def utcnow():
    return dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat()


def stamp_of(cycle):
    """'2026-11-29T18' or '20261129_18' or 2026112918 -> '20261129_18'."""
    s = str(cycle).replace("-", "").replace(":", "").replace("T", "_")
    if "_" not in s and len(s) == 10:
        s = s[:8] + "_" + s[8:]
    if len(s) != 11 or s[8] != "_" or not (s[:8] + s[9:]).isdigit():
        raise ValueError(f"bad cycle {cycle!r}")
    return s


def cycle_hour(stamp):
    return int(stamp[9:11])


def atomic_write(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=str(path.parent), prefix=path.name + ".")
    with os.fdopen(fd, "w", newline="\n") as f:
        f.write(text)
    os.replace(tmp, path)


def log(msg):
    print(f"[pp_correct {utcnow()}] {msg}", flush=True)


# ---------------------------------------------------------------------------
# eras
# ---------------------------------------------------------------------------
def load_eras(path=None):
    """[(grid, era, first_cycle_int)] sorted; empty if the table is missing."""
    cands = [path] if path else [os.environ.get("NWP_MODEL_ERAS"),
                                 str(ROOT / "docs" / "model_eras.csv"),
                                 str(DATA / "model_eras.csv")]
    for p in cands:
        if p and Path(p).is_file():
            with open(p, newline="") as f:
                rows = [(r["grid"], r["era"], int(r["first_cycle"]))
                        for r in csv.DictReader(f)]
            return sorted(rows, key=lambda r: (r[0], r[2]))
    return []


def era_of(eras, grid, stamp):
    c = int(stamp.replace("_", ""))
    e = None
    for g, name, first in eras:
        if g == grid and c >= first:
            e = name
    return e


def model_key(eras, grid, stamp, run_json):
    """(era label, fingerprint or None) for a verified cycle."""
    fp = None
    mv = (run_json or {}).get("model_version") or {}
    if isinstance(mv, dict):
        fp = mv.get("fingerprint") or mv.get("fp")
        if fp is None and isinstance(mv.get("ver"), dict):
            fp = mv["ver"].get("fp")
    return era_of(eras, grid, stamp), fp


def same_model(state, era, fp):
    if state.get("era") != era:
        return False
    if state.get("fp") and fp and state["fp"] != fp:
        return False
    return True


# ---------------------------------------------------------------------------
# the filter (same equations as src/postproc/bias_correction.py)
# ---------------------------------------------------------------------------
def kf_update(b, P, n, e, q, R):
    """In place, for every key where e is finite.
    predict P += q*R; K = P/(P+R); b += K*(e-b); P = (1-K)*P; n += 1."""
    m = np.isfinite(e)
    Pp = P + q * R
    K = Pp / (Pp + R)
    b[m] += K[m] * (e[m] - b[m])
    P[m] = (1.0 - K[m]) * Pp[m]
    n[m] += 1


def new_state(spec, era=None, fp=None):
    shape = (4, 24)                     # cycle hour index (00/06/12/18) x lead
    return dict(schema=SCHEMA, name=spec["name"], spec=spec, era=era, fp=fp,
                b=np.zeros(shape).tolist(), P=np.full(shape, spec["obs_var"]).tolist(),
                n=np.zeros(shape, int).tolist(), ingested={}, resets=[],
                created=utcnow(), updated=None)


def state_path(spec):
    return DATA / "postproc" / f"state_{spec['name']}.json"


def load_state(spec):
    p = state_path(spec)
    if p.is_file():
        try:
            s = json.loads(p.read_text())
            if s.get("schema") == SCHEMA and s.get("name") == spec["name"]:
                s["spec"] = spec
                return s
            log(f"{p.name}: schema/name mismatch, starting fresh")
        except ValueError as e:
            log(f"{p.name}: unreadable ({e}), starting fresh")
    return new_state(spec)


def save_state(spec, s):
    s["updated"] = utcnow()
    atomic_write(state_path(spec), json.dumps(s, indent=1))


def offsets(spec, s, chour):
    """Offsets to subtract per lead 1..24 (None where the arm declines)."""
    h = chour // 6
    b = np.asarray(s["b"])[h]
    n = np.asarray(s["n"])[h]
    out = []
    for l in range(24):
        out.append(None if n[l] < spec["min_samples"] else
                   float(np.clip(b[l], -spec["cap"], spec["cap"])))
    return out, n.astype(int).tolist()


# ---------------------------------------------------------------------------
# verification archive
# ---------------------------------------------------------------------------
def read_pairs(matches_path, var):
    """{(station, lead): (fc, ob)} for one variable, ASOS only, the report
    nearest the valid time (as scratch/pp/pp_extract.py does)."""
    best = {}
    with open(matches_path) as f:
        for line in f:
            if f'"{var}"' not in line:
                continue
            try:
                r = json.loads(line)
            except ValueError:
                continue
            if r.get("source") != "asos" or r.get("variable") != var:
                continue
            fc, ob = r.get("forecast"), r.get("observation")
            if fc is None or ob is None:
                continue
            try:
                fc, ob = float(fc), float(ob)
                lead = int(round(float(r.get("lead_hours", -1))))
                off = abs(float(r.get("time_offset_min") or 0.0))
            except (TypeError, ValueError):
                continue
            if not (math.isfinite(fc) and math.isfinite(ob)) or not 1 <= lead <= 24:
                continue
            key = (r.get("station"), lead)
            if key not in best or off < best[key][2]:
                best[key] = (fc, ob, off)
    return {k: v[:2] for k, v in best.items()}


def lead_means(pairs, min_stations):
    """Domain-mean error per lead (index 0..23); NaN below min_stations."""
    s = np.zeros(24)
    c = np.zeros(24)
    for (_, lead), (fc, ob) in pairs.items():
        s[lead - 1] += fc - ob
        c[lead - 1] += 1
    with np.errstate(invalid="ignore", divide="ignore"):
        m = s / c
    m[c < min_stations] = np.nan
    return m, c.astype(int)


def run_dir_of(grid, stamp):
    sub = "tensors_3km" if grid == "3km" else "tensors_3d"
    return DATA / sub / f"obs_{stamp}"


# ---------------------------------------------------------------------------
# live scoring
# ---------------------------------------------------------------------------
SCORE_COLS = ["cycle", "grid", "name", "var", "era", "n", "n_corrected",
              "bias_raw", "rmse_raw", "bias_cor", "rmse_cor", "scored_utc"]


def score_cycle(spec, stamp, pairs, post):
    """One score row if this run has a postproc.json entry for the arm."""
    ent = next((c for c in (post or {}).get("corrections", [])
                if c.get("name") == spec["name"]), None)
    if ent is None:
        return None
    offs = ent.get("offset_by_lead") or [None] * 24
    er, ec, nc = [], [], 0
    for (_, lead), (fc, ob) in pairs.items():
        o = offs[lead - 1]
        er.append(fc - ob)
        if o is None:
            ec.append(fc - ob)
        else:
            ec.append(fc - o - ob)
            nc += 1
    if not er:
        return None
    er, ec = np.array(er), np.array(ec)
    return dict(cycle=stamp, grid=spec["grid"], name=spec["name"], var=spec["var"],
                era=ent.get("era"), n=len(er), n_corrected=nc,
                bias_raw=round(float(er.mean()), 4), rmse_raw=round(float(np.sqrt((er ** 2).mean())), 4),
                bias_cor=round(float(ec.mean()), 4), rmse_cor=round(float(np.sqrt((ec ** 2).mean())), 4),
                scored_utc=utcnow())


def append_scores(rows):
    if not rows:
        return
    p = DATA / "status" / "postproc_scores.csv"
    p.parent.mkdir(parents=True, exist_ok=True)
    new = not p.is_file()
    with open(p, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=SCORE_COLS, lineterminator="\n")
        if new:
            w.writeheader()
        for r in rows:
            w.writerow(r)


def summary_md(days=7):
    p = DATA / "status" / "postproc_scores.csv"
    lines = ["# Output bias correction: live scores", "",
             f"Written {utcnow()} by tools/pp_correct.py. Raw vs corrected, scored on",
             "ASOS after each run's window closed; the correction was fixed when the",
             "run was made, so these are out-of-sample scores.", ""]
    if not p.is_file():
        return "\n".join(lines + ["No scored cycles yet.", ""])
    with open(p, newline="") as f:
        rows = list(csv.DictReader(f))
    cut = (dt.datetime.now(dt.timezone.utc) - dt.timedelta(days=days)).strftime("%Y%m%d_%H")
    lines += [f"Cycles from {cut} on.", "",
              "| arm | var | cycles | pairs | bias raw | bias corr | RMSE raw | RMSE corr | ratio |",
              "|---|---|---|---|---|---|---|---|---|"]
    for name in sorted({r["name"] for r in rows}):
        rr = [r for r in rows if r["name"] == name and r["cycle"] >= cut]
        if not rr:
            continue
        n = np.array([float(r["n"]) for r in rr])
        br = np.array([float(r["bias_raw"]) for r in rr])
        bc = np.array([float(r["bias_cor"]) for r in rr])
        mr = np.array([float(r["rmse_raw"]) for r in rr]) ** 2
        mc = np.array([float(r["rmse_cor"]) for r in rr]) ** 2
        N = n.sum()
        rraw, rcor = math.sqrt((n * mr).sum() / N), math.sqrt((n * mc).sum() / N)
        lines.append(f"| {name} | {rr[0]['var']} | {len(rr)} | {int(N)} | {(n * br).sum() / N:+.2f} | "
                     f"{(n * bc).sum() / N:+.2f} | {rraw:.2f} | {rcor:.2f} | {rcor / rraw:.3f} |")
    return "\n".join(lines + [""])


# ---------------------------------------------------------------------------
# commands
# ---------------------------------------------------------------------------
def production():
    return [c for c in CORRECTORS if c.get("status") == "production"]


def cmd_update(args):
    eras = load_eras(args.eras)
    if not eras:
        log("no model_eras.csv found; era changes will be detected by fingerprint only")
    all_scores = []
    for spec in production():
        vdir = DATA / ARCHIVE[spec["grid"]]
        if not vdir.is_dir():
            log(f"{spec['name']}: no archive {vdir}")
            continue
        s = load_state(spec)
        todo = sorted(d.name for d in vdir.iterdir()
                      if d.is_dir() and len(d.name) == 11 and d.name not in s["ingested"]
                      and (d / "matches.jsonl").is_file())
        if args.since:
            todo = [t for t in todo if t >= stamp_of(args.since)]
        n_in = 0
        for stamp in todo:
            try:
                rj = json.loads((vdir / stamp / "run.json").read_text())
            except (OSError, ValueError):
                rj = {}
            era, fp = model_key(eras, spec["grid"], stamp, rj)
            if era is None and fp is None:
                s["ingested"][stamp] = "skipped: no era"
                continue
            pairs = read_pairs(vdir / stamp / "matches.jsonl", spec["var"])
            # 1. live score (before this cycle enters the state)
            try:
                post = json.loads((run_dir_of(spec["grid"], stamp) / "postproc.json").read_text())
            except (OSError, ValueError):
                post = None
            row = score_cycle(spec, stamp, pairs, post)
            if row:
                all_scores.append(row)
            # 2. model change -> cold start
            if s["era"] is None and not s["ingested"]:
                s["era"], s["fp"] = era, fp
            elif not same_model(s, era, fp):
                log(f"{spec['name']}: model changed at {stamp} ({s['era']}/{s['fp']} -> {era}/{fp}); reset")
                keep = s["ingested"]
                resets = s.get("resets", []) + [dict(at=stamp, old=[s["era"], s["fp"]], new=[era, fp])]
                s = new_state(spec, era, fp)
                s["ingested"], s["resets"] = keep, resets
            elif fp and not s.get("fp"):
                s["fp"] = fp
            # 3. Kalman update on (cycle hour, lead)
            m, cnt = lead_means(pairs, spec["min_stations"])
            h = cycle_hour(stamp) // 6
            b, P, n = (np.asarray(s[k], float) for k in ("b", "P", "n"))
            bh, Ph, nh = b[h].copy(), P[h].copy(), n[h].copy()
            kf_update(bh, Ph, nh, m, spec["q"], spec["obs_var"])
            b[h], P[h], n[h] = bh, Ph, nh
            s["b"], s["P"], s["n"] = b.tolist(), P.tolist(), n.astype(int).tolist()
            s["ingested"][stamp] = f"{utcnow()} leads={int(np.isfinite(m).sum())} pairs={int(cnt.sum())}"
            n_in += 1
        save_state(spec, s)
        log(f"{spec['name']}: ingested {n_in} new cycle(s); era {s['era']} fp {s['fp']}")
    append_scores(all_scores)
    atomic_write(DATA / "status" / "postproc.md", summary_md())
    return 0


def cmd_apply(args):
    stamp = stamp_of(args.cycle)
    eras = load_eras(args.eras)
    out = dict(schema=SCHEMA, created_utc=utcnow(), cycle=stamp, grid=args.grid,
               how="corrected = raw - offset_by_lead[lead-1]; null = no correction; "
                   "a domain-wide arm uses the same offset at every grid point and station",
               corrections=[])
    for spec in production():
        if spec["grid"] != args.grid:
            continue
        s = load_state(spec)
        era = era_of(eras, spec["grid"], stamp)
        ent = dict(name=spec["name"], var=spec["var"], arm=spec["arm"], test=spec["test"],
                   q=spec["q"], min_samples=spec["min_samples"], cap=spec["cap"],
                   state_era=s.get("era"), state_fp=s.get("fp"), era=era,
                   ingested_through=max(s["ingested"]) if s["ingested"] else None,
                   n_ingested=len(s["ingested"]))
        if s.get("era") is not None and era is not None and s["era"] != era:
            ent["offset_by_lead"] = [None] * 24
            ent["n_by_lead"] = [0] * 24
            ent["note"] = "state belongs to another era; no correction until this era is verified"
        else:
            ent["offset_by_lead"], ent["n_by_lead"] = offsets(spec, s, cycle_hour(stamp))
        out["corrections"].append(ent)
    run_dir = Path(args.run_dir)
    atomic_write(run_dir / "postproc.json", json.dumps(out, indent=1))
    offs = [o for c in out["corrections"] for o in c["offset_by_lead"] if o is not None]
    log(f"wrote {run_dir / 'postproc.json'}: {len(out['corrections'])} arm(s), "
        f"{len(offs)} lead offsets" + (f", range {min(offs):+.2f}..{max(offs):+.2f}" if offs else ""))
    return 0


def cmd_status(args):
    for spec in production():
        s = load_state(spec)
        b, n = np.asarray(s["b"]), np.asarray(s["n"])
        print(f"{spec['name']} ({spec['grid']} {spec['var']} {spec['arm']}): era {s['era']} fp {s['fp']}, "
              f"{len(s['ingested'])} cycles ingested, resets {len(s.get('resets', []))}")
        for h in range(4):
            print(f"  {h * 6:02d}Z  n {int(n[h].min())}-{int(n[h].max())}  bias " +
                  " ".join(f"{x:+.2f}" for x in b[h]))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--eras", help="model_eras.csv (default: $NWP_MODEL_ERAS, docs/, data/)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    u = sub.add_parser("update")
    u.add_argument("--since", help="ignore archive cycles before this one")
    a = sub.add_parser("apply")
    a.add_argument("--grid", required=True, choices=sorted(ARCHIVE))
    a.add_argument("--cycle", required=True)
    a.add_argument("--run-dir", required=True)
    sub.add_parser("status")
    args = ap.parse_args(argv)
    return {"update": cmd_update, "apply": cmd_apply, "status": cmd_status}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
