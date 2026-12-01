#!/usr/bin/env python3
"""pp_extract.py -- compact training table from NWP1 verification archives.
Read-only on the archives. stdlib + numpy. One obs per (cycle, station, variable, lead):
the report nearest the valid time. Also builds a per-cycle configuration fingerprint
from the cycle logs, and the server commit active when the cycle started (git reflog).
usage: python3 tools/pp_extract.py OUTDIR
Reads $NWP_DATA_ROOT (default <repo>/data). Writes OUTDIR/pp_12km.npz, pp_3km.npz,
pp_meta.json. About 4 min and ~85 MB for the archive of 2026-12-01. First used as
scratch/pp/pp_extract.py (md5 1502f41af10b47de4cbdd14ee5828366) for tests PP1/PP1b
and the error report; tools/weekly_report.py runs it once a week.
"""
import os, sys, json, re, hashlib, subprocess, datetime as dt
import numpy as np
from array import array

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.environ.get("NWP_DATA_ROOT", ROOT + "/data")
LOGS = DATA + "/logs"
if len(sys.argv) != 2:
    sys.exit(__doc__)
OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
VARS = ["TMP", "DPT", "UGRD", "VGRD", "PMSL", "APCP1H"]
VI = {v: i for i, v in enumerate(VARS)}

def reflog():
    out = subprocess.run(["git", "-C", ROOT, "reflog", "--date=iso-strict", "--format=%h %gd"],
                         capture_output=True, text=True).stdout
    ev = []
    for line in out.splitlines():
        m = re.match(r"(\w+) HEAD@\{([^}]+)\}", line)
        if m:
            t = dt.datetime.fromisoformat(m.group(2)).astimezone(dt.timezone.utc).replace(tzinfo=None)
            ev.append((t, m.group(1)))
    return sorted(ev)

REF = reflog()
def commit_at(t):
    c = None
    for tt, h in REF:
        if tt <= t: c = h
    return c

KEYS = ("grid", "vertical", "core", "initialisation", "moisture", "driving frames",
        "boundaries", "relaxation", "sponge", "nested in", "init edges")
def norm(line):
    k, _, v = line.strip().partition(":")
    k = k.strip(); v = v.strip()
    if k == "initialisation":
        m = re.search(r"\(([^)]*)\)", v); v = m.group(1) if m else v
    elif k == "core":
        v = v.split(";")[0]
    elif k == "moisture":
        v = v.split(";")[0]
    elif k == "driving frames":
        v = re.sub(r"/\S+", "", v)
    elif k == "nested in":
        v = os.path.basename(v.split()[0]) + " " + re.sub(r"^\S+\s*", "", v)
    elif k in ("boundaries",):
        pass
    return k + ": " + v

def section(lines, start_pat):
    out, on = [], False
    for l in lines:
        if l.startswith("==="):
            if on: break
            on = bool(re.match(start_pat, l))
            continue
        if on: out.append(l)
    return out

def keylines(sec):
    keep = []
    for l in sec:
        k = l.strip().split(":")[0].strip()
        if k in KEYS: keep.append(norm(l))
    return keep

def read(p):
    try:
        with open(p, errors="replace") as f: return f.read().splitlines()
    except OSError:
        return None

def fingerprint(grid, stamp, fc_base):
    feats = ["verified=" + fc_base]
    cyc = read(f"{LOGS}/cycle_{stamp}.log")
    cam = read(f"{LOGS}/cam_{stamp}.log")
    src12 = cyc if cyc is not None else cam
    if src12 is not None:
        allt = "\n".join(src12)
        m = re.search(r"void blend\s*:\s*(\S+)", allt)
        feats.append("void_blend=" + (m.group(1).rstrip(",") if m else "none"))
        m = re.search(r"GFS edges: .* mode (\w+)", allt)
        feats.append("gfs_edges=" + (m.group(1) if m else "none"))
    if grid == "12km":
        if cyc is None:
            return feats + ["log=missing"], "missing"
        pat = r"=== moist 12 km forecast" if fc_base == "forecast_nhm.npz" else r"=== forecast\b"
        sec = section(cyc, pat)
        feats += keylines(sec) if sec else ["section=missing"]
        if cyc and cam is None: pass
    else:
        if cam is None:
            return feats + ["log=missing"], "missing"
        sec = section(cam, r"=== 3 km forecast")
        feats += keylines(sec) if sec else ["section=missing"]
        if "moist" in (cam[0] if cam else ""): feats.append("cam_header=moist")
    return feats, "ok"

def extract(grid, vdir):
    cycles = sorted(d for d in os.listdir(vdir) if re.fullmatch(r"\d{8}_\d{2}", d))
    stations = {}; st_meta = []
    cols = {"cyc": array("q"), "st": array("i"), "var": array("b"), "lead": array("b"), "fc": array("d"), "ob": array("d"), "off": array("f")}
    meta = []
    for stamp in cycles:
        p = f"{vdir}/{stamp}/matches.jsonl"
        try:
            rj = json.load(open(f"{vdir}/{stamp}/run.json"))
        except Exception:
            rj = {}
        fc_base = os.path.basename(rj.get("forecast", "") or "?")
        best = {}
        nlines = 0
        try:
            f = open(p)
        except OSError:
            meta.append({"cycle": stamp, "grid": grid, "status": "no matches"}); continue
        with f:
            for line in f:
                nlines += 1
                try: r = json.loads(line)
                except ValueError: continue
                if r.get("source") != "asos": continue
                v = r.get("variable")
                if v not in VI: continue
                fc, ob = r.get("forecast"), r.get("observation")
                if fc is None or ob is None: continue
                lead = int(round(float(r.get("lead_hours", -1))))
                off = abs(float(r.get("time_offset_min") or 0.0))
                s = r.get("station")
                key = (s, v, lead)
                if key not in best or off < best[key][2]:
                    best[key] = (float(fc), float(ob), off, r.get("lat"), r.get("lon"), r.get("station_elev_m"))
        ci = int(stamp.replace("_", ""))
        for (s, v, lead), (fc, ob, off, la, lo, el) in best.items():
            if s not in stations:
                stations[s] = len(st_meta); st_meta.append([s, la, lo, el])
            cols["cyc"].append(ci); cols["st"].append(stations[s]); cols["var"].append(VI[v])
            cols["lead"].append(lead); cols["fc"].append(fc); cols["ob"].append(ob); cols["off"].append(off)
        t0 = dt.datetime.strptime(stamp, "%Y%m%d_%H")
        feats, fstat = fingerprint(grid, stamp, fc_base)
        fp = hashlib.sha1("\n".join(feats).encode()).hexdigest()[:10]
        meta.append({"cycle": stamp, "grid": grid, "status": "ok", "n_lines": nlines, "n_kept": len(best),
                     "forecast": fc_base, "commit": commit_at(t0 + dt.timedelta(minutes=105)),
                     "fp": fp, "fp_status": fstat, "features": feats,
                     "n_matches_runjson": rj.get("n_matches"), "written": rj.get("written")})
        print(grid, stamp, nlines, len(best), fp, flush=True)
    np.savez_compressed(f"{OUT}/pp_{grid}.npz",
        cycle=np.array(cols["cyc"], np.int64), station=np.array(cols["st"], np.int32),
        var=np.array(cols["var"], np.int8), lead=np.array(cols["lead"], np.int8),
        fc=np.array(cols["fc"], np.float32), ob=np.array(cols["ob"], np.float32),
        off_min=np.array(cols["off"], np.float32),
        st_id=np.array([m[0] for m in st_meta]), st_lat=np.array([m[1] if m[1] is not None else np.nan for m in st_meta], np.float32),
        st_lon=np.array([m[2] if m[2] is not None else np.nan for m in st_meta], np.float32),
        st_elev=np.array([m[3] if m[3] is not None else np.nan for m in st_meta], np.float32),
        var_names=np.array(VARS))
    return meta

meta = extract("12km", DATA + "/verification") + extract("3km", DATA + "/verification_3km")
json.dump({"reflog": [(t.isoformat() + "Z", h) for t, h in REF], "cycles": meta},
          open(f"{OUT}/pp_meta.json", "w"), indent=1)
print("DONE", flush=True)
