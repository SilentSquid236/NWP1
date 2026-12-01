#!/usr/bin/env python3
"""
Weekly systematic-error report: where and when the model is reliably wrong.

    python3 tools/error_report.py data/pp/pp_12km.npz --eras data/pp/model_eras.csv \
        --grid 12km --days 7 --out report.md [--json report.json]

INPUT. A verification training table pp_<grid>.npz written by
scratch/pp/pp_extract.py (one row per cycle, station, variable and lead: the
ASOS report nearest the valid time; keys cycle, station, var, lead, fc, ob,
off_min, st_id, st_lat, st_lon, st_elev, var_names), and model_eras.csv
(grid, era, first_cycle, last_cycle, ...). Observations only: nothing here
scores the model against model output.

WHAT IT DOES. For 2 m temperature (TMP), 2 m dewpoint (DPT), the 10 m wind
(U, V, speed, and the vector error) and sea-level pressure (PMSL, reported
in hPa) it computes bias (forecast - observation), RMSE and MAE, stratified
by lead band, cycle hour, cycle hour x lead band, day/night (solar elevation
at the station at the valid time), station elevation band, a coarse lat/lon
box, and distance from the lateral edge of the domain. It lists the stations
with the largest persistent bias, checks the health of the input, compares
this window with the previous window of the same era, and writes a
'proposed test' for every flagged pattern.

IT ONLY PROPOSES. It reads the table, the era list and docs/PROBLEMS.md and
writes the report files named on the command line. It never changes a model
setting, a forecast option or any file in the repository.

SIGNIFICANCE. Errors at different stations on the same day are correlated
(one weather regime moves all of them), so rows and stations are not
independent samples. Confidence intervals are therefore a day-block
bootstrap: the days (UTC date of the cycle start) are resampled with
replacement, every row of a chosen day comes along, and the 2.5-97.5 %
percentiles of the resampled bias form the 95 % interval (Efron 1979;
block resampling for dependent data, Kunsch 1989). The day blocks are
treated as independent, which they are only approximately (a 24 h forecast
from 18Z reaches into the next day), so the intervals are somewhat narrow.
The same resampled days are used for every stratum, which makes the
contrast of a stratum against the window-wide bias a paired comparison.

A pattern is flagged 'systematic' only if all of these hold:
  1. its 95 % interval excludes zero;
  2. |bias| >= the practical threshold (0.5 K, 0.5 m/s, 0.5 hPa by default);
  3. it held on most days: on at least --min-held (default 0.70) of the
     days with data the daily mean error has the sign of the bias AND at
     least --held-frac (default 0.5) of the threshold, and there are at
     least --min-days (default 4) days with data. (Sign alone is not
     enough: a near-zero day has a random sign, and one wild day plus six
     near-zero days passed a sign-only rule in the unit test.)
Stations use the same rule with --station-held (default 0.80).

Solar elevation uses the declination of Cooper (1969) and ignores the
equation of time (up to 16 min), exactly as src/dynamics/diurnal.py does,
so 'day' and 'night' mean the same thing here as in the model.

Problem-register links are keyword matches on the titles and symptoms of the
OPEN entries in docs/PROBLEMS.md, and the report says so: a match is a
pointer to read, not a diagnosis.

Server rule: standard library and NumPy only.
"""
import argparse
import csv
import datetime as dt
import hashlib
import json
import math
import os
import re
import sys
import warnings
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
VERSION = "error_report 1.0 (2026-12-01)"

# Production domain (= config.DOMAIN); the 3 km nest covers the same box.
DOMAIN = (37.0, 47.5, -82.0, -66.0)          # lat_min, lat_max, lon_min, lon_max

SCALARS = ["TMP", "DPT", "UGRD", "VGRD", "SPD", "PMSL"]
ALL_KEYS = SCALARS + ["VEC"]
LABEL = {"TMP": "2 m T", "DPT": "2 m Td", "UGRD": "10 m U", "VGRD": "10 m V",
         "SPD": "10 m wind speed", "VEC": "10 m vector wind", "PMSL": "MSLP"}
UNIT = {"TMP": "K", "DPT": "K", "UGRD": "m/s", "VGRD": "m/s", "SPD": "m/s",
        "VEC": "m/s", "PMSL": "hPa"}
THRESH = {"TMP": 0.5, "DPT": 0.5, "UGRD": 0.5, "VGRD": 0.5, "SPD": 0.5, "PMSL": 0.5}
# Gross-error limits (|fc - ob|): rows beyond them are blow-ups or bad reports,
# excluded and counted in the data-health section.
GROSS = {"TMP": 25.0, "DPT": 30.0, "UGRD": 30.0, "VGRD": 30.0, "PMSL": 40.0}

LEAD_BANDS = [(1, 6), (7, 12), (13, 18), (19, 24)]
ELEV_EDGES = [200.0, 500.0]
ELEV_NAMES = ["<200 m", "200-500 m", ">500 m"]
EDGE_EDGES = [100.0, 250.0]                  # km from the nearest lateral edge
EDGE_NAMES = ["<100 km from edge", "100-250 km", ">250 km (interior)"]
REGION_LAT = [37.0, 40.5, 44.0, 47.5]
REGION_LON = [-82.0, -78.0, -74.0, -70.0, -66.0]

DIMS = ["lead band", "cycle hour", "cycle hour x lead band", "day/night",
        "elevation band", "region", "edge distance"]


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------

def cycle_to_dt64(cyc):
    """YYYYMMDDHH integers -> datetime64[h]."""
    cyc = np.asarray(cyc, dtype=np.int64)
    u, inv = np.unique(cyc, return_inverse=True)
    t = np.array([np.datetime64(f"{c // 1000000:04d}-{c // 10000 % 100:02d}-"
                                f"{c // 100 % 100:02d}T{c % 100:02d}", "h") for c in u])
    return t[inv] if len(u) else np.array([], dtype="datetime64[h]")


def load_table(path):
    z = np.load(path)
    tab = {k: z[k] for k in z.files}
    tab["var_names"] = [str(v) for v in tab["var_names"]]
    tab["st_id"] = [str(s) for s in tab["st_id"]]
    return tab


def read_eras(path, grid):
    rows = []
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            if r["grid"] == grid:
                rows.append({"era": r["era"], "first": int(r["first_cycle"]),
                             "last": int(r["last_cycle"]), "change": r.get("change", "")})
    rows.sort(key=lambda r: r["first"])
    return rows


def era_of(cycles, eras):
    """Era name per cycle; the latest era is open-ended (new cycles join it)."""
    out = np.full(len(cycles), "", dtype=object)
    for i, e in enumerate(eras):
        hi = np.iinfo(np.int64).max if i == len(eras) - 1 else e["last"]
        m = (cycles >= e["first"]) & (cycles <= hi)
        out[m] = e["era"]
    out[out == ""] = "unassigned"
    return out


def read_problems(path):
    """
    Open entries of docs/PROBLEMS.md: [{id, title, text}] (text = symptom).

    An entry is open if its own status line says OPEN (the rule of
    tools/problem.py: the first word after **Status**); an entry with no
    status line counts as open only if it sits in the '# OPEN' section.
    Entries can sit in the OPEN section with a FIXED status (P-78, P-89 on
    2026-12-01), so the section alone is not enough.
    """
    try:
        txt = Path(path).read_text(encoding="utf-8")
    except OSError:
        return []
    sections = [(m.start(), m.group(1).strip()) for m in re.finditer(r"^# (?!#)(.*)$", txt, re.M)]
    out, seen = [], set()
    for m in re.finditer(r"^## (P-\d+)\s*[\u2014\-]+\s*(.*)$", txt, re.M):
        pid, title = m.group(1), m.group(2).strip()
        nxt = re.search(r"^#{1,2} ", txt[m.end():], re.M)
        body = txt[m.end(): m.end() + nxt.start()] if nxt else txt[m.end():]
        st = re.search(r"\*\*Status\*\*\s+([A-Z]+)", body)
        sec = [name for pos, name in sections if pos < m.start()]
        is_open = st.group(1) == "OPEN" if st else (bool(sec) and sec[-1].startswith("OPEN"))
        if not is_open or pid in seen:
            continue
        seen.add(pid)
        sm = re.search(r"\*\*Symptom\.?\*\*(.*?)(?:\n\n|$)", body, re.S)
        sym = sm.group(1) if sm else body[:600]
        out.append({"id": pid, "title": title, "text": sym.strip()})
    return out


def problem_status(path):
    """{P-number: status word} for every entry of the register (tools/problem.py rule)."""
    try:
        txt = Path(path).read_text(encoding="utf-8")
    except OSError:
        return {}
    out = {}
    for m in re.finditer(r"^## (P-\d+)\b", txt, re.M):
        nxt = re.search(r"^#{1,2} ", txt[m.end():], re.M)
        body = txt[m.end(): m.end() + nxt.start()] if nxt else txt[m.end():]
        st = re.search(r"\*\*Status\*\*\s+([A-Z]+)", body)
        out.setdefault(m.group(1), st.group(1) if st else "?")
    return out


def annotate(text, statuses):
    """Tag each P-number in generated text with its current register status."""
    return re.sub(r"\b(P-\d+)\b(?! \[)",
                  lambda m: f"{m.group(1)} [{statuses[m.group(1)]}]" if m.group(1) in statuses
                  else m.group(1), text)


# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------

def sin_solar_elevation(lat_deg, lon_deg, t64):
    """sin(solar elevation); Cooper (1969) declination, no equation of time."""
    t64 = np.asarray(t64, dtype="datetime64[m]")
    year0 = t64.astype("datetime64[Y]")
    doy = (t64.astype("datetime64[D]") - year0.astype("datetime64[D]")).astype(np.int64) + 1
    hours = (t64 - t64.astype("datetime64[D]")).astype(np.int64) / 60.0
    dec = np.radians(23.45) * np.sin(2.0 * np.pi * (284 + doy) / 365.0)
    lat = np.radians(np.asarray(lat_deg, dtype=float))
    omega = np.radians(15.0 * (hours + np.asarray(lon_deg, dtype=float) / 15.0 - 12.0))
    return np.sin(lat) * np.sin(dec) + np.cos(lat) * np.cos(dec) * np.cos(omega)


def edge_distance_km(lat, lon, domain=DOMAIN):
    lat0, lat1, lon0, lon1 = domain
    lat = np.asarray(lat, dtype=float)
    lon = np.asarray(lon, dtype=float)
    dy = np.minimum(lat - lat0, lat1 - lat) * 111.2
    dx = np.minimum(lon - lon0, lon1 - lon) * 111.2 * np.cos(np.radians(lat))
    return np.minimum(dx, dy)


def region_names():
    names = []
    for i in range(len(REGION_LAT) - 1):
        for j in range(len(REGION_LON) - 1):
            names.append(f"{REGION_LAT[i]:g}-{REGION_LAT[i + 1]:g}N "
                         f"{-REGION_LON[j]:g}-{-REGION_LON[j + 1]:g}W")
    return names


def region_index(lat, lon):
    i = np.clip(np.searchsorted(REGION_LAT, lat, side="right") - 1, 0, len(REGION_LAT) - 2)
    j = np.clip(np.searchsorted(REGION_LON, lon, side="right") - 1, 0, len(REGION_LON) - 2)
    return (i * (len(REGION_LON) - 1) + j).astype(np.int64)


def region_on_edge(name):
    """True if the lat/lon box touches the domain boundary."""
    lat, lon = name.split(" ")
    la = [float(x) for x in lat[:-1].split("-")]
    lo = [-float(x) for x in lon[:-1].split("-")]
    return (la[0] <= DOMAIN[0] or la[1] >= DOMAIN[1]
            or min(lo) <= DOMAIN[2] or max(lo) >= DOMAIN[3])


# ---------------------------------------------------------------------------
# Samples
# ---------------------------------------------------------------------------

def pmsl_to_hpa(x, units="auto"):
    """Pa -> hPa. 'auto' converts when the values are clearly in Pa."""
    x = np.asarray(x, dtype=np.float64)
    if units == "hPa":
        return x
    if units == "Pa" or (units == "auto" and len(x) and np.nanmedian(np.abs(x)) > 2000.0):
        return x / 100.0
    return x


def build_samples(tab, keep, pmsl_units="auto", max_offset=None):
    """
    Per variable key: dict(cyc, st, lead, e[, du, dv]) for the rows in mask
    `keep`. SPD and VEC come from U and V rows of the same cycle, station and
    lead. Returns (samples, excluded) where excluded counts gross errors and
    off-time reports per variable.
    """
    vn = tab["var_names"]
    keep = keep.copy()
    excluded = {}
    if max_offset is not None:
        off = keep & (tab["off_min"] > max_offset)
        excluded["off_time"] = int(off.sum())
        keep &= ~off
    raw = {}
    for name in ["TMP", "DPT", "UGRD", "VGRD", "PMSL"]:
        if name not in vn:
            continue
        m = keep & (tab["var"] == vn.index(name))
        fc = tab["fc"][m].astype(np.float64)
        ob = tab["ob"][m].astype(np.float64)
        if name == "PMSL":
            fc, ob = pmsl_to_hpa(fc, pmsl_units), pmsl_to_hpa(ob, pmsl_units)
        e = fc - ob
        good = np.isfinite(e) & (np.abs(e) <= GROSS[name])
        excluded[name] = int((~good).sum())
        raw[name] = {"cyc": tab["cycle"][m][good].astype(np.int64),
                     "st": tab["station"][m][good].astype(np.int64),
                     "lead": tab["lead"][m][good].astype(np.int64),
                     "e": e[good], "fc": fc[good], "ob": ob[good]}
    samples = {k: {kk: raw[k][kk] for kk in ("cyc", "st", "lead", "e")} for k in raw}
    if "UGRD" in raw and "VGRD" in raw:
        u, v = raw["UGRD"], raw["VGRD"]
        ku = (u["cyc"] * 100000 + u["st"]) * 100 + u["lead"]
        kv = (v["cyc"] * 100000 + v["st"]) * 100 + v["lead"]
        _, iu, iv = np.intersect1d(ku, kv, assume_unique=True, return_indices=True)
        base = {"cyc": u["cyc"][iu], "st": u["st"][iu], "lead": u["lead"][iu]}
        sf = np.hypot(u["fc"][iu], v["fc"][iv])
        so = np.hypot(u["ob"][iu], v["ob"][iv])
        samples["SPD"] = dict(base, e=sf - so)
        du, dv = u["e"][iu], v["e"][iv]
        samples["VEC"] = dict(base, e=np.hypot(du, dv), du=du, dv=dv)
    return samples, excluded


class Context:
    """Station attributes, day index and the shared bootstrap weights of one window."""

    def __init__(self, tab, cycles, nboot, seed, domain=DOMAIN):
        self.tab = tab
        self.cycles = np.unique(cycles)
        self.days = np.unique(self.cycles // 100)
        self.nday = len(self.days)
        lat, lon = tab["st_lat"].astype(float), tab["st_lon"].astype(float)
        elev = tab["st_elev"].astype(float)
        self.st_elev_band = np.searchsorted(ELEV_EDGES, elev, side="right")
        self.st_region = region_index(lat, lon)
        self.st_edge_km = edge_distance_km(lat, lon, domain)
        self.st_edge_band = np.searchsorted(EDGE_EDGES, self.st_edge_km, side="right")
        rng = np.random.default_rng(seed)
        idx = rng.integers(0, max(self.nday, 1), size=(nboot, max(self.nday, 1)))
        w = np.zeros((nboot, max(self.nday, 1)))
        for b in range(nboot):
            w[b] = np.bincount(idx[b], minlength=max(self.nday, 1))
        self.wt = w.T                         # (days, nboot) multiplicities

    def day_index(self, cyc):
        return np.searchsorted(self.days, cyc // 100)

    def labels(self, dim, s):
        """(label per row, label names) for one stratification dimension."""
        if dim == "lead band":
            return (s["lead"] - 1) // 6, [f"{a}-{b} h" for a, b in LEAD_BANDS]
        if dim == "cycle hour":
            return (s["cyc"] % 100) // 6, ["00Z", "06Z", "12Z", "18Z"]
        if dim == "cycle hour x lead band":
            return ((s["cyc"] % 100) // 6) * 4 + (s["lead"] - 1) // 6, \
                [f"{h:02d}Z {a}-{b} h" for h in (0, 6, 12, 18) for a, b in LEAD_BANDS]
        if dim == "day/night":
            t = cycle_to_dt64(s["cyc"]) + s["lead"].astype("timedelta64[h]")
            sin_e = sin_solar_elevation(self.tab["st_lat"][s["st"]],
                                        self.tab["st_lon"][s["st"]], t)
            return (sin_e <= 0.0).astype(np.int64), ["day", "night"]
        if dim == "elevation band":
            return self.st_elev_band[s["st"]], ELEV_NAMES
        if dim == "region":
            return self.st_region[s["st"]], region_names()
        if dim == "edge distance":
            return self.st_edge_band[s["st"]], EDGE_NAMES
        if dim == "station":
            return s["st"], self.tab["st_id"]
        raise ValueError(dim)


# ---------------------------------------------------------------------------
# Statistics
# ---------------------------------------------------------------------------

def _sums(lab, day, nlab, nday, w):
    return np.bincount(lab * nday + day, weights=w, minlength=nlab * nday).reshape(nlab, nday)


def score(ctx, s, lab, nlab, key, min_day_rows=1, held_frac=0.5):
    """
    Bias, RMSE, MAE per label with day-block bootstrap CIs. Returns a list of
    dicts, one per label, plus the window-wide row ('ALL') as the last item.
    """
    nday = ctx.nday
    if len(s["cyc"]) == 0 or nday == 0:
        return []
    day = ctx.day_index(s["cyc"])
    vec = key == "VEC"
    e = s["e"]
    c = _sums(lab, day, nlab, nday, None)
    if vec:
        ex, ey = _sums(lab, day, nlab, nday, s["du"]), _sums(lab, day, nlab, nday, s["dv"])
        e2 = _sums(lab, day, nlab, nday, s["du"] ** 2 + s["dv"] ** 2)
        ae = _sums(lab, day, nlab, nday, e)
        es = None
    else:
        es = _sums(lab, day, nlab, nday, e)
        e2 = _sums(lab, day, nlab, nday, e * e)
        ae = _sums(lab, day, nlab, nday, np.abs(e))
    # window-wide row appended as label nlab
    c = np.vstack([c, c.sum(0)])
    e2 = np.vstack([e2, e2.sum(0)])
    ae = np.vstack([ae, ae.sum(0)])
    if vec:
        ex, ey = np.vstack([ex, ex.sum(0)]), np.vstack([ey, ey.sum(0)])
    else:
        es = np.vstack([es, es.sum(0)])
    n = c.sum(1)
    with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        rmse = np.sqrt(e2.sum(1) / n)
        mae = ae.sum(1) / n
        if vec:
            mx, my = ex.sum(1) / n, ey.sum(1) / n
            bias = np.hypot(mx, my)
            ci = np.full((len(n), 2), np.nan)
            held = np.full(len(n), np.nan)
            ndays = (c >= min_day_rows).sum(1)
            contrast_ci = np.full((len(n), 2), np.nan)
        else:
            bias = es.sum(1) / n
            cb = c @ ctx.wt
            bb = (es @ ctx.wt) / cb
            ci = np.nanpercentile(bb, [2.5, 97.5], axis=1).T
            con = bb - bb[-1][None, :]
            contrast_ci = np.nanpercentile(con, [2.5, 97.5], axis=1).T
            daily = es / c
            okd = c >= min_day_rows
            ndays = okd.sum(1)
            # a day 'holds' if its mean error has the sign of the bias and at least
            # held_frac of the practical threshold: a near-zero day has a random sign
            # and must not count for (or against) a pattern by its sign alone.
            same = ((np.sign(daily) == np.sign(bias)[:, None])
                    & (np.abs(daily) >= held_frac * THRESH.get(key, 0.0)) & okd)
            held = same.sum(1) / np.maximum(ndays, 1)
    out = []
    for i in range(len(n)):
        if n[i] == 0:
            out.append(None)
            continue
        r = {"n": int(n[i]), "days": int(ndays[i]), "bias": float(bias[i]),
             "rmse": float(rmse[i]), "mae": float(mae[i])}
        if vec:
            r["mean_du"], r["mean_dv"] = float(mx[i]), float(my[i])
        else:
            r["ci"] = [float(ci[i, 0]), float(ci[i, 1])]
            r["contrast"] = float(bias[i] - bias[-1])
            r["contrast_ci"] = [float(contrast_ci[i, 0]), float(contrast_ci[i, 1])]
            r["held"] = float(held[i])
        out.append(r)
    return out


def is_systematic(r, key, min_days, min_held):
    if r is None or key == "VEC" or "ci" not in r:
        return False
    lo, hi = r["ci"]
    return (np.isfinite(lo) and np.isfinite(hi) and (lo > 0 or hi < 0)
            and abs(r["bias"]) >= THRESH[key]
            and r["days"] >= min_days and r["held"] >= min_held)


def analyse(ctx, samples, args, with_stations=True):
    """All tables for one window."""
    res = {"overall": {}, "strata": {d: {} for d in DIMS}, "stations": {}, "slopes": {}}
    for key in ALL_KEYS:
        s = samples.get(key)
        if s is None or len(s["cyc"]) == 0:
            continue
        for dim in DIMS:
            lab, names = ctx.labels(dim, s)
            rows = score(ctx, s, lab, len(names), key, held_frac=args.held_frac)
            if not rows:
                continue
            res["overall"][key] = rows[-1]
            res["strata"][dim][key] = {names[i]: rows[i] for i in range(len(names))
                                       if rows[i] is not None}
        if with_stations and key != "VEC":
            lab, names = ctx.labels("station", s)
            rows = score(ctx, s, lab, len(names), key, held_frac=args.held_frac)
            res["stations"][key] = {i: rows[i] for i in range(len(names)) if rows[i] is not None}
            if key in ("TMP", "DPT", "PMSL"):
                res["slopes"][key] = elevation_slope(ctx, s, key)
    return res


def elevation_slope(ctx, s, key):
    """Count-weighted slope of station bias against station elevation, per km, with day-bootstrap CI."""
    nst = len(ctx.tab["st_id"])
    day = ctx.day_index(s["cyc"])
    c = _sums(s["st"], day, nst, ctx.nday, None)
    es = _sums(s["st"], day, nst, ctx.nday, s["e"])
    elev = ctx.tab["st_elev"].astype(float) / 1000.0

    def fit(cs, ess):
        ok = cs > 50
        if ok.sum() < 5:
            return np.nan
        w, x, y = cs[ok], elev[ok], ess[ok] / cs[ok]
        xm = (w * x).sum() / w.sum()
        ym = (w * y).sum() / w.sum()
        den = (w * (x - xm) ** 2).sum()
        return (w * (x - xm) * (y - ym)).sum() / den if den > 0 else np.nan

    slope = fit(c.sum(1), es.sum(1))
    cb, eb = c @ ctx.wt, es @ ctx.wt
    with np.errstate(invalid="ignore", divide="ignore"):
        boots = np.array([fit(cb[:, b], eb[:, b]) for b in range(cb.shape[1])])
    lo, hi = np.nanpercentile(boots, [2.5, 97.5]) if np.isfinite(boots).any() else (np.nan, np.nan)
    nst_used = int((c.sum(1) > 50).sum())
    return {"slope_per_km": float(slope), "ci": [float(lo), float(hi)], "stations": nst_used}


# ---------------------------------------------------------------------------
# Mechanisms, problem links and proposed tests
# ---------------------------------------------------------------------------

CLASS_KW = {
    "soil/surface initialisation": ["soil", "ground", "skin", "land", "water temperature",
                                    "cycle-time", "cycle hour", "when the run started",
                                    "diurnal", "2 m error"],
    "boundary layer at night": ["night", "stable", "surface layer", "boundary layer",
                                "sunset", "mixing", "inversion"],
    "boundary layer / surface drag": ["drag", "roughness", "z0", "10 m wind", "boundary layer",
                                      "mixing", "lowest level"],
    "lateral edges": ["edge", "edges", "gfs", "relax", "lateral", "ring", "border"],
    "terrain/elevation operator": ["terrain", "elevation", "lowest level", "sigma stretch",
                                   "tall", "orograph", "235 m", "237 m"],
    "pressure reduction": ["sea-level pressure", "mslp", "reduction", "surface pressure",
                           "hpa"],
}
VAR_KW = {"TMP": ["2 m", "temperature", "warm", "cold", "air temperature"],
          "DPT": ["humidity", "dewpoint", "dew point"],
          "UGRD": ["wind"], "VGRD": ["wind"], "SPD": ["wind"],
          "PMSL": ["pressure", "mslp", "hpa", "sea-level"]}


def classify(key, dim, stratum, region_edge_km=None):
    """
    (primary mechanism class, secondary or None, one-line reason). A fixed
    heuristic. region_edge_km maps a region box to the mean distance of its
    stations from the lateral edge; a box counts as 'at the edge' below 150 km.
    """
    wind = key in ("UGRD", "VGRD", "SPD")
    if key == "PMSL":
        if dim == "elevation band" and stratum != ELEV_NAMES[0]:
            return ("pressure reduction", "terrain/elevation operator",
                    "MSLP error concentrated at elevated stations")
        if dim == "station":
            return ("pressure reduction", "lateral edges",
                    "a single-station MSLP offset points at the reduction to sea level")
        return ("lateral edges", "pressure reduction",
                "domain-scale MSLP offsets are set by the GFS edge pressure (P-88)")
    if dim in ("cycle hour", "cycle hour x lead band"):
        if wind:
            return ("boundary layer at night", "soil/surface initialisation",
                    "a wind error tied to the start time follows the start-up surface state")
        return ("soil/surface initialisation", "boundary layer at night",
                "an error tied to the start time, not the valid time, follows the initial land state")
    if dim == "day/night":
        if stratum == "night":
            return ("boundary layer at night", "soil/surface initialisation",
                    "night-only error: stable surface layer and ground cooling")
        if wind:
            return ("boundary layer / surface drag", None, "daytime wind error: mixing and drag")
        return ("soil/surface initialisation", "boundary layer / surface drag",
                "daytime error: ground heating and its diurnal range (P-87)")
    if dim in ("elevation band", "station"):
        return ("terrain/elevation operator", "soil/surface initialisation",
                "error ordered by station elevation or local to a station")
    if dim == "edge distance":
        if stratum == EDGE_NAMES[0]:
            return ("lateral edges", None, "error largest next to the lateral edge")
        return ("lateral edges", "soil/surface initialisation",
                "distance from the edge orders the error")
    if dim == "region":
        d = (region_edge_km or {}).get(stratum)
        near = region_on_edge(stratum) if d is None else d < 150.0
        dtxt = "" if d is None else f" (its stations average {d:.0f} km from the edge)"
        if near:
            return ("lateral edges", "terrain/elevation operator",
                    "box lies along the lateral edge" + dtxt)
        if wind:
            return ("boundary layer / surface drag", "terrain/elevation operator",
                    "regional wind error away from the edge: surface roughness, land-water "
                    "contrast or terrain" + dtxt)
        return ("terrain/elevation operator", "soil/surface initialisation",
                "regional error away from the edge: local surface or terrain" + dtxt)
    if dim == "lead band":
        if wind:
            return ("boundary layer / surface drag", "lateral edges", "wind error by lead")
        return ("soil/surface initialisation", "lateral edges",
                "error growing or shrinking with lead follows the land state's drift")
    if wind:
        return ("boundary layer / surface drag", None, "window-wide wind error")
    if key == "DPT":
        return ("lateral edges", "soil/surface initialisation",
                "window-wide moisture error: edge humidity (P-89) or surface evaporation")
    return ("soil/surface initialisation", "boundary layer at night", "window-wide temperature error")


def match_problems(problems, key, mech_classes, top=2):
    """Keyword match of OPEN problems: needs a variable keyword and a mechanism keyword."""
    out = []
    vkw = VAR_KW.get(key, [])
    ckw = sorted({k for c in mech_classes if c for k in CLASS_KW[c]} - set(vkw))
    def has(k, t):
        return re.search(r"(?<![a-z0-9])" + re.escape(k) + r"(?![a-z0-9])", t) is not None

    for p in problems:
        title, text = p["title"].lower(), p["text"].lower()
        hits_v = [k for k in vkw if has(k, title) or has(k, text)]
        hits_c = [k for k in ckw if has(k, title) or has(k, text)]
        if not hits_v or not hits_c:
            continue
        sc = sum(3 if has(k, title) else 1 for k in hits_v + hits_c)
        out.append((sc, p["id"], p["title"], hits_v + hits_c))
    out.sort(key=lambda t: (-t[0], t[1]))
    return [{"id": i, "title": t, "keywords": k, "score": s} for s, i, t, k in out[:top]]


def fmt(x, nd=2):
    if x is None or not np.isfinite(x):
        return "n/a"
    return f"{x:+.{nd}f}"


def proposed_test(key, mech, pats, res):
    """A falsifiable test proposal for a group of flagged patterns (one variable, one mechanism)."""
    p = pats[0]                                    # strongest pattern of the group
    lab, u, thr = LABEL[key], UNIT[key], THRESH[key]
    b = p["bias"]
    where = f"{p['dim']} = {p['stratum']}"
    half = abs(b) / 2
    if mech == "soil/surface initialisation":
        ch = [q["stratum"][:3] for q in pats if q["dim"].startswith("cycle hour")]
        cyc = ch[0] if ch else "the affected"
        return (f"Rerun the {cyc} cycles of this window twice from their archived inputs: a control, "
                f"and an arm whose deep-soil and water temperatures start from the 24 h station mean "
                f"instead of the cycle-time air temperature (the M1 deep-soil-offset patch of P-86, "
                f"server scratch/tb/; it is not an option of src/forecast.py), or from a cycled land "
                f"state. Predictions, to be written down before the run: (1) the {lab} bias at "
                f"{where} moves from {b:+.2f} {u} to within {fmt(b - np.sign(b) * half)} {u} or "
                f"closer to zero; (2) the spread of the four cycle-hour biases shrinks by at least "
                f"30 %; (3, can fail) no cycle hour's {lab} RMSE worsens by more than 2 %. If (1) "
                f"fails, the start-up land state is not this pattern's mechanism; the ground's "
                f"diurnal range (P-87) is next.")
    if mech == "boundary layer at night":
        return (f"Rerun the cycles of this window with weaker stable-layer mixing: a ladder over "
                f"forecast.py --ri-crit (the current default and half of it). Predictions: (1) the "
                f"{lab} bias at {where} ({b:+.2f} {u}) shrinks by at least {half:.2f} {u} in the "
                f"low-Ri_crit arm; (2) the night 10 m wind-speed bias moves the same way (P-69: "
                f"too much wind at night); (3, can fail) the daytime {lab} bias changes by less "
                f"than 0.2 {u}. A change confined to the day, or none at all, rules out night "
                f"mixing as the mechanism.")
    if mech == "boundary layer / surface drag":
        return (f"Rerun the cycles of this window with forecast.py --z0-land at half and twice its "
                f"default (1.0 m). Predictions: (1) the {lab} bias at {where} ({b:+.2f} {u}) "
                f"changes monotonically with z0 and crosses or approaches zero in one arm; "
                f"(2, can fail) the 10 m speed bias changes by at least 0.2 m/s between the arms. If "
                f"it does not, drag is not the lever; check the 10 m verification operator "
                f"(P-78) before the model.")
    if mech == "lateral edges":
        e_rows = res["strata"]["edge distance"].get(key, {})
        near = e_rows.get(EDGE_NAMES[0], {}).get("bias", np.nan)
        far = e_rows.get(EDGE_NAMES[2], {}).get("bias", np.nan)
        if np.isfinite(near) and np.isfinite(far):
            ok = abs(near) >= 1.5 * abs(far) and np.sign(near) == np.sign(b)
            verdict = ("criterion (1) already holds in this window" if ok else
                       "criterion (1) does NOT hold in this window, which already argues "
                       "against the edges for this pattern")
        else:
            verdict = "criterion (1) cannot be checked in this window"
        return (f"First, without a rerun: the edge-distance table of this report gives {lab} bias "
                f"{fmt(near)} {u} within 100 km of the edge and {fmt(far)} {u} beyond 250 km. "
                f"If the edges are the mechanism, (1) |bias| next to the edge is at least 1.5 "
                f"times the interior value and has the pattern's sign ({verdict}), and (2) the pattern is largest at lead 1-6 h (start-up "
                f"shock, P-88) or grows with lead (inflow). Then score the archived GFS edge "
                f"frames themselves against the same ASOS reports at stations within 100 km of the "
                f"edge (diagnosis only, not used by any forecast); (3, can fail) their {lab} "
                f"bias has the sign of this pattern ({b:+.2f} {u} at {where}) and at least half "
                f"its size. If (3) fails, the edges are not the source.")
    if mech == "terrain/elevation operator":
        sl = res["slopes"].get(key)
        sl_txt = ""
        if sl and np.isfinite(sl["slope_per_km"]):
            sl_txt = (f" Station bias against elevation in this window: "
                      f"{sl['slope_per_km']:+.2f} {u}/km "
                      f"[{fmt(sl['ci'][0])}, {fmt(sl['ci'][1])}], {sl['stations']} stations.")
        return (f"Rescore this window with the forecast moved from the model terrain height to "
                f"the station elevation with the standard lapse rate (6.5 K/km for T and Td; "
                f"needs the model terrain at each station, which this table does not carry).{sl_txt} "
                f"Predictions: (1) if the height mismatch is the mechanism, the {lab} bias at "
                f"{where} ({b:+.2f} {u}) shrinks by at least {half:.2f} {u}; (2, can fail) the "
                f"station-bias slope against elevation falls inside +/-0.5 {u}/km. If the bias "
                f"survives the height correction, look at local surface type (water, valley "
                f"siting) instead.")
    if mech == "pressure reduction":
        return (f"Rescore the stations of {where} with an MSLP reduction that uses the observed "
                f"12 h mean temperature (the ASOS convention) applied to the model's surface "
                f"pressure, instead of the model's own reduction. Predictions: (1) the bias of "
                f">500 m stations falls below 0.5 hPa in magnitude; (2, can fail) the <200 m "
                f"stations change by less than 0.2 hPa. If the low stations move as much as the "
                f"high ones, the error is in the pressure field, not the reduction.")
    return "No template for this mechanism."


# ---------------------------------------------------------------------------
# Health
# ---------------------------------------------------------------------------

def health(tab, keep_win, win_cycles, t_first, t_last, prev_keep, excluded, low_frac):
    vn = tab["var_names"]
    scored = [vn.index(v) for v in ("TMP", "DPT", "UGRD", "VGRD", "PMSL") if v in vn]
    m = keep_win & np.isin(tab["var"], scored)
    cyc = tab["cycle"][m]
    u, cnt = np.unique(cyc, return_counts=True)
    med = float(np.median(cnt)) if len(cnt) else 0.0
    low = [{"cycle": int(c), "rows": int(k), "frac_of_median": float(k / med)}
           for c, k in zip(u, cnt) if med > 0 and k < low_frac * med]
    # per-variable low counts (a cycle can lose one variable only)
    low_var = []
    for v in scored:
        mv = m & (tab["var"] == v)
        uv, cv = np.unique(tab["cycle"][mv], return_counts=True)
        if len(cv) == 0:
            continue
        medv = float(np.median(cv))
        have = dict(zip(uv.tolist(), cv.tolist()))
        for c in u:
            k = have.get(int(c), 0)
            if k < low_frac * medv:
                low_var.append({"cycle": int(c), "var": vn[v], "rows": int(k),
                                "frac_of_median": float(k / medv)})
    # expected 6-hourly cycles
    t0 = cycle_to_dt64(np.array([t_first]))[0]
    t1 = cycle_to_dt64(np.array([t_last]))[0]
    exp = np.arange(t0, t1 + np.timedelta64(1, "h"), np.timedelta64(6, "h"))
    exp_int = np.array([int(str(t).replace("-", "").replace("T", "")[:10]) for t in exp],
                       dtype=np.int64)
    missing = [int(c) for c in exp_int if c not in set(u.tolist())]
    nst = len(tab["st_id"])
    st_have = np.bincount(tab["station"][m], minlength=nst) > 0
    st_prev = np.bincount(tab["station"][prev_keep], minlength=nst) > 0 if prev_keep is not None \
        else np.zeros(nst, bool)
    return {"cycles_present": int(len(u)), "cycles_expected": int(len(exp_int)),
            "missing_cycles": missing, "median_rows_per_cycle": med,
            "low_cycles": low, "low_cycle_vars": low_var,
            "stations_total": nst, "stations_with_data": int(st_have.sum()),
            "stations_no_data": [tab["st_id"][i] for i in np.flatnonzero(~st_have)],
            "stations_went_silent": [tab["st_id"][i] for i in np.flatnonzero(st_prev & ~st_have)],
            "excluded": excluded}


# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------

def region_edge_km(ctx):
    """Mean edge distance (km) of the stations in each region box."""
    names = region_names()
    out = {}
    for i, nm in enumerate(names):
        m = ctx.st_region == i
        if m.any():
            out[nm] = float(ctx.st_edge_km[m].mean())
    return out


def collect_flags(res, prev, args, ctx=None):
    flags = []
    redge = region_edge_km(ctx) if ctx is not None else None
    for dim in DIMS:
        for key, rows in res["strata"][dim].items():
            for name, r in rows.items():
                if is_systematic(r, key, args.min_days, args.min_held):
                    pr = None
                    if prev is not None:
                        pr = prev["strata"][dim].get(key, {}).get(name)
                    mech = classify(key, dim, name, redge)
                    flags.append(dict(key=key, dim=dim, stratum=name, bias=r["bias"], ci=r["ci"],
                                      rmse=r["rmse"], mae=r["mae"], n=r["n"], days=r["days"],
                                      held=r["held"], contrast=r["contrast"],
                                      contrast_ci=r["contrast_ci"],
                                      prev_bias=None if pr is None else pr["bias"],
                                      prev_days=None if pr is None else pr["days"],
                                      score=abs(r["bias"]) / THRESH[key],
                                      mechanism=mech[0], secondary=mech[1], reason=mech[2]))
    flags.sort(key=lambda f: -f["score"])
    return flags


def station_flags(ctx, res, args):
    out = {}
    tab = ctx.tab
    for key, rows in res["stations"].items():
        fl = []
        for i, r in rows.items():
            if is_systematic(r, key, args.min_days, args.station_held):
                fl.append(dict(station=tab["st_id"][i], lat=float(tab["st_lat"][i]),
                               lon=float(tab["st_lon"][i]), elev=float(tab["st_elev"][i]),
                               edge_km=float(ctx.st_edge_km[i]), bias=r["bias"], ci=r["ci"],
                               held=r["held"], days=r["days"], n=r["n"], rmse=r["rmse"]))
        fl.sort(key=lambda f: -abs(f["bias"]))
        out[key] = fl
    return out


def top_patterns(flags, k):
    """Strongest flagged cell per (variable, dimension), ranked by |bias| / threshold."""
    best = {}
    for f in flags:
        best.setdefault((f["key"], f["dim"]), f)
    return sorted(best.values(), key=lambda f: -f["score"])[:k]


def md_table(head, rows):
    out = ["| " + " | ".join(head) + " |", "|" + "|".join("---" for _ in head) + "|"]
    out += ["| " + " | ".join(str(x) for x in r) + " |" for r in rows]
    return out


def ci_txt(r):
    if r is None or "ci" not in r:
        return "n/a"
    return f"[{fmt(r['ci'][0])}, {fmt(r['ci'][1])}]"


def render(meta, res, prev, flags, stf, hl, weekly, eras_tab, problems, args):
    L = []
    g, era = meta["grid"], meta["era"]
    L.append(f"# Systematic-error report: {g}, era {era}")
    L.append("")
    L.append(f"Generated {meta['generated']} by `tools/error_report.py` ({VERSION}). "
             "It **proposes** tests; it changes no model setting.")
    L.append("")
    L += md_table(["item", "value"], [
        ["table", f"`{meta['table']}` (md5 {meta['table_md5']})"],
        ["era", f"{era}: {meta['era_change']}"],
        ["window", f"{meta['window_first']} .. {meta['window_last']} "
                   f"({meta['window_label']}, {meta['n_cycles']} cycles, {meta['n_days']} days)"],
        ["previous window", meta["prev_label"]],
        ["rows scored", f"{meta['rows']:,}"],
        ["bootstrap", f"{args.boot} day-block resamples, seed {args.seed}"],
        ["flag rule", f"95 % CI excludes 0, abs(bias) >= threshold (T/Td 0.5 K, wind 0.5 m/s, "
                      f"MSLP 0.5 hPa), held on >= {args.min_held:.0%} of >= {args.min_days} "
                      f"days (stations: {args.station_held:.0%}); a day holds if its mean error "
                      f"has the bias's sign and >= {args.held_frac:g} x threshold"],
    ])
    L.append("")
    L.append("Bias is forecast minus observation. MSLP is in hPa. The vector wind row gives the "
             "magnitude of the mean vector error (bias), the RMS vector error and the mean vector "
             "error length; it is not flagged (U and V are).")
    L.append("")

    # 1. summary
    L.append("## 1. Flagged systematic patterns")
    L.append("")
    if not flags:
        L.append("No pattern met the flag rule in this window.")
    else:
        L.append(f"{len(flags)} stratum cells met the flag rule. The table below shows the "
                 f"strongest cell of each (variable, stratification), ranked by abs(bias) / threshold. "
                 f"The full list is in section 6.")
        L.append("")
        rows = []
        for i, f in enumerate(top_patterns(flags, args.top), 1):
            pb = "n/a" if f["prev_bias"] is None else fmt(f["prev_bias"])
            rows.append([i, LABEL[f["key"]], f"{f['dim']}: {f['stratum']}",
                         f"{fmt(f['bias'])} {UNIT[f['key']]}",
                         f"[{fmt(f['ci'][0])}, {fmt(f['ci'][1])}]", f"{f['held']:.0%} of {f['days']}",
                         fmt(f["contrast"]), f"{f['rmse']:.2f}", f"{f['n']:,}", pb, f["mechanism"]])
        L += md_table(["#", "variable", "pattern", "bias", "95 % CI", "held", "vs window bias",
                       "RMSE", "n", "prev. window bias", "mechanism class"], rows)
    L.append("")

    # 2. data health
    L.append("## 2. Data health")
    L.append("")
    L.append(f"- Cycles present {hl['cycles_present']} of {hl['cycles_expected']} expected "
             f"(6-hourly). Missing: {', '.join(map(str, hl['missing_cycles'])) or 'none'}.")
    L.append(f"- Median scored rows per cycle {hl['median_rows_per_cycle']:,.0f}. Cycles below "
             f"{args.low_frac:.0%} of it: " + (", ".join(
                 f"{c['cycle']} ({c['rows']:,} rows, {c['frac_of_median']:.0%})"
                 for c in hl["low_cycles"]) or "none") + ".")
    lv = [c for c in hl["low_cycle_vars"]
          if c["cycle"] not in {x["cycle"] for x in hl["low_cycles"]}]
    L.append("- Cycles that lost one variable only (below the same fraction of that variable's "
             "median): " + (", ".join(f"{c['cycle']} {c['var']} ({c['rows']:,})" for c in lv)
                            or "none") + ".")
    L.append(f"- Stations with data {hl['stations_with_data']} of {hl['stations_total']}; "
             f"{len(hl['stations_no_data'])} with none in the window"
             + (f": {', '.join(hl['stations_no_data'][:40])}"
                + (" ..." if len(hl['stations_no_data']) > 40 else "") if hl['stations_no_data'] else "")
             + ".")
    L.append("- Stations reporting in the previous window but silent in this one: "
             + (", ".join(hl["stations_went_silent"]) or "none") + ".")
    ex = hl["excluded"]
    L.append("- Rows excluded as gross errors (|fc - ob| beyond "
             + ", ".join(f"{k} {v:g}" for k, v in GROSS.items()) + "): "
             + ", ".join(f"{k} {v:,}" for k, v in ex.items() if k != "off_time")
             + (f"; off-time reports (> {args.max_offset} min) {ex['off_time']:,}"
                if "off_time" in ex else "") + ".")
    L.append("")

    # 3. overall
    L.append("## 3. Window-wide scores, this window against the previous one")
    L.append("")
    rows = []
    for key in ALL_KEYS:
        r = res["overall"].get(key)
        if r is None:
            continue
        p = prev["overall"].get(key) if prev else None
        rows.append([LABEL[key], UNIT[key], f"{r['n']:,}", fmt(r["bias"]), ci_txt(r),
                     f"{r['rmse']:.2f}", f"{r['mae']:.2f}",
                     "n/a" if p is None else fmt(p["bias"]), ci_txt(p),
                     "n/a" if p is None else f"{p['rmse']:.2f}"])
    L += md_table(["variable", "unit", "n", "bias", "95 % CI", "RMSE", "MAE",
                   "prev. bias", "prev. CI", "prev. RMSE"], rows)
    L.append("")

    # 4. trend
    L.append("## 4. Weekly history in this era (window-wide bias / RMSE)")
    L.append("")
    if weekly:
        head = ["week ending", "days"] + [f"{LABEL[k]} ({UNIT[k]})" for k in
                                          ("TMP", "DPT", "SPD", "PMSL")]
        rows = []
        for w in weekly:
            rows.append([w["end"], w["days"]] + [
                "n/a" if w.get(k) is None else f"{w[k]['bias']:+.2f} / {w[k]['rmse']:.2f}"
                for k in ("TMP", "DPT", "SPD", "PMSL")])
        L += md_table(head, rows)
    L.append("")

    # 5. stations
    L.append("## 5. Stations with a persistent bias")
    L.append("")
    L.append(f"Flag rule as above, held on >= {args.station_held:.0%} of days; "
             f"up to {args.top_stations} per variable, largest |bias| first.")
    L.append("")
    for key in SCALARS:
        fl = stf.get(key, [])
        sl = res["slopes"].get(key)
        L.append(f"**{LABEL[key]}**: {len(fl)} stations flagged."
                 + (f" Station bias against elevation: {sl['slope_per_km']:+.2f} {UNIT[key]}/km "
                    f"[{fmt(sl['ci'][0])}, {fmt(sl['ci'][1])}] over {sl['stations']} stations."
                    if sl and np.isfinite(sl["slope_per_km"]) else ""))
        if fl:
            L.append("")
            L += md_table(["station", "lat", "lon", "elev m", "edge km", "bias", "95 % CI",
                           "held", "RMSE", "n"],
                          [[f["station"], f"{f['lat']:.2f}", f"{f['lon']:.2f}", f"{f['elev']:.0f}",
                            f"{f['edge_km']:.0f}", fmt(f["bias"]),
                            f"[{fmt(f['ci'][0])}, {fmt(f['ci'][1])}]",
                            f"{f['held']:.0%} of {f['days']}", f"{f['rmse']:.2f}", f"{f['n']:,}"]
                           for f in fl[:args.top_stations]])
        L.append("")

    # 6. proposed tests
    L.append("## 6. Proposed tests (one per variable and mechanism class)")
    L.append("")
    statuses = problem_status(args.problems)
    L.append("Each flagged cell is listed under the variable and mechanism class it was assigned "
             "by a fixed rule (`classify` in the tool), which is a heuristic, not a diagnosis. "
             "Problem-register links are **keyword matches** against the titles and symptoms of "
             "the entries whose status is OPEN in docs/PROBLEMS.md: read the entry before relying on the link. "
             "P-numbers carry their current register status in brackets. Nothing here has been run.")
    L.append("")
    groups = {}
    for f in flags:
        groups.setdefault((f["key"], f["mechanism"]), []).append(f)
    for key in SCALARS:
        if stf.get(key):
            mech = "pressure reduction" if key == "PMSL" else "terrain/elevation operator"
            groups.setdefault((key, mech), [])
    order = sorted(groups, key=lambda k: -max([f["score"] for f in groups[k]] or [0]))
    for n, (key, mech) in enumerate(order, 1):
        pats = groups[(key, mech)]
        L.append(f"### 6.{n} {LABEL[key]}: {mech}")
        L.append("")
        if pats:
            L.append("Flagged cells: " + "; ".join(
                f"{f['dim']} {f['stratum']} {fmt(f['bias'])} {UNIT[key]} "
                f"[{fmt(f['ci'][0])}, {fmt(f['ci'][1])}], {f['held']:.0%} of {f['days']} d"
                + ("" if f["prev_bias"] is None else f", prev. {fmt(f['prev_bias'])}")
                for f in pats) + ".")
            L.append("")
            L.append(f"Why this class: {annotate(pats[0]['reason'], statuses)}.")
        else:
            fl = stf[key]
            L.append(f"No stratum cell flagged; {len(fl)} stations flagged individually "
                     f"(largest {fl[0]['station']} {fmt(fl[0]['bias'])} {UNIT[key]}, "
                     f"{fl[0]['elev']:.0f} m).")
            pats = [dict(key=key, dim="station", stratum=fl[0]["station"], bias=fl[0]["bias"])]
        L.append("")
        mp = match_problems(problems, key, [mech, pats[0].get("secondary")])
        if mp:
            L.append("Possibly related open problems (keyword match): " + "; ".join(
                f"{m['id']} ({m['title']}; matched: {', '.join(m['keywords'][:5])})" for m in mp)
                + ".")
        else:
            L.append("No open problem matched by keyword.")
        L.append("")
        L.append("**Proposed test (not run).** "
                 + annotate(proposed_test(key, mech, pats, res), statuses))
        L.append("")

    # 7. full strata
    L.append("## 7. Stratified tables")
    L.append("")
    L.append("Cells marked **S** met the flag rule. 'vs all' is the stratum bias minus the "
             "window-wide bias, with its paired day-bootstrap CI.")
    for dim in DIMS:
        L.append("")
        L.append(f"### {dim}")
        L.append("")
        rows = []
        for key in ALL_KEYS:
            for name, r in res["strata"][dim].get(key, {}).items():
                flag = "S" if is_systematic(r, key, args.min_days, args.min_held) else ""
                p = prev["strata"][dim].get(key, {}).get(name) if prev else None
                rows.append([LABEL[key], name, f"{r['n']:,}", r["days"], fmt(r["bias"]), ci_txt(r),
                             "" if "held" not in r else f"{r['held']:.0%}",
                             "" if "contrast" not in r else
                             f"{fmt(r['contrast'])} [{fmt(r['contrast_ci'][0])}, "
                             f"{fmt(r['contrast_ci'][1])}]",
                             f"{r['rmse']:.2f}", f"{r['mae']:.2f}",
                             "n/a" if p is None else fmt(p["bias"]), flag])
        L += md_table(["variable", "stratum", "n", "days", "bias", "95 % CI", "held",
                       "vs all", "RMSE", "MAE", "prev. bias", "flag"], rows)
    L.append("")

    # 8. eras
    if eras_tab:
        L.append("## 8. Eras on record (context; each era scored over all its cycles)")
        L.append("")
        rows = []
        for e in eras_tab:
            rows.append([e["era"], e["first"], e["last"], e["days"]] + [
                "n/a" if e.get(k) is None else f"{e[k]['bias']:+.2f} {ci_txt(e[k])} / {e[k]['rmse']:.2f}"
                for k in ("TMP", "DPT", "SPD", "PMSL")])
        L += md_table(["era", "first", "last", "days", "2 m T bias [CI] / RMSE (K)",
                       "2 m Td (K)", "wind speed (m/s)", "MSLP (hPa)"], rows)
        L.append("")

    L.append("## Method and limits")
    L.append("")
    L += [
        "- Day blocks are UTC dates of the cycle start; CIs are percentile intervals of "
        "the day-block bootstrap (Efron 1979; Kunsch 1989). Neighbouring days are not "
        "fully independent, so the intervals are somewhat narrow; the practical threshold and "
        "the same-sign rule guard against flagging noise.",
        "- Many cells are tested at once. Expect some cells near the threshold to come and go "
        "from week to week; a pattern that persists across weeks (section 4 and the 'prev.' "
        "columns) is the one to act on.",
        "- Day/night: solar elevation at the station at the valid time, Cooper (1969) "
        "declination, no equation of time (as in src/dynamics/diurnal.py).",
        "- Regions are lat/lon boxes. Coast against inland is not separated: that needs the "
        "Natural Earth coastline cache, which this tool does not read. Edge distance is the "
        "distance to the nearest side of the domain box.",
        "- The table carries no model terrain height, so the elevation band is the station "
        "elevation, not the station-model height mismatch.",
        "- APCP1H is not scored here (precipitation needs categorical scores, not bias/RMSE).",
    ]
    L.append("")
    return "\n".join(L)


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    return o


def window_report(tab, eras, args):
    """Compute everything; returns (markdown, json dict)."""
    grid = args.grid
    cycles_all = tab["cycle"].astype(np.int64)
    era_rows = era_of(cycles_all, eras) if eras else np.full(len(cycles_all), "all", dtype=object)
    ucyc = np.unique(cycles_all)
    uera = era_of(ucyc, eras) if eras else np.full(len(ucyc), "all", dtype=object)
    if args.era in (None, "current"):
        era = uera[-1]
    elif args.era.lower() == "all":
        era = "all"
    else:
        era = args.era
    in_era = np.ones(len(cycles_all), bool) if era == "all" else (era_rows == era)
    era_cyc = ucyc if era == "all" else ucyc[uera == era]
    if len(era_cyc) == 0:
        raise SystemExit(f"no cycles in era {era!r} for grid {grid}")
    t_era = cycle_to_dt64(era_cyc)
    t_last = t_era[-1]
    if args.days and args.days > 0:
        cut = t_last - np.timedelta64(24 * args.days, "h")
        win = era_cyc[t_era > cut]
        prev_c = era_cyc[(t_era > cut - np.timedelta64(24 * args.days, "h")) & (t_era <= cut)]
        label = f"last {args.days} days"
        first_expected = cut + np.timedelta64(6, "h")
        fe = int(str(first_expected).replace("-", "").replace("T", "")[:10])
        exp_first = max(fe, int(era_cyc[0]))
    else:
        win, prev_c, label = era_cyc, era_cyc[:0], "whole era"
        exp_first = int(era_cyc[0])
    keep = in_era & np.isin(cycles_all, win)
    prev_keep = in_era & np.isin(cycles_all, prev_c) if len(prev_c) else None
    samples, excluded = build_samples(tab, keep, args.pmsl_units, args.max_offset)
    ctx = Context(tab, win, args.boot, args.seed)
    res = analyse(ctx, samples, args)
    prev = None
    if prev_keep is not None and prev_keep.any():
        ps, _ = build_samples(tab, prev_keep, args.pmsl_units, args.max_offset)
        pctx = Context(tab, prev_c, args.boot, args.seed)
        prev = analyse(pctx, ps, args, with_stations=False)
    problems = read_problems(args.problems)
    flags = collect_flags(res, prev, args, ctx)
    stf = station_flags(ctx, res, args)
    hl = health(tab, keep, win, exp_first, int(win[-1]), prev_keep, excluded, args.low_frac)

    # weekly history in the era (7-day blocks ending at the last cycle)
    weekly = []
    t_end = t_last
    while True:
        t_start = t_end - np.timedelta64(24 * 7, "h")
        wc = era_cyc[(t_era > t_start) & (t_era <= t_end)]
        if len(wc) == 0:
            break
        wk = in_era & np.isin(cycles_all, wc)
        ws, _ = build_samples(tab, wk, args.pmsl_units, args.max_offset)
        wctx = Context(tab, wc, 1, args.seed)
        row = {"end": int(wc[-1]), "days": wctx.nday}
        for k in ("TMP", "DPT", "SPD", "PMSL"):
            s = ws.get(k)
            if s is not None and len(s["e"]):
                row[k] = {"bias": float(s["e"].mean()), "rmse": float(np.sqrt((s["e"] ** 2).mean()))}
        weekly.append(row)
        t_end = t_start
        if t_end < t_era[0]:
            break

    # eras on record, for context
    eras_tab = []
    if eras and not args.no_era_table:
        for e in eras:
            ec = ucyc[uera == e["era"]]
            if len(ec) == 0:
                continue
            ek = era_rows == e["era"]
            es, _ = build_samples(tab, ek, args.pmsl_units, args.max_offset)
            ectx = Context(tab, ec, min(args.boot, 500), args.seed)
            row = {"era": e["era"], "first": int(ec[0]), "last": int(ec[-1]), "days": ectx.nday}
            for k in ("TMP", "DPT", "SPD", "PMSL"):
                s = es.get(k)
                if s is not None and len(s["e"]):
                    row[k] = score(ectx, s, np.zeros(len(s["e"]), np.int64), 1, k,
                                   held_frac=args.held_frac)[-1]
            eras_tab.append(row)

    era_change = next((e["change"] for e in eras if e["era"] == era), "") if eras else ""
    meta = {"grid": grid, "era": era, "era_change": era_change,
            "generated": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d %H:%MZ"),
            "table": os.path.basename(args.table), "table_md5": md5(args.table),
            "window_first": int(win[0]), "window_last": int(win[-1]), "window_label": label,
            "n_cycles": int(len(win)), "n_days": ctx.nday,
            "prev_label": (f"{int(prev_c[0])} .. {int(prev_c[-1])} ({len(prev_c)} cycles, same era)"
                           if prev is not None else "none in this era"),
            "rows": int(sum(len(s["e"]) for k, s in samples.items() if k in
                            ("TMP", "DPT", "UGRD", "VGRD", "PMSL"))),
            "version": VERSION}
    md = render(meta, res, prev, flags, stf, hl, weekly, eras_tab, problems, args)
    js = {"meta": meta, "settings": {k: v for k, v in vars(args).items()},
          "thresholds": THRESH, "flags": flags, "top": top_patterns(flags, args.top),
          "stations": stf, "health": hl, "overall": res["overall"],
          "previous_overall": prev["overall"] if prev else None,
          "strata": res["strata"], "slopes": res["slopes"], "weekly": weekly, "eras": eras_tab,
          "problem_links": {f"{k}|{m}": match_problems(problems, k, [m])
                            for k, m in {(f["key"], f["mechanism"]) for f in flags}}}
    return md, jsonable(js)


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("table", help="pp_<grid>.npz from scratch/pp/pp_extract.py")
    ap.add_argument("--eras", help="model_eras.csv (default: beside the table)")
    ap.add_argument("--grid", help="12km or 3km (default: from the table's file name)")
    ap.add_argument("--days", type=int, default=7,
                    help="most recent N days of cycles (0 = the whole era); default 7")
    ap.add_argument("--era", default="current",
                    help="era name, 'current' (era of the latest cycle; default) or 'all'")
    ap.add_argument("--out", default="error_report.md")
    ap.add_argument("--json", help="also write machine-readable output here")
    ap.add_argument("--problems", default=str(ROOT / "docs" / "PROBLEMS.md"))
    ap.add_argument("--boot", type=int, default=1000, help="bootstrap resamples (default 1000)")
    ap.add_argument("--seed", type=int, default=20261201)
    ap.add_argument("--min-days", type=int, default=4)
    ap.add_argument("--min-held", type=float, default=0.70)
    ap.add_argument("--station-held", type=float, default=0.80)
    ap.add_argument("--held-frac", type=float, default=0.5,
                    help="a day holds if its mean error has the bias's sign and at least this "
                         "fraction of the threshold (default 0.5)")
    ap.add_argument("--low-frac", type=float, default=0.5,
                    help="a cycle with fewer rows than this fraction of the median is reported")
    ap.add_argument("--max-offset", type=float, default=None,
                    help="drop reports more than this many minutes from the valid time")
    ap.add_argument("--pmsl-units", choices=["auto", "Pa", "hPa"], default="auto")
    ap.add_argument("--top", type=int, default=5)
    ap.add_argument("--top-stations", type=int, default=10)
    ap.add_argument("--no-era-table", action="store_true")
    a = ap.parse_args(argv)
    if a.grid is None:
        m = re.search(r"pp_(\d+km)", os.path.basename(a.table))
        a.grid = m.group(1) if m else "12km"
    a.grid = a.grid if a.grid.endswith("km") else a.grid + "km"
    if a.eras is None:
        cand = Path(a.table).with_name("model_eras.csv")
        a.eras = str(cand) if cand.exists() else None
    return a


def main(argv=None):
    args = parse_args(argv)
    tab = load_table(args.table)
    eras = read_eras(args.eras, args.grid) if args.eras else []
    md, js = window_report(tab, eras, args)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="\n", encoding="utf-8") as fh:
        fh.write(md)
    if args.json:
        with open(args.json, "w", newline="\n", encoding="utf-8") as fh:
            json.dump(js, fh, indent=1)
    print(f"{args.grid} era {js['meta']['era']}: {js['meta']['window_first']}.."
          f"{js['meta']['window_last']}, {len(js['flags'])} flagged cells -> {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
