"""
Stage V2 runs: Williamson et al. (1992) cases 2, 5 and 6 on the V1 meshes.
Predictions: v2_predictions.txt (written before this file).

    python run_v2.py q0                 semi-discrete conservation (seconds)
    python run_v2.py tc2 LEVEL [ALPHA]  ALPHA in units of pi (default 0.25)
    python run_v2.py tc5 LEVEL [DTFAC]  DTFAC divides the standard dt
    python run_v2.py tc6 LEVEL
    python run_v2.py mesh LEVEL         build and cache a mesh

Each run appends one JSON line to v2_results.jsonl and, for cases 5 and 6,
saves the final h to v2_<case>_L<level>.npz. Meshes are cached as
mesh_L<level>.npz in $VORONOI_CACHE (default: this directory).
"""

import json
import os
import sys
import time

import numpy as np

from mesh import VoronoiMesh, icosahedral_scvt
from operators import TRiSK
import swe

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.environ.get("VORONOI_CACHE", HERE)
OUT = os.environ.get("VORONOI_OUT", HERE)
DAY = 86400.0


def get_mesh(level):
    p = os.path.join(CACHE, f"mesh_L{level}.npz")
    if os.path.exists(p):
        m = VoronoiMesh.load(p)
    else:
        m = icosahedral_scvt(level)
        m.save(p)
    return m, TRiSK(m)


def record(rec):
    rec["when"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    with open(os.path.join(OUT, "v2_results.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")
    print(json.dumps(rec))


def integrate(model, h, u, days, dt, every_h=6.0, diag=None):
    n = int(np.ceil(days * DAY / dt))
    dt = days * DAY / n
    out_every = max(1, int(round(every_h * 3600 / dt)))
    series = []
    t0 = time.time()
    for k in range(1, n + 1):
        h, u = model.step(h, u, dt)
        if k % out_every == 0 or k == n:
            if not (np.isfinite(h).all() and np.isfinite(u).all()):
                return h, u, dt, n, series, time.time() - t0, False
            if diag:
                series.append(diag(k * dt, h, u))
    return h, u, dt, n, series, time.time() - t0, True


def q0():
    m, op = get_mesh(4)
    h, u, b = swe.case5(m)
    rng = np.random.default_rng(5)
    h = h + 50 * rng.standard_normal(m.nCells)
    u = u + 5 * rng.standard_normal(m.nEdges)
    mod = swe.ShallowWaterSphere(m, op, b=b)
    th, tu = mod.energy_tendency_terms(h, u)
    dh, _ = mod.tendencies(h, u)
    mt = np.sum(m.areaCell * dh)
    mscale = np.sum(m.areaCell * np.abs(dh))
    record({"test": "Q0", "level": 4, "dEdt_h": th, "dEdt_u": tu,
            "energy_rel": abs(th + tu) / max(abs(th), abs(tu)),
            "mass_rel": abs(mt) / mscale})


def tc2(level, alpha_pi=0.25):
    m, op = get_mesh(level)
    alpha = alpha_pi * np.pi
    h0, u0, fv = swe.case2(m, alpha)
    mod = swe.ShallowWaterSphere(m, op, fv=fv)
    dt = mod.max_dt(h0, u0)
    M0 = mod.mass(h0)
    h, u, dt, n, _, wall, ok = integrate(mod, h0.copy(), u0.copy(), 5.0, dt)
    l1, l2, li = swe.norms(m, h, h0)
    record({"test": "TC2", "level": level, "alpha_pi": alpha_pi, "dt": dt,
            "steps": n, "ok": ok, "l1": l1, "l2": l2, "linf": li,
            "mass_rel": abs(mod.mass(h) / M0 - 1), "wall_s": wall,
            "us_per_cell_step": wall / n / m.nCells * 1e6})


def tc5(level, dtfac=1.0):
    m, op = get_mesh(level)
    h0, u0, b = swe.case5(m)
    mod = swe.ShallowWaterSphere(m, op, b=b)
    dt = mod.max_dt(h0, u0) / dtfac
    M0, E0, Z0 = mod.mass(h0), mod.energy(h0, u0), \
        mod.potential_enstrophy(h0, u0)

    def diag(t, h, u):
        return (t / DAY, mod.mass(h) / M0 - 1, mod.energy(h, u) / E0 - 1,
                mod.potential_enstrophy(h, u) / Z0 - 1)
    h, u, dt, n, ser, wall, ok = integrate(mod, h0.copy(), u0.copy(),
                                           15.0, dt, diag=diag)
    np.savez_compressed(os.path.join(OUT, f"v2_tc5_L{level}_dt{dtfac:g}.npz"),
                        h=h, b=b, lon=m.lonCell, lat=m.latCell,
                        series=np.array(ser))
    s = np.array(ser)
    record({"test": "TC5", "level": level, "dtfac": dtfac, "dt": dt,
            "steps": n, "ok": ok, "mass_rel_max": float(np.abs(s[:, 1]).max()),
            "energy_rel_end": float(s[-1, 2]),
            "energy_rel_maxabs": float(np.abs(s[:, 2]).max()),
            "enstrophy_rel_end": float(s[-1, 3]),
            "enstrophy_rel_maxabs": float(np.abs(s[:, 3]).max()),
            "hsurf_min": float((h + b).min()), "hsurf_max": float((h + b).max()),
            "wall_s": wall, "us_per_cell_step": wall / n / m.nCells * 1e6})


def tc6(level):
    m, op = get_mesh(level)
    h0, u0 = swe.case6(m)
    mod = swe.ShallowWaterSphere(m, op)
    dt = mod.max_dt(h0, u0)
    M0, E0 = mod.mass(h0), mod.energy(h0, u0)
    p0 = swe.wave_phase(m, h0)

    def diag(t, h, u):
        return (t / DAY, mod.mass(h) / M0 - 1, mod.energy(h, u) / E0 - 1,
                swe.wave_phase(m, h), swe.wave_amplitude(m, h))
    h, u, dt, n, ser, wall, ok = integrate(mod, h0.copy(), u0.copy(),
                                           14.0, dt, diag=diag)
    s = np.array(ser)
    # unwrap the crest longitude (period 2 pi / R) to get the drift
    ph = np.unwrap(np.concatenate([[p0], s[:, 3]]) * 4) / 4
    days = np.concatenate([[0.0], s[:, 0]])
    speed = np.polyfit(days, ph, 1)[0]                 # rad / day
    np.savez_compressed(os.path.join(OUT, f"v2_tc6_L{level}.npz"), h=h, h0=h0,
                        lon=m.lonCell, lat=m.latCell, series=s)
    a0 = swe.wave_amplitude(m, h0)
    record({"test": "TC6", "level": level, "dt": dt, "steps": n, "ok": ok,
            "mass_rel_max": float(np.abs(s[:, 1]).max()),
            "energy_rel_end": float(s[-1, 2]),
            "energy_rel_maxabs": float(np.abs(s[:, 2]).max()),
            "speed_deg_day": float(np.degrees(speed)),
            "haurwitz_deg_day": float(np.degrees(swe.haurwitz_speed() * DAY)),
            "speed_ratio": float(speed / (swe.haurwitz_speed() * DAY)),
            "wave4_amp_m_start": float(a0),
            "wave4_amp_ratio_end": float(s[-1, 4] / a0),
            "wave4_amp_ratio_min": float(s[:, 4].min() / a0),
            "wave4_amp_ratio_max": float(s[:, 4].max() / a0),
            "wall_s": wall, "us_per_cell_step": wall / n / m.nCells * 1e6})


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "q0":
        q0()
    elif a[0] == "mesh":
        get_mesh(int(a[1]))
    elif a[0] == "tc2":
        tc2(int(a[1]), float(a[2]) if len(a) > 2 else 0.25)
    elif a[0] == "tc5":
        tc5(int(a[1]), float(a[2]) if len(a) > 2 else 1.0)
    elif a[0] == "tc6":
        tc6(int(a[1]))
