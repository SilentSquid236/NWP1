"""
Test P90 (P-90): does the del^4 diffusion of theta along sigma surfaces make
wind from an atmosphere at rest over terrain in the production core, and does
diffusing theta - theta_ref(p) ("tref") remove it?  Predictions:
p90_predictions.txt (md5 b1f4e781), written before this file.

    python p90_rest_test.py CASE [ETOPO_NPZ] > out.jsonl
    CASE: r1 | r2 | r3 | r4 | q5 | q7

Arms: OLD (theta_diffusion="level_mean"), NEW ("tref"), OFF (hyper = 0).
One JSON line per arm and case.
"""
import json
import sys
import os
import time

import numpy as np
np.seterr(all="ignore")

from grid import CGrid
from sigma import SigmaLevels, RD, G0, P0, KAPPA, smooth_terrain, terrain_slope
from primitive_sigma import PrimitiveSigma

DOMAIN = {"lat_min": 37.0, "lat_max": 47.5, "lon_min": -82.0, "lon_max": -66.0}
NY, NX = 97, 110
ARMS = os.environ.get("P90_ARMS", "OLD,NEW,OFF").split(",")
HEIGHTS = [float(x) for x in os.environ.get("P90_HEIGHTS", "1200,2500,4000").split(",")]          # production 12 km grid (forecast.build_grid)


def production_grid():
    lat0 = 0.5 * (DOMAIN["lat_min"] + DOMAIN["lat_max"])
    dy = (DOMAIN["lat_max"] - DOMAIN["lat_min"]) * 111_132.0 / NY
    dx = (DOMAIN["lon_max"] - DOMAIN["lon_min"]) * 111_320.0 * np.cos(np.radians(lat0)) / NX
    om = 7.2921e-5
    return CGrid(NX, NY, dx, dy, f0=2 * om * np.sin(np.radians(lat0)),
                 beta=2 * om * np.cos(np.radians(lat0)) / 6.371e6, edge_mode="replicate")


def real_terrain(npz, gr):
    """3 km ETOPO (same box) averaged to 12 km cell areas, then limit_slope 0.0086."""
    h3 = np.load(npz)["terrain"].astype(float)
    ny3, nx3 = h3.shape
    # cell edges of the 12 km grid in 3 km index space; area-weighted average
    def weights(n_out, n_in):
        W = np.zeros((n_out, n_in))
        e = np.linspace(0, n_in, n_out + 1)
        for i in range(n_out):
            for j in range(int(e[i]), min(n_in, int(np.ceil(e[i + 1])))):
                W[i, j] = max(0.0, min(e[i + 1], j + 1) - max(e[i], j))
        return W / W.sum(1, keepdims=True)
    h = weights(NY, ny3) @ h3 @ weights(NX, nx3).T
    g = CGrid(NX, NY, gr.dx, gr.dy, edge_mode="replicate")
    raw = terrain_slope(h, g)
    if raw > 0.0086:
        h, n, s = smooth_terrain(h, g, target_slope=0.0086, max_passes=200)
        h = np.clip(h, 0.0, None)
    else:
        n, s = 0, raw
    return h, raw, n, s


def isothermal(m, T0=260.0):
    p_s = 101325.0 * np.exp(-G0 * m.terrain / (RD * T0))
    m.pi = p_s - m.lev.p_top
    m.theta = T0 / (m.lev.pressure(m.pi) / P0) ** KAPPA


def standard(m):
    """ICAO: 288.15 K, 6.5 K/km to 11 km (216.65 K), isothermal above."""
    T0, G, ps0 = 288.15, 0.0065, 101325.0
    e = G0 / (RD * G)
    m.pi = ps0 * (1 - G * m.terrain / T0) ** e - m.lev.p_top
    p = m.lev.pressure(m.pi)
    p_trop = ps0 * (216.65 / T0) ** e
    T = np.where(p > p_trop, T0 * (p / ps0) ** (1 / e), 216.65)
    m.theta = T * (P0 / p) ** KAPPA


def make(gr, h, arm, physics=False):
    lev = SigmaLevels(20)
    kw = {} if physics else dict(mixing=False, drag=False, convection=False)
    m = PrimitiveSigma(gr, lev, terrain=h, hyper=0.0 if arm == "OFF" else None, **kw)
    m.theta_diffusion = "tref" if arm == "NEW" else "level_mean"
    return m


def run(m, hours, marks):
    dt = m.max_dt()
    out, t = {}, 0
    t0 = time.time()
    for hr in marks:
        m.run((hr - t) * 3600, dt=dt)
        t = hr
        u = max(np.abs(m.u).max(), np.abs(m.v).max())
        out[f"umax_{hr}h"] = float(u) if np.isfinite(m.u).all() else float("nan")
    out["dt"] = dt
    out["wall_s"] = time.time() - t0
    return out


def main(case, npz=None):
    if case == "r1":
        for hgt in HEIGHTS:
            gr = CGrid(90, 88, 12e3, 12e3, f0=9.81e-5, beta=1.69e-11, edge_mode="replicate")
            h = hgt * np.exp(-(((gr.Xc - gr.Lx / 2) / 250e3) ** 2 +
                               ((gr.Yc - gr.Ly / 2) / 250e3) ** 2))
            for arm in ARMS:
                m = make(gr, h, arm)
                isothermal(m)
                r = run(m, 12, (6, 12))
                print(json.dumps(dict(case=case, height=hgt, arm=arm, **r)), flush=True)
        return
    if case in ("r2", "r3", "r4"):
        gr = production_grid()
        h, raw, n, s = real_terrain(npz, gr)
        info = dict(h_max=float(h.max()), slope_raw=float(raw), passes=int(n), slope=float(s))
        for arm in ARMS:
            m = make(gr, h, arm, physics=(case == "r4"))
            (standard if case == "r3" else isothermal)(m)
            r = run(m, 12, (1, 3, 6, 12))
            print(json.dumps(dict(case=case, arm=arm, **info, **r)), flush=True)
        return
    if case == "q5":
        # flat ground, uniform p_s, a non-trivial theta field: tendencies must agree
        gr = production_grid()
        rng = np.random.default_rng(0)
        res = {}
        for arm in ("OLD", "NEW"):
            m = make(gr, None, arm)
            standard(m)
            m.theta = m.theta + rng.standard_normal(m.theta.shape) * 0.5 if arm == "OLD" else m.theta
            res[arm] = m
        res["NEW"].theta = res["OLD"].theta.copy()
        m0, m1 = res["OLD"], res["NEW"]
        for m in (m0, m1):
            m.u = np.random.default_rng(1).standard_normal(m.u.shape)
            m.v = np.random.default_rng(2).standard_normal(m.v.shape)
        t0 = m0.tendencies(m0.u, m0.v, m0.theta, m0.pi)
        t1 = m1.tendencies(m1.u, m1.v, m1.theta, m1.pi)
        d = np.abs(t0[2] - t1[2]).max() / np.abs(t0[2]).max()
        print(json.dumps(dict(case=case, rel_max_diff_dtheta=float(d),
                              other_max_diff=[float(np.abs(a - b).max()) for a, b in
                                              zip(t0[:2] + t0[3:], t1[:2] + t1[3:])])))
        return
    if case == "q7":
        gr = production_grid()
        h, *_ = real_terrain(npz, gr)
        for rep in range(3):
            for arm in ("OLD", "NEW"):
                m = make(gr, h, arm, physics=True)
                standard(m)
                dt = m.max_dt()
                m.step(dt)
                t0 = time.perf_counter()
                for _ in range(10):
                    m.step(dt)
                print(json.dumps(dict(case=case, arm=arm, rep=rep,
                                      s_per_step=(time.perf_counter() - t0) / 10)), flush=True)
        return
    raise SystemExit(f"unknown case {case}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
