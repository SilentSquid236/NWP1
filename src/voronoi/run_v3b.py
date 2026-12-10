"""
Stage V3b runs (predictions: v3b_predictions.txt).

    python run_v3b.py b1                cut exactness and zone counts
    python run_v3b.py JOB               JOB in g1 r1 g2 r2:
        g1  case 2, global V3a mesh, 24 h (snapshots at 6 h and 24 h)
        r1  case 2, regional mesh, exact driving data, 24 h
        g2  case 2 + gravity-wave pulse, global mesh, 6 h
        r2  same, regional mesh, driving data = steady case 2, 6 h
    python run_v3b.py score             compare the saved runs

Environment: VORONOI_MESH (default meshes/ontario_1p5_12km_v1.npz),
VORONOI_OUT (default this directory).
"""
import json
import os
import sys
import time

import numpy as np

from mesh import VoronoiMesh
from operators import TRiSK
import regional as rg
import swe

HERE = os.path.dirname(os.path.abspath(__file__))
MESH = os.environ.get("VORONOI_MESH",
                      os.path.join(HERE, "meshes", "ontario_1p5_12km_v1.npz"))
OUT = os.environ.get("VORONOI_OUT", HERE)
PULSE = (41.0, -72.0, 50.0, 150e3)        # lat, lon, amplitude m, radius m


def setup(regional):
    g = VoronoiMesh.load(MESH)
    h, u, fv = swe.case2(g, np.pi / 4)
    gm = swe.ShallowWaterSphere(g, TRiSK(g), fv=fv)
    dt = gm.max_dt(h, u)              # same dt for global and regional runs
    if not regional:
        return g, gm, h, u, dt, None
    r = rg.RegionalMesh(g, rg.domain_mask(g))
    hr, ur = h[r.globalCell], u[r.globalEdge]
    lbc = (lambda t, hb=hr.copy(), ub=ur.copy(): (hb, ub))
    rm = rg.RegionalShallowWater(r, rg.RegionalTRiSK(r), lbc,
                                 fv=fv[r.globalVertex])
    return r, rm, hr, ur, dt, g


def pulse(m, h):
    la, lo, A, R = PULSE
    x0 = np.array([np.cos(np.radians(la)) * np.cos(np.radians(lo)),
                   np.cos(np.radians(la)) * np.sin(np.radians(lo)),
                   np.sin(np.radians(la))])
    d = m.radius * np.arccos(np.clip(m.xCell @ x0, -1, 1))
    return h + A * np.exp(-(d / R) ** 2)


def b1():
    g = VoronoiMesh.load(MESH)
    t0 = time.time()
    og = TRiSK(g)
    tg = time.time() - t0
    r = rg.RegionalMesh(g, rg.domain_mask(g))
    t0 = time.time()
    orr = rg.RegionalTRiSK(r)
    tr = time.time() - t0
    rng = np.random.default_rng(3)
    h = rng.standard_normal(g.nCells)
    u = rng.standard_normal(g.nEdges)
    q = rng.standard_normal(g.nVertices)
    hc, ue, qv = h[r.globalCell], u[r.globalEdge], q[r.globalVertex]
    comp = r.complete
    both = comp[r.cellsOnEdge[:, 0]] & comp[r.cellsOnEdge[:, 1]]

    def rel(a, b):
        return float(np.abs(a - b).max() / np.abs(b).max())
    res = {
        "grad": rel(orr.grad(hc), og.grad(h)[r.globalEdge]),
        "div": rel(orr.div(ue)[comp], og.div(u)[r.globalCell][comp]),
        "curl": rel(orr.curl(ue), og.curl(u)[r.globalVertex]),
        "kinetic_energy": rel(orr.kinetic_energy(ue)[comp],
                              og.kinetic_energy(u)[r.globalCell][comp]),
        "cell_to_vertex": rel(orr.cell_to_vertex(hc),
                              og.cell_to_vertex(h)[r.globalVertex]),
        "vertex_to_cell": rel(orr.vertex_to_cell(qv)[comp],
                              og.vertex_to_cell(q)[r.globalCell][comp]),
        "perp": rel(orr.perp(ue)[both], og.perp(u)[r.globalEdge][both]),
    }
    out = {"test": "B1", **r.check(), **res,
           "weights_s_global": tg, "weights_s_regional": tr}
    print(json.dumps(out))
    with open(os.path.join(OUT, "v3b_results.jsonl"), "a") as f:
        f.write(json.dumps(out) + "\n")


def job(name):
    regional = name.startswith("r")
    m, mod, h, u, dt, _ = setup(regional)
    hours = 24.0 if name.endswith("1") else 6.0
    if name.endswith("2"):
        h = pulse(m, h)
    n = int(np.ceil(hours * 3600 / dt))
    dt = hours * 3600 / n
    snaps = {}
    snap_at = {int(round(6 * 3600 / dt)): "h6", n: "h24" if hours == 24 else "h6"}
    t0 = time.time()
    ok = True
    for k in range(1, n + 1):
        h, u = mod.step(h, u, dt)
        if k in snap_at:
            snaps[snap_at[k]] = h.copy()
        if k % 2000 == 0:
            if not np.isfinite(h).all():
                ok = False
                break
            print(f"{name}: step {k}/{n}, {time.time()-t0:.0f} s", flush=True)
    wall = time.time() - t0
    np.savez_compressed(os.path.join(OUT, f"v3b_{name}.npz"), **snaps)
    rec = {"test": name, "cells": int(m.nCells), "dt": dt, "steps": n,
           "ok": bool(ok and np.isfinite(h).all()), "wall_s": wall,
           "us_per_cell_step": wall / n / m.nCells * 1e6}
    print(json.dumps(rec))
    with open(os.path.join(OUT, "v3b_results.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")


def score():
    import mesh_vr as mv
    g = VoronoiMesh.load(MESH)
    r = rg.RegionalMesh(g, rg.domain_mask(g))
    h_exact, _, _ = swe.case2(g, np.pi / 4)
    L = {k: dict(np.load(os.path.join(OUT, f"v3b_{k}.npz")))
         for k in ("g1", "r1", "g2", "r2")}
    A = r.areaCell
    cg = r.globalCell
    lat, lon = np.degrees(r.latCell), np.degrees(r.lonCell)
    dp = mv.box_distance_km(lat, lon, mv.PATCH)
    interior = r.cellLayer > r.n_spec + r.n_relax
    he = h_exact[cg]

    def rms(x, s):
        return float(np.sqrt(np.sum(A[s] * x[s] ** 2) / np.sum(A[s])))
    out = {"test": "score"}
    # B3: global run error on the domain cells
    eg = L["g1"]["h24"][cg] - he
    out["B3_l2_domain"] = float(np.sqrt(np.sum(A * eg ** 2) / np.sum(A * he ** 2)))
    for name, s in (("box", dp == 0),
                    ("transition", (dp > 0) & (dp < mv.TRANSITION_KM)),
                    ("12km", dp >= mv.TRANSITION_KM)):
        out[f"B3_rms_err_m_{name}"] = rms(eg, s)
        out[f"B3_max_err_m_{name}"] = float(np.abs(eg[s]).max())
    # B4: regional minus global, inside the zones
    dr = L["r1"]["h24"] - L["g1"]["h24"][cg]
    out["B4_rms_diff_interior_m"] = rms(dr, interior)
    out["B4_rms_global_err_interior_m"] = rms(eg, interior)
    out["B4_ratio"] = out["B4_rms_diff_interior_m"] / out["B4_rms_global_err_interior_m"]
    # distance of the largest interior difference from the domain edge
    la1, lo1, la2, lo2 = 37.0, -85.0, 47.5, -66.0
    dedge = np.minimum.reduce([(lat - la1) * 111.2, (la2 - lat) * 111.2,
                               (lon - lo1) * 111.2 * np.cos(np.radians(lat)),
                               (lo2 - lon) * 111.2 * np.cos(np.radians(lat))])
    i = np.argmax(np.where(interior, np.abs(dr), -1))
    out["B4_max_diff_m"] = float(np.abs(dr[i]))
    out["B4_max_diff_km_from_edge"] = float(dedge[i])
    out["B4_rms_diff_m_within_100km"] = rms(dr, interior & (dedge < 100))
    out["B4_rms_diff_m_beyond_100km"] = rms(dr, interior & (dedge >= 100))
    # B5: pulse; remove each mesh's own steady-run evolution
    sig = L["g2"]["h6"][cg] - L["g1"]["h6"][cg]
    refl = (L["r2"]["h6"] - L["r1"]["h6"]) - sig
    out["B5_rms_signal_m"] = rms(sig, interior)
    out["B5_rms_reflection_m"] = rms(refl, interior)
    out["B5_ratio"] = out["B5_rms_reflection_m"] / out["B5_rms_signal_m"]
    out["B5_max_signal_m"] = float(np.abs(sig[interior]).max())
    out["B5_max_reflection_m"] = float(np.abs(refl[interior]).max())
    print(json.dumps(out, indent=1))
    with open(os.path.join(OUT, "v3b_results.jsonl"), "a") as f:
        f.write(json.dumps(out) + "\n")
    np.savez_compressed(os.path.join(OUT, "v3b_fields.npz"), lat=lat, lon=lon,
                        err_g1=eg, diff_r1=dr, signal=sig, reflection=refl,
                        layer=r.cellLayer)


if __name__ == "__main__":
    a = sys.argv[1]
    if a == "b1":
        b1()
    elif a == "score":
        score()
    else:
        job(a)
