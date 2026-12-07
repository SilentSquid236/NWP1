"""
Test V3c scoring (v3c_predictions.txt): defects (M), operator error (E) and
a 6 h regional case-2 run (T) for one mesh variant.

    python score_v3c.py MESH.npz LABEL TRANSITION_KM [OUT_DIR]

Appends one JSON line to OUT_DIR/v3c_results.jsonl.
"""
import json
import os
import sys
import time

import numpy as np

from mesh import VoronoiMesh
from operators import TRiSK
import mesh_vr as mv
import regional as rg
import swe


def regions(lat, lon, ramp):
    dp = mv.box_distance_km(lat, lon, mv.PATCH)
    dd = mv.box_distance_km(lat, lon, mv.DOMAIN)
    return {"box": (dp == 0) & (dd == 0),
            "ring": (dp > 0) & (dp < ramp) & (dd == 0),
            "ring200": (dp > 0) & (dp < 200) & (dd == 0),
            "12km": (dp >= ramp) & (dd == 0)}


def gaussians(ramp):
    """8 centres 100 km outside the box, round the outline."""
    c = mv._box_contour(100.0)
    idx = np.linspace(0, len(c), 9)[:-1].astype(int)
    ll = np.radians(c[idx])
    return np.stack([np.cos(ll[:, 0]) * np.cos(ll[:, 1]),
                     np.cos(ll[:, 0]) * np.sin(ll[:, 1]), np.sin(ll[:, 0])], 1)


def field(x, centres, R, L=150e3):
    """F, surface gradient, surface Laplacian of a sum of Gaussians in the
    chord distance (exact on the sphere)."""
    l2 = (L / R) ** 2
    F = np.zeros(len(x))
    g = np.zeros_like(x)
    H = np.zeros((len(x), 3, 3))
    for c in centres:
        d = x - c
        f = np.exp(-np.sum(d * d, 1) / l2)
        F += f
        g += -2 * d / l2 * f[:, None]
        H += f[:, None, None] * (4 * d[:, :, None] * d[:, None, :] / l2 ** 2
                                 - 2 * np.eye(3)[None] / l2)
    xg = np.sum(x * g, 1)
    sg = (g - xg[:, None] * x) / R
    lap = (np.trace(H, axis1=1, axis2=2) - np.einsum("ni,nij,nj->n", x, H, x)
           - 2 * xg) / R ** 2
    return F, sg, lap


def main(path, label, ramp, out):
    mv.TRANSITION_KM = ramp
    t0 = time.time()
    g = VoronoiMesh.load(path)
    lat, lon = np.degrees(g.latCell), np.degrees(g.lonCell)
    reg = regions(lat, lon, ramp)
    rec = {"label": label, "mesh": os.path.basename(path), "ramp_km": ramp,
           "cells_global": int(g.nCells),
           "cells_domain": int(sum(reg[k].sum() for k in ("box", "ring", "12km")))}
    for k, s in reg.items():
        rec[f"M_nonhex_{k}"] = int((g.nEdgesOnCell[s] != 6).sum())
        rec[f"cells_{k}"] = int(s.sum())
    # E: operator error of div(grad F)
    op = TRiSK(g)
    F, _, lap = field(g.xCell, gaussians(ramp), g.radius)
    err = op.div(op.grad(F)) - lap
    scale = np.abs(lap).max()
    for k, s in reg.items():
        rec[f"E_max_{k}"] = float(np.abs(err[s]).max() / scale)
        rec[f"E_rms_{k}"] = float(np.sqrt(np.mean(err[s] ** 2)) / scale)
    # T: regional case 2, exact driving data, 6 h
    h, u, fv = swe.case2(g, np.pi / 4)
    gm = swe.ShallowWaterSphere(g, op, fv=fv)
    dt = gm.max_dt(h, u)
    r = rg.RegionalMesh(g, rg.domain_mask(g))
    hr, ur = h[r.globalCell], u[r.globalEdge]
    lbc = (lambda t, hb=hr.copy(), ub=ur.copy(): (hb, ub))
    # C operators (test V3d: equal to NumPy to 1e-14 over a 6 h run)
    try:
        from ckernels import CRegionalTRiSK as OpR
    except Exception:
        OpR = rg.RegionalTRiSK
    rm = rg.RegionalShallowWater(r, OpR(r), lbc, fv=fv[r.globalVertex])
    n = int(np.ceil(6 * 3600 / dt))
    dt = 6 * 3600 / n
    hh, uu = hr.copy(), ur.copy()
    t1 = time.time()
    for k in range(n):
        hh, uu = rm.step(hh, uu, dt)
    rec["T_wall_s"] = time.time() - t1
    rec["T_dt"] = dt
    rec["T_ok"] = bool(np.isfinite(hh).all())
    e = hh - hr
    interior = r.cellLayer > r.n_spec + r.n_relax
    rl, ro = np.degrees(r.latCell), np.degrees(r.lonCell)
    for k, s in regions(rl, ro, ramp).items():
        s = s & interior
        rec[f"T_max_{k}_m"] = float(np.abs(e[s]).max())
        rec[f"T_rms_{k}_m"] = float(np.sqrt(np.mean(e[s] ** 2)))
    ne = r.nEdgesOnCell
    rec["T_rms_nonhex_m"] = float(np.sqrt(np.mean(e[interior & (ne != 6)] ** 2)))
    rec["T_rms_hex_m"] = float(np.sqrt(np.mean(e[interior & (ne == 6)] ** 2)))
    rec["total_s"] = time.time() - t0
    np.savez_compressed(os.path.join(out, f"v3c_T_{label}.npz"), err=e,
                        lat=rl, lon=ro, nedges=ne, layer=r.cellLayer)
    print(json.dumps(rec, indent=1))
    with open(os.path.join(out, "v3c_results.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], float(sys.argv[3]),
         sys.argv[4] if len(sys.argv) > 4 else ".")
