"""
Test V3e (v3e_predictions.txt): reflection at the regional edge, measured
against a reference cut whose own edge is ~1500 km further out.

    python run_v3e.py [OUT_DIR]

Uniform icosahedral mesh, level 8 (~30 km). Scaled by 2.5 from the
production 12 km edge: bump radius 300 km, relaxation rate 1/(10*7.22 s),
dt 9 s.
"""
import json
import os
import sys
import time

import numpy as np

from mesh import VoronoiMesh, icosahedral_triangulation
import regional as rg
import swe

try:
    from ckernels import CRegionalTRiSK as OpR
except Exception:                                    # no compiler
    OpR = rg.RegionalTRiSK

DOMAIN = (37.0, -85.0, 47.5, -66.0)
BIG = (24.0, -104.0, 60.5, -47.0)       # ~1450-1600 km beyond each side
PULSE = (41.0, -72.0, 50.0, 300e3)
RATE = 1.0 / (10 * 2.888 * 2.5)
DT = 9.0
HOURS = 4.0


def cut(g, box, n_relax):
    return rg.RegionalMesh(g, rg.domain_mask(g, box), n_spec=2, n_relax=n_relax)


def run(g, box, n_relax, weights, h0g, u0g, fv, hp, snaps=(1.0, 4.0)):
    r = cut(g, box, n_relax)
    hb, ub = h0g[r.globalCell], u0g[r.globalEdge]
    lbc = (lambda t, a=hb.copy(), b=ub.copy(): (a, b))
    m = rg.RegionalShallowWater(r, OpR(r), lbc, relax_weights=weights,
                                relax_rate=RATE, fv=fv[r.globalVertex])
    h, u = hp[r.globalCell].copy(), ub.copy()
    n = int(round(HOURS * 3600 / DT))
    out = {}
    want = {int(round(s * 3600 / DT)): s for s in snaps}
    for k in range(1, n + 1):
        h, u = m.step(h, u, DT)
        if k in want:
            out[want[k]] = h.copy()
    return r, out


def main(outdir):
    t0 = time.time()
    x, f = icosahedral_triangulation(8)
    g = VoronoiMesh(x, f)
    print(f"mesh: {g.nCells} cells, dcEdge {g.dcEdge.min()/1e3:.1f}-"
          f"{g.dcEdge.max()/1e3:.1f} km ({time.time()-t0:.0f} s)", flush=True)
    h0, u0, fv = swe.case2(g, np.pi / 4)
    la, lo, A, R = PULSE
    x0 = np.array([np.cos(np.radians(la)) * np.cos(np.radians(lo)),
                   np.cos(np.radians(la)) * np.sin(np.radians(lo)),
                   np.sin(np.radians(la))])
    d = g.radius * np.arccos(np.clip(g.xCell @ x0, -1, 1))
    hp = h0 + A * np.exp(-(d / R) ** 2)
    cases = {"E1_prod": (5, (1.0, 0.8, 0.6, 0.4, 0.2)),
             "E2_spec_only": (0, ()),
             "E3_relax10": (10, tuple(np.linspace(1.0, 0.1, 10)))}
    # reference: the BIG cut, production edge (its edge is too far to matter)
    rb, ref = run(g, BIG, *cases["E1_prod"], h0, u0, fv, hp)
    # map domain cells into the BIG cut
    pos = {c: i for i, c in enumerate(rb.globalCell)}
    # steady references (no pulse) on both cuts, to remove each cut's own
    # case-2 evolution
    _, refs = run(g, BIG, *cases["E1_prod"], h0, u0, fv, h0)
    res = {"test": "V3e", "cells_global": int(g.nCells),
           "cells_big": int(rb.nCells)}
    # one set of scoring cells for every variant: inside 12 layers of the
    # domain edge (the widest zone tested is 2 + 10 layers)
    inner = cut(g, DOMAIN, 10).cellLayer > 12
    for name, (nr, w) in cases.items():
        r, dom = run(g, DOMAIN, nr, w, h0, u0, fv, hp)
        _, doms = run(g, DOMAIN, nr, w, h0, u0, fv, h0)
        idx = np.array([pos[c] for c in r.globalCell])
        A_ = r.areaCell[inner]

        def rms(z):
            return float(np.sqrt(np.sum(A_ * z[inner] ** 2) / A_.sum()))
        sig1 = rms(ref[1.0][idx] - refs[1.0][idx])
        sig4 = rms(ref[4.0][idx] - refs[4.0][idx])
        refl = rms((dom[4.0] - doms[4.0]) - (ref[4.0][idx] - refs[4.0][idx]))
        res[f"{name}_cells"] = int(r.nCells)
        res[f"{name}_R"] = refl / sig1
        res[f"{name}_refl_rms_m"] = refl
        res["signal_rms_1h_m"] = sig1
        res["E4_signal_4h_over_1h"] = sig4 / sig1
        print(name, f"R = {refl/sig1:.4f}", flush=True)
    res["wall_s"] = time.time() - t0
    print(json.dumps(res, indent=1))
    with open(os.path.join(outdir, "v3e_results.jsonl"), "a") as fh:
        fh.write(json.dumps(res) + "\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ".")
