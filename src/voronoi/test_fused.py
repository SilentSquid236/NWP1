"""
Test V3f (v3f_predictions.txt): the fused C shallow-water tendency.

    python test_fused.py MESH.npz f1      exactness against NumPy (F1)
    python test_fused.py MESH.npz f2      6 h regional run, fused vs NumPy (F2)
    python test_fused.py MESH.npz bench   cost per cell and threads (F3, F4)
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "dynamics"))

from mesh import VoronoiMesh                       # noqa: E402
from operators import TRiSK                        # noqa: E402
import ckernels as ck                              # noqa: E402
import regional as rg                              # noqa: E402
import swe                                         # noqa: E402


def rel(a, b):
    return float(np.abs(a - b).max() / np.abs(b).max())


def f1(g):
    out = {}
    rng = np.random.default_rng(11)
    h, u, b = swe.case5(g)
    h = h + 20 * rng.standard_normal(g.nCells)
    u = u + 2 * rng.standard_normal(g.nEdges)
    op = TRiSK(g)
    ref = swe.ShallowWaterSphere(g, op, b=b).tendencies(h, u)
    got = ck.CShallowWater(g, op, b=b).tendencies(h, u)
    out["global_dh"], out["global_du"] = rel(got[0], ref[0]), rel(got[1], ref[1])
    r = rg.RegionalMesh(g, rg.domain_mask(g))
    hr, ur, br = h[r.globalCell], u[r.globalEdge], b[r.globalCell]
    fv = 2 * swe.OMEGA * r.xVertex[:, 2]
    lbc = (lambda t: (hr, ur))
    opr = rg.RegionalTRiSK(r)
    ref = rg.RegionalShallowWater(r, opr, lbc, b=br, fv=fv).tendencies(hr, ur)
    got = ck.CRegionalShallowWater(r, opr, lbc, b=br, fv=fv).tendencies(hr, ur)
    # compare where the stencils are whole (layer > 1 cells, layer > 2 edges)
    sc, se = r.cellLayer > 1, r.edgeLayer > 2
    out["regional_dh"] = rel(got[0][sc], ref[0][sc])
    out["regional_du"] = rel(got[1][se], ref[1][se])
    out["F1_pass"] = all(v < 1e-12 for v in out.values())
    return out


def f2(g):
    out = {}
    h, u, fv = swe.case2(g, np.pi / 4)
    dt0 = swe.ShallowWaterSphere(g, TRiSK(g), fv=fv).max_dt(h, u)
    r = rg.RegionalMesh(g, rg.domain_mask(g))
    hr, ur = h[r.globalCell], u[r.globalEdge]
    lbc = (lambda t, hb=hr.copy(), ub=ur.copy(): (hb, ub))
    n = int(np.ceil(6 * 3600 / dt0))
    dt = 6 * 3600 / n
    opr = rg.RegionalTRiSK(r)
    res = {}
    for name, mod in (
            ("numpy", rg.RegionalShallowWater(r, opr, lbc, fv=fv[r.globalVertex])),
            ("fused", ck.CRegionalShallowWater(r, opr, lbc, fv=fv[r.globalVertex]))):
        hh, uu = hr.copy(), ur.copy()
        t0 = time.time()
        for _ in range(n):
            hh, uu = mod.step(hh, uu, dt)
        out[f"wall_s_{name}"] = time.time() - t0
        res[name] = (hh, uu)
    out["steps"] = n
    out["F2_h_rel"] = rel(res["fused"][0], res["numpy"][0])
    out["F2_u_rel"] = rel(res["fused"][1], res["numpy"][1])
    interior = r.cellLayer > r.n_spec + r.n_relax
    e = res["fused"][0] - hr
    out["err_vs_exact_interior_rms_m"] = float(np.sqrt(np.mean(e[interior] ** 2)))
    out["err_vs_exact_interior_max_m"] = float(np.abs(e[interior]).max())
    return out


def best(fn, reps=3):
    t = []
    for _ in range(reps):
        t0 = time.perf_counter()
        fn()
        t.append(time.perf_counter() - t0)
    return min(t)


def bench(g):
    from grid import CGrid
    from shallow_water import ShallowWaterModel
    out = {}
    r = rg.RegionalMesh(g, rg.domain_mask(g))
    h, u, fv = swe.case2(g, np.pi / 4)
    hr, ur = h[r.globalCell], u[r.globalEdge]
    lbc = (lambda t: (hr, ur))
    opr = rg.RegionalTRiSK(r)
    for th in (1, 2, 4):
        mod = ck.CRegionalShallowWater(r, opr, lbc, fv=fv[r.globalVertex],
                                       threads=th)

        def step():
            hh, uu = hr, ur
            for _ in range(20):
                hh, uu = mod.step(hh, uu, 1.0)
        out[f"step_us_per_cell_{th}thr"] = best(step) / 20 / r.nCells * 1e6
    ny = nx = 255
    sw = ShallowWaterModel(CGrid(nx, ny, 12e3, 12e3), H=5960.0)
    sw.h += np.random.default_rng(0).standard_normal((ny, nx))
    dt = 0.5 * sw.max_dt()
    st = (sw.u.copy(), sw.v.copy(), sw.h.copy())

    def run_c():
        sw.u, sw.v, sw.h = (a.copy() for a in st)
        for _ in range(20):
            sw.step(dt)
    out["cgrid_us_per_cell"] = best(run_c) / 20 / (nx * ny) * 1e6
    out["F3_ratio_1thr"] = out["step_us_per_cell_1thr"] / out["cgrid_us_per_cell"]
    out["F4_speedup_4thr"] = out["step_us_per_cell_1thr"] / out["step_us_per_cell_4thr"]
    return out


if __name__ == "__main__":
    g = VoronoiMesh.load(sys.argv[1])
    what = sys.argv[2]
    res = {"test": what, **{"f1": f1, "f2": f2, "bench": bench}[what](g)}
    print(json.dumps(res, indent=1))
    with open(os.environ.get("VORONOI_OUT", ".") + "/v3f_results.jsonl", "a") as fh:
        fh.write(json.dumps(res) + "\n")
