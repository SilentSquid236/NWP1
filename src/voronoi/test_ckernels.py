"""
Test V3d (v3d_predictions.txt): compiled Voronoi kernels against NumPy.

    python test_ckernels.py MESH.npz k1        exactness (K1)
    python test_ckernels.py MESH.npz bench     speed (K3, K4, K5)
    python test_ckernels.py MESH.npz k2        6 h regional run, C vs NumPy (K2)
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


def k1(g):
    rng = np.random.default_rng(7)
    out = {}
    r = rg.RegionalMesh(g, rg.domain_mask(g))
    for name, m, npop, cop in (("global", g, TRiSK(g), ck.CTRiSK(g)),
                               ("regional", r, rg.RegionalTRiSK(r),
                                ck.CRegionalTRiSK(r))):
        u = rng.standard_normal(m.nEdges)
        q = rng.standard_normal(m.nEdges)
        h = rng.standard_normal(m.nCells)
        out[f"{name}_perp_flux"] = rel(cop.perp_flux(u, q),
                                       TRiSK.perp_flux(npop, u, q))
        out[f"{name}_perp"] = rel(cop.perp(u), TRiSK.perp(npop, u))
        out[f"{name}_cell_to_vertex"] = rel(cop.cell_to_vertex(h),
                                            TRiSK.cell_to_vertex(npop, h))
    out["K1_pass"] = all(v < 1e-14 for v in out.values())
    return out


def best(fn, reps=7):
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
    h, u, b = swe.case5(g)
    hr, ur = h[r.globalCell], u[r.globalEdge]
    q = np.random.default_rng(1).standard_normal(r.nEdges)
    npop = rg.RegionalTRiSK(r)
    for th in (1, 2, 4):
        cop = ck.CRegionalTRiSK(r, threads=th)
        out[f"perp_flux_c_ms_{th}thr"] = best(lambda: cop.perp_flux(ur, q)) * 1e3
    cop = ck.CRegionalTRiSK(r, threads=1)
    out["perp_flux_numpy_ms"] = best(lambda: TRiSK.perp_flux(npop, ur, q)) * 1e3
    mn = swe.ShallowWaterSphere(r, npop)
    mc = swe.ShallowWaterSphere(r, cop)
    out["tend_numpy_ms"] = best(lambda: mn.tendencies(hr, ur)) * 1e3
    out["tend_c_ms_1thr"] = best(lambda: mc.tendencies(hr, ur)) * 1e3

    def step(mod):
        hh, uu = hr, ur
        for _ in range(10):
            hh, uu = mod.step(hh, uu, 1.0)
    out["step_numpy_us_per_cell"] = best(lambda: step(mn), 3) / 10 / r.nCells * 1e6
    out["step_c_us_per_cell_1thr"] = best(lambda: step(mc), 3) / 10 / r.nCells * 1e6
    ny = nx = 255                                  # ~65 000 cells
    sw = ShallowWaterModel(CGrid(nx, ny, 12e3, 12e3), H=5960.0)
    sw.h += np.random.default_rng(0).standard_normal((ny, nx))
    dt = 0.5 * sw.max_dt()
    st = (sw.u.copy(), sw.v.copy(), sw.h.copy())

    def run_c():
        sw.u, sw.v, sw.h = (a.copy() for a in st)
        for _ in range(10):
            sw.step(dt)
    out["cgrid_us_per_cell"] = best(run_c, 3) / 10 / (nx * ny) * 1e6
    out["K3_perp_flux_speedup"] = out["perp_flux_numpy_ms"] / out["perp_flux_c_ms_1thr"]
    out["K3_tend_speedup"] = out["tend_numpy_ms"] / out["tend_c_ms_1thr"]
    out["K4_ratio_to_cgrid"] = out["step_c_us_per_cell_1thr"] / out["cgrid_us_per_cell"]
    out["K4_numpy_ratio_to_cgrid"] = out["step_numpy_us_per_cell"] / out["cgrid_us_per_cell"]
    out["K5_two_thread_speedup"] = out["perp_flux_c_ms_1thr"] / out["perp_flux_c_ms_2thr"]
    return out


def k2(g):
    out = {}
    h, u, fv = swe.case2(g, np.pi / 4)
    dt0 = swe.ShallowWaterSphere(g, TRiSK(g), fv=fv).max_dt(h, u)
    r = rg.RegionalMesh(g, rg.domain_mask(g))
    hr, ur = h[r.globalCell], u[r.globalEdge]
    lbc = (lambda t, hb=hr.copy(), ub=ur.copy(): (hb, ub))
    n = int(np.ceil(6 * 3600 / dt0))
    dt = 6 * 3600 / n
    res = {}
    for name, op in (("numpy", rg.RegionalTRiSK(r)),
                     ("c", ck.CRegionalTRiSK(r, threads=1))):
        mod = rg.RegionalShallowWater(r, op, lbc, fv=fv[r.globalVertex])
        hh, uu = hr.copy(), ur.copy()
        t0 = time.time()
        for _ in range(n):
            hh, uu = mod.step(hh, uu, dt)
        out[f"wall_s_{name}"] = time.time() - t0
        res[name] = (hh, uu)
    out["K2_h_rel"] = rel(res["c"][0], res["numpy"][0])
    out["K2_u_rel"] = rel(res["c"][1], res["numpy"][1])
    out["K2_err_vs_exact_numpy_rms_m"] = float(np.sqrt(np.mean((res["numpy"][0] - hr) ** 2)))
    out["K2_err_vs_exact_c_rms_m"] = float(np.sqrt(np.mean((res["c"][0] - hr) ** 2)))
    return out


if __name__ == "__main__":
    g = VoronoiMesh.load(sys.argv[1])
    what = sys.argv[2]
    res = {"k1": k1, "bench": bench, "k2": k2}[what](g)
    res = {"test": what, **res}
    print(json.dumps(res, indent=1))
    with open(os.environ.get("VORONOI_OUT", ".") + "/v3d_results.jsonl", "a") as f:
        f.write(json.dumps(res) + "\n")
