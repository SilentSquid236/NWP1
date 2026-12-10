"""
Test V4d, D1-D5 (v4d_predictions.txt, md5 56485615): the C adiabatic
tendency against NumPy (single calls and a 200-step run) and its speed.

    python test_v4d.py MESH_D.npz TEST_MESH.npz [THREADS] > v4d_results.jsonl
"""
import json
import sys
import time

import numpy as np

from mesh import VoronoiMesh
from regional import RegionalMesh, RegionalTRiSK, domain_mask
from sigma_core import VoronoiSigma, jablonowski_williamson, rest_over_mountain
from sigma_regional import RegionalVoronoiSigma


def out(**k):
    print(json.dumps(k), flush=True)


def regional(path):
    g = VoronoiMesh.load(path)
    r = RegionalMesh(g, domain_mask(g))
    return r, RegionalTRiSK(r)


def rel(a, b):
    return float(np.abs(a - b).max() / np.abs(b).max())


def main(mesh_d, mesh_t, threads=2):
    r, op = regional(mesh_d)
    rng = np.random.default_rng(0)
    # D1 single-call equality
    for state in ("jw", "rest"):
        for td in ("tref", "level_mean"):
            for hn in ("spacing", "stencil"):
                m = VoronoiSigma(r, op=op, theta_diffusion=td, hyper_nu=hn)
                if state == "jw":
                    jablonowski_williamson(m)
                else:
                    rest_over_mountain(m, T=260.0, h0=1500.0, half_width=150e3,
                                       centre=(44.0, -75.0))
                m.u = m.u + rng.standard_normal(m.u.shape)
                m.theta = m.theta + 0.3 * rng.standard_normal(m.theta.shape)
                ref = m.tendencies(m.u, m.theta, m.pi)
                m.use_c(1)
                got = m.tendencies(m.u, m.theta, m.pi)
                out(test="D1", state=state, theta_diffusion=td, hyper_nu=hn,
                    du=rel(got[0], ref[0]), dtheta=rel(got[1], ref[1]), dpi=rel(got[2], ref[2]))
    # D3/D4 speed of the tendency on mesh D
    m = VoronoiSigma(r, op=op, hyper_nu="stencil")
    jablonowski_williamson(m)
    args = (m.u, m.theta, m.pi)
    def timeit(f, n=3):
        f(*args)
        best = 1e9
        for _ in range(n):
            t0 = time.perf_counter()
            f(*args)
            best = min(best, time.perf_counter() - t0)
        return best
    t_np = timeit(m.tendencies)
    m.use_c(1)
    t_c1 = timeit(m.tendencies, 5)
    m.use_c(threads)
    t_cn = timeit(m.tendencies, 5)
    out(test="D3", mesh="D", cells=r.nCells, numpy_s=t_np, c_1thread_s=t_c1, speedup=t_np / t_c1)
    out(test="D4", threads=threads, c_nthreads_s=t_cn, scaling=t_c1 / t_cn)
    # D5 whole step on mesh D, one thread
    probe = VoronoiSigma(r, op=op)
    jablonowski_williamson(probe)
    st = (probe.u.copy(), probe.theta.copy(), probe.pi.copy())
    dt = probe.max_dt()
    steps = {}
    for name in ("numpy", "c"):
        mm = RegionalVoronoiSigma(r, op=op, phi_s=probe.phi_s, dt=dt, lbc=lambda t: st)
        mm.u, mm.theta, mm.pi = (a.copy() for a in st)
        if name == "c":
            mm.use_c(1)
        mm.step()
        best = 1e9
        for _ in range(2):
            t0 = time.perf_counter()
            mm.step()
            best = min(best, time.perf_counter() - t0)
        steps[name] = best
    out(test="D5", numpy_step_s=steps["numpy"], c_step_s=steps["c"],
        speedup=steps["numpy"] / steps["c"], dt=dt)
    # D2 200-step run on the test mesh, everything on
    r2, op2 = regional(mesh_t)
    probe = VoronoiSigma(r2, op=op2)
    jablonowski_williamson(probe)
    st2 = (probe.u.copy(), probe.theta.copy(), probe.pi.copy())
    dt2 = probe.max_dt()
    runs = {}
    for name in ("numpy", "c"):
        mm = RegionalVoronoiSigma(r2, op=op2, phi_s=probe.phi_s, dt=dt2, lbc=lambda t: st2)
        mm.u, mm.theta, mm.pi = (a.copy() for a in st2)
        if name == "c":
            mm.use_c(threads)
        for _ in range(200):
            mm.step()
        runs[name] = mm
    a, b = runs["c"], runs["numpy"]
    out(test="D2", steps=200, max_du=float(np.abs(a.u - b.u).max()),
        max_dtheta=float(np.abs(a.theta - b.theta).max()), max_dpi=float(np.abs(a.pi - b.pi).max()),
        finite=bool(np.isfinite(a.u).all()))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 2)
