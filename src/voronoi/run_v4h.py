"""
Test V4h, H5 (v4h_predictions.txt, md5 2b1a4160): the cost of a mesh-D
large step with the Fortran physics against the V4f path (fused C small
steps, NumPy physics), on one and two threads.

    python run_v4h.py MESH_D.npz [THREADS_MAX=2] > v4h_cost.jsonl

Same setup as test_v4f.py F3: JW06 frozen as driving data, ns = 12,
everything on, one warm-up step, best of two timed steps. The time outside
threaded code is estimated from one and two threads by Amdahl's law,
T(n) = S + P / n  =>  S = 2 T(2) - T(1); it assumes the threaded part
scales perfectly, so it is an upper bound on the serial part's share only
if scaling is ideal (on two cores of a shared machine it may not be).
A cProfile of one Fortran step lists where the remaining Python time goes.
"""
import cProfile
import io
import json
import pstats
import sys
import time

import numpy as np

from mesh import VoronoiMesh
from regional import RegionalMesh, RegionalTRiSK, domain_mask
from sigma_core import VoronoiSigma, jablonowski_williamson
from sigma_regional import SplitRegionalVoronoiSigma


def out(**k):
    print(json.dumps(k), flush=True)


def main(path, tmax=2):
    g = VoronoiMesh.load(path)
    r = RegionalMesh(g, domain_mask(g))
    op = RegionalTRiSK(r)
    probe = VoronoiSigma(r, op=op)
    jablonowski_williamson(probe)
    st = (probe.u.copy(), probe.theta.copy(), probe.pi.copy())
    dt = 12 * probe.max_dt()

    def make(fortran, threads):
        m = SplitRegionalVoronoiSigma(r, op=op, phi_s=probe.phi_s, dt=dt, ns=12, lbc=lambda t: st)
        m.u, m.theta, m.pi = (a.copy() for a in st)
        m.use_c(threads)
        if fortran:
            m.use_fortran(threads)
        return m

    res = {}
    for name, fortran, thr in (("v4f_1t", False, 1), ("fortran_1t", True, 1),
                               ("v4f_2t", False, tmax), ("fortran_2t", True, tmax)):
        m = make(fortran, thr)
        m.step()
        best = 1e9
        for _ in range(2):
            t0 = time.perf_counter()
            m.step()
            best = min(best, time.perf_counter() - t0)
        res[name] = best
        out(arm=name, s_per_large_step=round(best, 3), finite=bool(np.isfinite(m.u).all()))
    serial = {k: 2 * res[f"{k}_2t"] - res[f"{k}_1t"] for k in ("v4f", "fortran")}
    out(test="H5", mesh="D", cells=r.nCells, dt=dt, s_per_large_step=res,
        speedup_1t=res["v4f_1t"] / res["fortran_1t"], serial_estimate_s=serial,
        day_1t_h=res["fortran_1t"] * 86400 / dt / 3600,
        day_2t_h=res["fortran_2t"] * 86400 / dt / 3600,
        pass_step=res["fortran_1t"] <= 3.6, pass_serial=serial["fortran"] <= 0.5)

    m = make(True, 1)
    m.step()
    pr = cProfile.Profile()
    pr.enable()
    m.step()
    pr.disable()
    s = io.StringIO()
    pstats.Stats(pr, stream=s).sort_stats("tottime").print_stats(12)
    out(profile_fortran_1t=s.getvalue().splitlines()[:40])


if __name__ == "__main__":
    main(sys.argv[1], *(int(a) for a in sys.argv[2:]))
