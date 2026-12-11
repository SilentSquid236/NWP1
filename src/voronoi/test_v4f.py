"""
Test V4f, F1, F3, F4 (v4f_predictions.txt, md5 f67310d6): the fused small-
step kernel against the NumPy small-step loop, and its cost on mesh D.
F2 (24 h) is run_v4e.py with the fused path (the default when C is on).

    python test_v4f.py TEST_MESH.npz MESH_D.npz > v4f_unit.jsonl
"""
import json
import sys
import time

import numpy as np

from mesh import VoronoiMesh
from regional import RegionalMesh, RegionalTRiSK, domain_mask
from sigma_core import VoronoiSigma, jablonowski_williamson
from sigma_regional import SplitRegionalVoronoiSigma


def out(**k):
    print(json.dumps(k), flush=True)


def setup(path, ns, threads):
    g = VoronoiMesh.load(path)
    r = RegionalMesh(g, domain_mask(g))
    op = RegionalTRiSK(r)
    probe = VoronoiSigma(r, op=op)
    jablonowski_williamson(probe)
    st = (probe.u.copy(), probe.theta.copy(), probe.pi.copy())
    dt = ns * probe.max_dt()
    def make(fused):
        m = SplitRegionalVoronoiSigma(r, op=op, phi_s=probe.phi_s, dt=dt, ns=ns, lbc=lambda t: st)
        m.u, m.theta, m.pi = (a.copy() for a in st)
        m.use_c(threads)
        m.fused = fused
        return m
    return make, r


def main(test_mesh, mesh_d):
    make, r = setup(test_mesh, 6, 2)
    a, b = make(True), make(False)
    a.step(); b.step()
    out(test="F1", max_du=float(np.abs(a.u - b.u).max()), max_dtheta=float(np.abs(a.theta - b.theta).max()),
        max_dpi=float(np.abs(a.pi - b.pi).max()), finite=bool(np.isfinite(a.u).all()))
    make, r = setup(mesh_d, 12, 1)
    res = {}
    for name, fused, thr in (("numpy_loop_1t", False, 1), ("fused_1t", True, 1), ("fused_2t", True, 2)):
        m = make(fused)
        m.use_c(thr)
        m.step()
        best = 1e9
        for _ in range(2):
            t0 = time.perf_counter()
            m.step()
            best = min(best, time.perf_counter() - t0)
        res[name] = best
    out(test="F3", mesh="D", cells=r.nCells, dt=m.dt, s_per_large_step=res,
        speedup_1t=res["numpy_loop_1t"] / res["fused_1t"])
    out(test="F4", scaling_2t=res["fused_1t"] / res["fused_2t"])


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
