"""
Test V4h (v4h_predictions.txt, md5 2b1a4160): the Fortran column physics,
cell winds and relaxation against the NumPy path and the production
functions in src/dynamics, imported live.

    python test_v4h.py [TEST ...]        # exit 0 when every test passes
    NWP_V4H_MESH=meshes/ontario_6_24km_v4b.npz (default)
"""
import os
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np

from mesh import VoronoiMesh
from regional import RegionalMesh, RegionalTRiSK, domain_mask
from sigma_core import jablonowski_williamson
from sigma_regional import CellWinds, VoronoiSigmaPhysics

HERE = Path(__file__).parent
MESH = os.environ.get("NWP_V4H_MESH", str(HERE / "meshes" / "ontario_6_24km_v4b.npz"))


def rel(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return float(np.abs(a - b).max() / max(np.abs(b).max(), 1e-300))


@lru_cache(None)
def regional():
    g = VoronoiMesh.load(MESH)
    r = RegionalMesh(g, domain_mask(g))
    return r, RegionalTRiSK(r)


def jw_state(seed=0):
    """A JW06 state with noise and an unstable layer near the ground, as
    test_v4b.py B2 builds it."""
    r, op = regional()
    m = VoronoiSigmaPhysics(r, op=op, dt=10.0)
    jablonowski_williamson(m)
    rng = np.random.default_rng(seed)
    m.u = m.u + rng.standard_normal(m.u.shape) * 2.0
    m.theta = m.theta + rng.standard_normal(m.theta.shape) * 0.5
    m.theta[-3:] += np.array([[-1.0], [0.0], [1.5]])
    return m


# ---- H1: cell winds ---------------------------------------------------------
def test_winds_match():
    from fphysics import FCellWinds
    m = jw_state()
    cw = m.wind
    padded = (cw.eoc == cw.ne).any(1).sum()
    assert padded > 0, "mesh has no padded cells: the padding path is untested"
    fw = FCellWinds(cw, threads=1)
    ue, vn = cw.reconstruct(m.u)
    fe, fn = fw.reconstruct(m.u)
    assert fe.shape == ue.shape and fn.shape == vn.shape
    assert rel(fe, ue) <= 1e-14 and rel(fn, vn) <= 1e-14, (rel(fe, ue), rel(fn, vn))
    pu = cw.project(ue, vn)
    fu = fw.project(ue, vn)
    assert fu.shape == pu.shape and rel(fu, pu) <= 1e-14, rel(fu, pu)
    # one level, as step_land_surface calls it with u[-1:]
    fe1, _ = fw.reconstruct(m.u[-1:])
    assert rel(fe1, ue[-1:]) <= 1e-14


def test_winds_singular_cells():
    from fphysics import FCellWinds
    m = jw_state()
    cw = CellWinds(regional()[0])
    bad = np.array([3, 10, 50])               # force singular fits, as det ~ 0 would
    cw.ok[bad] = False
    cw.w_e[bad] = 0.0
    cw.w_n[bad] = 0.0
    fe, fn = FCellWinds(cw, threads=1).reconstruct(m.u)
    assert np.all(fe[:, bad] == 0.0) and np.all(fn[:, bad] == 0.0)


def test_winds_threads():
    from fphysics import FCellWinds
    m = jw_state()
    a = FCellWinds(m.wind, threads=1)
    b = FCellWinds(m.wind, threads=4)
    e1, n1 = a.reconstruct(m.u)
    e4, n4 = b.reconstruct(m.u)
    assert np.array_equal(e1, e4) and np.array_equal(n1, n4)
    assert np.array_equal(a.project(e1, n1), b.project(e1, n1))


def main(names=None):
    tests = [(n, f) for n, f in globals().items()
             if n.startswith("test_") and callable(f) and (not names or n in names)]
    bad = 0
    for n, f in tests:
        try:
            f()
            print("PASS", n, flush=True)
        except Exception as e:                    # noqa: BLE001
            bad += 1
            print("FAIL", n, type(e).__name__, str(e)[:300], flush=True)
    print(f"{len(tests) - bad}/{len(tests)} passed")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
