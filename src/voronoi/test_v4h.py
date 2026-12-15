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


# ---- H2: drag and vertical mixing --------------------------------------------
def _columns(seed=1):
    """Cell columns that reach every branch of drag and mixing: surface
    warmer and colder than the air (both signs of Ri_b, past ri_crit), calm
    cells (the 0.01 floor on |V|^2), a z0 map with sea and forest values."""
    m = jw_state(seed)
    ue, vn = m.wind.reconstruct(m.u)
    rng = np.random.default_rng(seed)
    nc = ue.shape[1]
    ue[:, :5] = 0.0
    vn[:, :5] = 0.0
    theta_s = m.theta[-1] + rng.uniform(-6.0, 6.0, nc)
    z0 = np.where(rng.random(nc) < 0.3, 0.0002, 1.0)
    return m, ue, vn, theta_s, z0


def _c3(a):
    return a[:, None, :]


def test_drag_cutoff():
    from fphysics import FColumnPhysics
    from surface import surface_drag
    m, ue, vn, ths, z0 = _columns()
    fp = FColumnPhysics(m, threads=1)
    for theta_s in (None, ths):
        a, b, _ = surface_drag(_c3(ue), _c3(vn), _c3(m.theta), m.pi[None, :], m.lev, z0=z0[None, :],
                               theta_s=None if theta_s is None else theta_s[None, :],
                               stability="cutoff")
        fa, fb = fp.drag(ue, vn, m.theta, m.pi, z0, theta_s, "cutoff")
        assert np.all(fa[:-1] == 0) and np.all(fb[:-1] == 0)
        assert rel(fa, a[:, 0]) <= 1e-12 and rel(fb, b[:, 0]) <= 1e-12, (rel(fa, a[:, 0]), rel(fb, b[:, 0]))


def test_drag_louis():
    from fphysics import FColumnPhysics
    from surface import surface_drag
    m, ue, vn, ths, z0 = _columns(2)
    fp = FColumnPhysics(m, threads=1)
    a, b, _ = surface_drag(_c3(ue), _c3(vn), _c3(m.theta), m.pi[None, :], m.lev, z0=z0[None, :],
                           theta_s=ths[None, :], stability="louis")
    fa, fb = fp.drag(ue, vn, m.theta, m.pi, z0, ths, "louis")
    assert rel(fa, a[:, 0]) <= 1e-12 and rel(fb, b[:, 0]) <= 1e-12, (rel(fa, a[:, 0]), rel(fb, b[:, 0]))


def test_mixing():
    from fphysics import FColumnPhysics
    from turbulence import vertical_mixing
    m, ue, vn, _, _ = _columns(3)
    m.k_max, m.ri_crit, m.mixing_length = 150.0, 0.3, 120.0     # instance state, not defaults
    fp = FColumnPhysics(m, threads=1)
    a, b, c, K = vertical_mixing(_c3(ue), _c3(vn), _c3(m.theta), m.pi[None, :], m.lev,
                                 ri_crit=0.3, k_max=150.0, mixing_length=120.0)
    assert (K[:, 0] > 0).any(), "no mixing anywhere: the test exercises nothing"
    fa, fb, fc = fp.mixing(ue, vn, m.theta, m.pi)
    r = (rel(fa, a[:, 0]), rel(fb, b[:, 0]), rel(fc, c[:, 0]))
    assert max(r) <= 1e-12, r


def test_physics_tend_full():
    from fphysics import FColumnPhysics
    m, _, _, ths, z0 = _columns(4)
    m.z0 = z0[None, :]
    m.theta_surface = ths[None, :]
    ref = m.physics_tendencies(m.u, m.theta, m.pi)
    got = FColumnPhysics(m, threads=1).tendencies(m.u, m.theta, m.pi)
    r = [rel(g, x) for g, x in zip(got, ref)]
    assert max(r) <= 1e-12, r


def test_physics_threads():
    from fphysics import FColumnPhysics
    m, _, _, ths, z0 = _columns(5)
    m.z0, m.theta_surface = z0[None, :], ths[None, :]
    a = FColumnPhysics(m, threads=1).tendencies(m.u, m.theta, m.pi)
    b = FColumnPhysics(m, threads=4).tendencies(m.u, m.theta, m.pi)
    assert all(np.array_equal(x, y) for x, y in zip(a, b))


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
