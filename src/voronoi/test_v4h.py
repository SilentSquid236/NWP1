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


# ---- H3: land surface and PAV convective adjustment --------------------------
def _with_land_surface(hour, seed=6):
    """A JW06 model with a production ForceRestoreSurface on (1, nCells),
    built as run_v4c.py does; land on ~60 % of cells, ground temperature
    perturbed so the heat flux takes both signs."""
    from datetime import datetime
    from land_surface import ForceRestoreSurface
    from surface import lowest_level_height
    from constants import P0, KAPPA
    m = jw_state(seed)
    r = regional()[0]
    rng = np.random.default_rng(seed)
    nc = m.theta.shape[1]
    land = rng.random(nc) < 0.6
    z0 = np.where(land, 1.0, 0.0002)
    m.z0 = z0[None, :]
    lev = m.lev
    p1 = lev.p_top + lev.sigma[-1] * m.pi
    z1 = lowest_level_height(m.theta[:, None, :], m.pi[None, :], lev)
    ls = ForceRestoreSurface(np.degrees(r.latCell)[None, :], np.degrees(r.lonCell)[None, :],
                             land[None, :], datetime(2026, 7, 1, hour),
                             (m.theta[-1] * (p1 / P0) ** KAPPA)[None, :], z1, z0=z0[None, :])
    ls.Tg = ls.Tg + rng.uniform(-8.0, 8.0, (1, nc))
    m.land_surface = ls
    m.theta_surface = ls.Tg / ((lev.p_top + m.pi[None, :]) / P0) ** KAPPA
    return m


def _copy_model(m):
    import copy
    c = copy.copy(m)
    c.u, c.theta, c.pi = m.u.copy(), m.theta.copy(), m.pi.copy()
    c.theta_surface = None if m.theta_surface is None else m.theta_surface.copy()
    if m.land_surface is not None:
        c.land_surface = copy.copy(m.land_surface)
        c.land_surface.Tg = m.land_surface.Tg.copy()
        c.land_surface.T2 = m.land_surface.T2.copy()
    return c


def test_land_surface():
    from fphysics import FColumnPhysics
    for hour in (15, 3):
        m = _with_land_surface(hour)
        a, b = _copy_model(m), _copy_model(m)
        a.step_land_surface(60.0, 1800.0)
        FColumnPhysics(b, threads=1).land_surface(60.0, 1800.0)
        r = (rel(b.theta[-1], a.theta[-1]), rel(b.land_surface.Tg, a.land_surface.Tg),
             rel(b.theta_surface, a.theta_surface))
        assert max(r) <= 1e-12, (hour, r)
        assert np.array_equal(b.theta[:-1], a.theta[:-1])
        assert np.abs(a.theta[-1] - m.theta[-1]).max() > 0, "land surface changed nothing"


def test_pav():
    from fphysics import FColumnPhysics
    from convection import dry_convective_adjustment_pav
    m, ue, vn, _, _ = _columns(7)
    th = m.theta.copy()
    th[:, :3] = np.sort(th[:, :3], axis=0)[::-1]          # three strictly stable columns
    th[-6:, 10:20] -= np.linspace(0, 2, 6)[:, None]        # deep unstable layers
    ref_t, ref_u, ref_v, info = dry_convective_adjustment_pav(
        _c3(th), _c3(ue), _c3(vn), m.pi[None, :], m.lev, mix_momentum=True)
    assert info["columns"] > 0
    ft, fu, fv = FColumnPhysics(m, threads=1).pav(th, ue, vn, m.pi)
    r = (rel(ft, ref_t[:, 0]), rel(fu, ref_u[:, 0]), rel(fv, ref_v[:, 0]))
    assert max(r) <= 1e-12, r
    assert np.array_equal(ft[:, :3], th[:, :3]) and np.array_equal(fu[:, :3], ue[:, :3])


def test_adjust_full():
    from fphysics import FColumnPhysics
    m = _with_land_surface(15, seed=8)
    m.theta[-4:, 30:60] -= np.linspace(0, 1.5, 4)[:, None]
    a, b = _copy_model(m), _copy_model(m)
    a.adjust(60.0, 1800.0)
    FColumnPhysics(b, threads=1).adjust(60.0, 1800.0)
    r = (rel(b.u, a.u), rel(b.theta, a.theta), rel(b.land_surface.Tg, a.land_surface.Tg))
    assert max(r) <= 1e-12, r


# ---- H4: the split step with Fortran physics ---------------------------------
def split_model(ns=6, threads=1, land=False, seed=9):
    """SplitRegionalVoronoiSigma on the test mesh, JW06 frozen as the
    driving data (as run_v4e.py), C tendency on, everything on; with
    land=True also a production land surface (Louis drag path)."""
    from sigma_core import VoronoiSigma
    from sigma_regional import SplitRegionalVoronoiSigma
    r, op = regional()
    probe = VoronoiSigma(r, op=op)
    jablonowski_williamson(probe)
    u0, th0, pi0 = probe.u.copy(), probe.theta.copy(), probe.pi.copy()
    dt = probe.max_dt()
    n_h = int(np.ceil(3600.0 / (ns * dt)))
    m = SplitRegionalVoronoiSigma(r, op=op, phi_s=probe.phi_s.copy(), dt=3600.0 / n_h, ns=ns,
                                  lbc=lambda t: (u0, th0, pi0))
    rng = np.random.default_rng(seed)
    m.u = u0 + rng.standard_normal(u0.shape) * 1.0
    m.theta, m.pi = th0.copy(), pi0.copy()
    m.theta[-3:] += np.array([[-0.5], [0.0], [0.8]])
    if land:
        lm = _with_land_surface(15, seed)
        m.z0, m.land_surface, m.theta_surface = lm.z0, lm.land_surface, lm.theta_surface
    m.use_c(threads)
    return m


def test_use_fortran_parts():
    m = split_model()
    try:
        m.use_fortran(1, parts=("physics", "nonsense"))
    except ValueError:
        pass
    else:
        raise AssertionError("unknown part accepted")
    assert m.use_fortran(1) is m and m._fparts == {"physics"}


def test_v4h_step():
    for land in (False, True):
        a = split_model(land=land)
        b = _copy_model(a)
        b.use_fortran(1)
        a.step()
        b.step()
        r = (rel(b.u, a.u), rel(b.theta, a.theta), rel(b.pi, a.pi))
        assert max(r) <= 1e-12, (land, r)
        if land:
            assert rel(b.land_surface.Tg, a.land_surface.Tg) <= 1e-12


def test_v4h_spec_zone():
    m = split_model()
    m.use_fortran(1)
    m.step()
    ub, tb, pb = m.lbc(m.time)
    assert np.array_equal(m.u[:, m.spec_e], ub[:, m.spec_e])
    assert np.array_equal(m.theta[:, m.spec_c], tb[:, m.spec_c])
    assert np.array_equal(m.pi[m.spec_c], pb[m.spec_c])


def test_v4h_threads():
    a = split_model(land=True)
    b = _copy_model(a)
    a.use_fortran(1)
    b.use_fortran(4)
    for _ in range(2):
        a.step()
        b.step()
    assert np.array_equal(a.u, b.u) and np.array_equal(a.theta, b.theta) and np.array_equal(a.pi, b.pi)


def test_v4h_24h():
    """H4, second half: 24 h JW06, ns = 6, max |du| < 1e-6 m/s against the
    same run with NumPy physics. Long: runs only with NWP_V4H_LONG=1."""
    if os.environ.get("NWP_V4H_LONG") != "1":
        print("  (skipped: set NWP_V4H_LONG=1)")
        return
    a = split_model()
    b = _copy_model(a)
    b.use_fortran(2)
    a._ck = type(a._ck)(a, 2)
    n = int(round(24 * 3600 / a.dt))
    for _ in range(n):
        a.step()
        b.step()
    d = float(np.abs(b.u - a.u).max())
    print(f"  24 h: steps {n}, max|du| {d:.3e} m/s, max|u| {np.abs(a.u).max():.2f}")
    assert np.isfinite(d) and d < 1e-6, d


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
