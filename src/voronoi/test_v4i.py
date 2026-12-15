"""
Test V4i (v4i_predictions.txt, md5 93ca5089): the Voronoi adiabatic tendency
and the fused small steps in Fortran (fsigma.FSigmaTendency) against the C
kernels (csigma.CSigmaTendency), which stay the reference.

    python test_v4i.py [TEST ...]       # exit 0 when every test passes
    NWP_V4I_LONG=1 also runs the 24 h test (I4).
"""
import os
import sys

import numpy as np

from sigma_core import VoronoiSigma, jablonowski_williamson, rest_over_mountain
from test_v4h import _copy_model, regional, rel, split_model

BITWISE = {}          # recorded for the result file: name -> bit-identical?


def core(hyper_nu="stencil", theta_diffusion="tref", hyper_tau=3 * 3600.0, seed=0):
    r, op = regional()
    m = VoronoiSigma(r, op=op, hyper_nu=hyper_nu, theta_diffusion=theta_diffusion,
                     hyper_tau=hyper_tau)
    jablonowski_williamson(m)
    rng = np.random.default_rng(seed)
    m.u = m.u + rng.standard_normal(m.u.shape) * 2.0
    m.theta = m.theta + rng.standard_normal(m.theta.shape) * 0.5
    m.pi = m.pi + rng.standard_normal(m.pi.shape) * 50.0
    return m


def pair(m, threads=1):
    import csigma
    import fsigma
    return csigma.CSigmaTendency(m, threads), fsigma.FSigmaTendency(m, threads)


# ---- I1, I2, I5: the tendency -------------------------------------------------
def test_tend_modes():
    worst = 0.0
    for hyper_nu, tau in (("stencil", 3 * 3600.0), ("spacing", 0)):
        for td in ("tref", "level_mean"):
            m = core(hyper_nu, td, tau)
            c, f = pair(m)
            for mode in (1, 2, 4, 7):
                a = c(m.u, m.theta, m.pi, mode)
                b = f(m.u, m.theta, m.pi, mode)
                for x, y, name in zip(b, a, ("du", "dth", "dpi")):
                    assert x.shape == y.shape, (name, x.shape, y.shape)
                    r_ = rel(x, y) if np.abs(y).max() > 0 else float(np.abs(x).max())
                    worst = max(worst, r_)
                    BITWISE[f"tend {hyper_nu} {td} mode{mode} {name}"] = bool(np.array_equal(x, y))
                    assert r_ <= 1e-14, (hyper_nu, td, mode, name, r_)
    print(f"  worst rel {worst:.2e}; bit-identical {sum(BITWISE.values())}/{len(BITWISE)}")


def test_tend_rest():
    r, op = regional()
    m = VoronoiSigma(r, op=op, hyper_nu="stencil")
    rest_over_mountain(m, T=260.0, h0=1500.0, half_width=150e3, centre=(44.0, -75.0))
    _, f = pair(m)
    du, _, _ = f(m.u, m.theta, m.pi, 7)
    assert np.abs(du).max() <= 1e-11, float(np.abs(du).max())


def test_tend_threads():
    m = core()
    import fsigma
    a = fsigma.FSigmaTendency(m, 1)(m.u, m.theta, m.pi, 7)
    b = fsigma.FSigmaTendency(m, 4)(m.u, m.theta, m.pi, 7)
    assert all(np.array_equal(x, y) for x, y in zip(a, b))


# ---- I3, I4, I5: the fused small steps and the wiring --------------------------
def _stage_args(m, nsub):
    Su, St, Sp = m.slow_tendencies(m.u, m.theta, m.pi)
    return (m.u, m.theta, m.pi, Su, St, Sp, nsub, m.dt_small, m.nu_small, m.spec_e, m.spec_c,
            m.lbc(m.time), m.lbc(m.time + nsub * m.dt_small))


def test_small_stage():
    import fsigma
    for ns in (6, 12):
        m = split_model(ns=ns)
        f = fsigma.FSigmaTendency(m, 1)
        for nsub in (ns // 3, ns):
            args = _stage_args(m, nsub)
            a = m._ck.small(*args)
            b = f.small(*args)
            for x, y, name in zip(b, a, ("u", "theta", "pi")):
                BITWISE[f"small ns{ns} nsub{nsub} {name}"] = bool(np.array_equal(x, y))
                assert rel(x, y) <= 1e-14, (ns, nsub, name, rel(x, y))
    print(f"  bit-identical {sum(v for k, v in BITWISE.items() if k.startswith('small'))}"
          f"/{sum(1 for k in BITWISE if k.startswith('small'))}")


def test_small_moving_edges():
    """Lateral data that change across the stage, so the time interpolation
    of the specified zone (w1) is exercised; with frozen data it is not."""
    import fsigma
    m = split_model(ns=6)
    args = list(_stage_args(m, 6))
    rng = np.random.default_rng(3)
    u1, t1, p1 = args[12]
    args[12] = (u1 + rng.standard_normal(u1.shape), t1 + rng.standard_normal(t1.shape),
                p1 + 30.0 * rng.standard_normal(p1.shape))
    a = m._ck.small(*args)
    b = fsigma.FSigmaTendency(m, 1).small(*args)
    for x, y, name in zip(b, a, ("u", "theta", "pi")):
        BITWISE[f"small moving {name}"] = bool(np.array_equal(x, y))
        assert rel(x, y) <= 1e-14, (name, rel(x, y))


def test_small_no_damping():
    import fsigma
    m = split_model(ns=6)
    m.nu_small = None
    args = _stage_args(m, 6)
    a = m._ck.small(*args)
    b = fsigma.FSigmaTendency(m, 1).small(*args)
    assert all(rel(x, y) <= 1e-14 for x, y in zip(b, a))


def test_small_threads():
    import fsigma
    m = split_model(ns=6)
    args = _stage_args(m, 6)
    a = fsigma.FSigmaTendency(m, 1).small(*args)
    b = fsigma.FSigmaTendency(m, 4).small(*args)
    assert all(np.array_equal(x, y) for x, y in zip(a, b))


def test_use_fortran_all_parts():
    a = split_model(land=True)
    b = _copy_model(a)
    b.use_fortran(1, parts=("physics", "tendency", "small"))
    assert type(b._ck).__name__ == "FSigmaTendency"
    a.use_fortran(1)                    # physics only: C tendency and small steps
    for _ in range(2):
        a.step()
        b.step()
    r = (rel(b.u, a.u), rel(b.theta, a.theta), rel(b.pi, a.pi))
    assert max(r) <= 1e-12, r


def test_v4i_24h():
    """I4: 24 h JW06, ns = 6, all in Fortran vs the V4f path (C tendency and
    small steps, NumPy physics): max |du| < 1e-6 m/s. NWP_V4I_LONG=1 only."""
    if os.environ.get("NWP_V4I_LONG") != "1":
        print("  (skipped: set NWP_V4I_LONG=1)")
        return
    a = split_model()
    b = _copy_model(a)
    b.use_fortran(2, parts=("physics", "tendency", "small"))
    a._ck = type(a._ck)(a, 2)
    n = int(round(24 * 3600 / a.dt))
    for _ in range(n):
        a.step()
        b.step()
    d = float(np.abs(b.u - a.u).max())
    print(f"  24 h: steps {n}, max|du| {d:.3e} m/s, max|u| {np.abs(a.u).max():.2f}")
    assert np.isfinite(d) and d < 1e-6, d


if __name__ == "__main__":
    tests = [(n, f) for n, f in sorted(globals().items())
             if n.startswith("test_") and callable(f) and (len(sys.argv) < 2 or n in sys.argv[1:])]
    bad = 0
    for n, f in tests:
        try:
            f()
            print("PASS", n, flush=True)
        except Exception as e:                    # noqa: BLE001
            bad += 1
            print("FAIL", n, type(e).__name__, str(e)[:300], flush=True)
    print(f"{len(tests) - bad}/{len(tests)} passed")
    sys.exit(1 if bad else 0)
