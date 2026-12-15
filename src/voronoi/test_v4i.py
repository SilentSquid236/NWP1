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
