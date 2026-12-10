"""
Test V4e, E1-E4 (v4e_predictions.txt, md5 14a2a2b6): the V4b 24 h regional
runs with split-explicit stepping (ns small steps per large step; ns = 0
means unsplit) and the C tendency.

    python run_v4e.py MESH.npz rest|jw OUT_PREFIX HOURS NS THREADS

rest  isothermal 260 K at rest over a 1500 m Gaussian (150 km, 44 N 75 W)
jw    Jablonowski and Williamson (2006) steady state (its own surface geopotential)
One JSON line per hour on stdout; final fields to OUT_PREFIX.npz.
"""
import json
import sys
import time

import numpy as np

from mesh import VoronoiMesh
from regional import RegionalMesh, RegionalTRiSK, domain_mask
from sigma_core import VoronoiSigma, jablonowski_williamson, rest_over_mountain
from sigma_regional import RegionalVoronoiSigma, SplitRegionalVoronoiSigma


def main(path, case, prefix, hours=24.0, ns=6, threads=2):
    g = VoronoiMesh.load(path)
    r = RegionalMesh(g, domain_mask(g))
    op = RegionalTRiSK(r)
    probe = VoronoiSigma(r, op=op)
    if case == "rest":
        rest_over_mountain(probe, T=260.0, h0=1500.0, half_width=150e3, centre=(44.0, -75.0))
    else:
        jablonowski_williamson(probe)
    u0, th0, pi0, phis = probe.u.copy(), probe.theta.copy(), probe.pi.copy(), probe.phi_s.copy()
    dt = probe.max_dt()
    lbc = lambda t: (u0, th0, pi0)                      # noqa: E731  fixed driving data
    if ns:
        n_h = int(np.ceil(3600.0 / (ns * dt)))
        m = SplitRegionalVoronoiSigma(r, op=op, phi_s=phis, dt=3600.0 / n_h, ns=ns, lbc=lbc)
    else:
        m = RegionalVoronoiSigma(r, op=op, phi_s=phis, dt=3600.0 / int(np.ceil(3600.0 / dt)), lbc=lbc)
    dt = m.dt
    m.u, m.theta, m.pi = u0.copy(), th0.copy(), pi0.copy()
    m.use_c(threads)
    interior = r.cellLayer > r.n_spec + r.n_relax
    A = r.areaCell
    mass0 = float(np.sum(A[interior] * m.pi[interior]))
    nsteps = int(round(hours * 3600 / dt))
    per_hour = int(round(3600 / dt))
    t0 = time.time()
    ck = prefix + "_ckpt.npz"
    n0 = 0
    try:                                    # resume after a cut-off run
        c = np.load(ck)
        m.u, m.theta, m.pi, m.u_ref = c["u"], c["theta"], c["pi"], c["u_ref"]
        m.time, n0 = float(c["time"]), int(c["n"])
        print(json.dumps(dict(resumed_at_step=n0, hour=m.time / 3600)), flush=True)
    except (FileNotFoundError, OSError):
        head = dict(case=case, ns=ns, cells=r.nCells, edges=r.nEdges, dt=dt, steps=nsteps,
                    umax0=float(np.abs(u0).max()), dc_min_km=float(r.dcEdge.min() / 1e3))
        print(json.dumps(head), flush=True)
    for n in range(n0 + 1, nsteps + 1):
        m.step()
        if n % per_hour == 0 or n == nsteps:
            fin = bool(np.isfinite(m.u).all() and np.isfinite(m.theta).all())
            div = m.ops.div(m.u[-1:])[0]
            rec = dict(hour=round(m.time / 3600, 3), finite=fin,
                       umax=float(np.abs(m.u).max()),
                       du_max=float(np.abs(m.u - u0).max()),
                       div_rms_lowest=float(np.sqrt(np.mean(div[interior] ** 2))),
                       mass_change=float(np.sum(A[interior] * m.pi[interior]) / mass0 - 1),
                       ps_range_hpa=[float((m.pi.min() + m.lev.p_top) / 100),
                                     float((m.pi.max() + m.lev.p_top) / 100)],
                       wall_s=round(time.time() - t0, 1))
            print(json.dumps(rec), flush=True)
            if not fin:
                break
            np.savez(ck + ".tmp.npz", u=m.u, theta=m.theta, pi=m.pi, u_ref=m.u_ref,
                     time=m.time, n=n)
            import os
            os.replace(ck + ".tmp.npz", ck)
    ue, vn = m.wind.reconstruct(m.u)
    np.savez_compressed(prefix + ".npz", lon=np.degrees(r.lonCell), lat=np.degrees(r.latCell),
                        ps=m.pi + m.lev.p_top, ps0=pi0 + m.lev.p_top, ue=ue[-1], vn=vn[-1],
                        theta=m.theta[-1], layer=r.cellLayer)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]))
