"""
Test V4b, B1-B4 and B7 (v4b_predictions.txt, md5 829ca50c): reconstruction,
wiring to the production column functions, projection, divergence damping,
cost. On the regional cut of the V4b test mesh.

    python test_v4b.py MESH.npz > v4b_unit.jsonl
"""
import json
import sys
import time

import numpy as np

from mesh import VoronoiMesh
from regional import RegionalMesh, RegionalTRiSK, domain_mask
from sigma_core import VoronoiSigma, jablonowski_williamson
from sigma_regional import (CellWinds, VoronoiSigmaPhysics, east_north)
from turbulence import vertical_mixing
from surface import surface_drag
from convection import dry_convective_adjustment_pav


def out(**k):
    print(json.dumps(k), flush=True)


def regional(path):
    g = VoronoiMesh.load(path)
    r = RegionalMesh(g, domain_mask(g))
    return r, RegionalTRiSK(r)


def main(path):
    r, op = regional(path)
    out(test="mesh", **r.check())
    cw = CellWinds(r)
    inner = r.complete & (r.cellLayer > 1)

    # B1 reconstruction of U = 20 east - 10 north
    eE, nE = east_north(r.xEdge)
    u = np.sum((20 * eE - 10 * nE) * r.normalEdge, 1)
    ue, vn = cw.reconstruct(u[None, :])
    err = np.hypot(ue[0] - 20, vn[0] + 10) / np.hypot(20, 10)
    out(test="B1", max_rel_err=float(err[inner].max()), mean_rel_err=float(err[inner].mean()),
        cells=int(inner.sum()), singular=int((~cw.ok).sum()))

    # B3 projection: cell field -> edges -> cells
    lon, lat = np.arctan2(r.xCell[:, 1], r.xCell[:, 0]), np.arcsin(r.xCell[:, 2])
    ve = (15 * np.cos(lat) + 5 * np.sin(3 * lon))[None, :]
    vnn = (-8 + 4 * np.cos(2 * lat))[None, :]
    ue2, vn2 = cw.reconstruct(cw.project(ve, vnn))
    e3 = np.hypot(ue2 - ve, vn2 - vnn)[0] / np.hypot(ve, vnn)[0]
    out(test="B3", max_rel_err=float(e3[inner].max()), mean_rel_err=float(e3[inner].mean()))

    # B2 wiring: a sheared, stratified state with an unstable layer
    dt = 10.0
    m = VoronoiSigmaPhysics(r, op=op, dt=dt)
    jablonowski_williamson(m)
    rng = np.random.default_rng(0)
    m.u = m.u + rng.standard_normal(m.u.shape) * 2.0
    m.theta = m.theta + rng.standard_normal(m.theta.shape) * 0.5
    m.theta[-3:] += np.array([[-1.0], [0.0], [1.5]])        # unstable near the ground
    due, dvn, dth, ue, vn = m.physics_tendencies(m.u, m.theta, m.pi)
    c = lambda a: a[:, None, :]                                       # noqa: E731
    a, b, _ = surface_drag(c(ue), c(vn), c(m.theta), m.pi[None, :], m.lev, z0=0.1, stability="cutoff")
    mu, mv, mt, _ = vertical_mixing(c(ue), c(vn), c(m.theta), m.pi[None, :], m.lev,
                                    ri_crit=m.ri_crit, k_max=m.k_max, mixing_length=m.mixing_length)
    ref_u, ref_v, ref_t = (a + mu)[:, 0], (b + mv)[:, 0], mt[:, 0]
    rel = lambda x, y: float(np.abs(x - y).max() / max(np.abs(y).max(), 1e-300))  # noqa: E731
    th, aa, bb, _ = dry_convective_adjustment_pav(c(m.theta), c(ue), c(vn), m.pi[None, :], m.lev,
                                                  mix_momentum=True)
    t_before = m.theta.copy()
    m.adjust()
    out(test="B2", mix_drag_u=rel(due, ref_u), mix_drag_v=rel(dvn, ref_v), mix_theta=rel(dth, ref_t),
        pav_theta=rel(m.theta, th[:, 0]), max_mixing_K_cells=int((np.abs(mt) > 0).any(0).sum()),
        pav_changed_cells=int((np.abs(th[:, 0] - t_before) > 1e-12).any(0).sum()))

    # B4 divergence damping: non-divergent u = rot(psi) vs divergent u = grad(chi)
    o = m.ops
    psi = 1e6 * np.sin(3 * lon) * np.cos(2 * lat)
    psiv = np.sum(psi[r.cellsOnVertex] * o.c2v_w, -1)
    u_nd = o.rot(psiv[None, :])
    u_d = o.grad(psi[None, :] * 1e-0)
    u_d *= np.abs(u_nd[:, r.edgeLayer > 2]).max() / np.abs(u_d[:, r.edgeLayer > 2]).max()
    t_nd = m.nu_dd * o.grad(o.div(u_nd))
    t_d = m.nu_dd * o.grad(o.div(u_d))
    sel = r.edgeLayer > 2
    out(test="B4", ratio=float(np.abs(t_nd[:, sel]).max() / np.abs(t_d[:, sel]).max()))

    # B7 cost: the regional model with everything on vs the same model with
    # physics, sponge and divergence damping off; same state, same dt.
    # (First version used the bare core on the cut mesh at dt 10 s, above
    # this mesh's limit; it went NaN. Replaced before any result was used.)
    from sigma_regional import RegionalVoronoiSigma
    probe = VoronoiSigma(r, op=op)
    jablonowski_williamson(probe)
    dt = probe.max_dt()
    st = (probe.u.copy(), probe.theta.copy(), probe.pi.copy())
    lbc = lambda t: st                                                   # noqa: E731
    mods = {}
    for name, kw in (("adiabatic", dict(mixing=False, drag=False, convection=False,
                                        sponge_levels=0, div_damp=0)), ("physics", {})):
        mm = RegionalVoronoiSigma(r, op=op, phi_s=probe.phi_s, dt=dt, lbc=lbc, **kw)
        mm.u, mm.theta, mm.pi = (a.copy() for a in st)
        mm.step()
        mods[name] = mm
    ts = {"adiabatic": [], "physics": []}
    for rep in range(3):
        for name, mm in mods.items():
            t0 = time.perf_counter()
            for _ in range(5):
                mm.step()
            ts[name].append((time.perf_counter() - t0) / 5)
    a_, p_ = min(ts["adiabatic"]), min(ts["physics"])
    out(test="B7", dt=dt, s_per_step_adiabatic=a_, s_per_step_physics=p_, added=p_ / a_ - 1,
        finite=bool(np.isfinite(mods["physics"].u).all()))


if __name__ == "__main__":
    main(sys.argv[1])
