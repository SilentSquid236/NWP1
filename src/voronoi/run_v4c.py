"""
Test V4c (v4c_predictions.txt, md5 67b9c9af): one Voronoi forecast from the
state the production dry 12 km run starts from (forecast.py --dump-init),
written as a forecast.npz on the 12 km grid so verify.py scores it unchanged.

    python run_v4c.py MESH.npz DUMP.npz OUT.npz [--hours 24] [--threads 6]

Model: RegionalVoronoiSigma (V4b physics) with the C tendency (V4d), the
production land surface and Louis drag, z0 and land from the 12 km maps.
Regional cut to the 12 km grid's box (the analysis has no data west of it).
Edges from the dump's boundary frames (one frame: frozen, as production's dry
run). One JSON line per hour on stdout; C1 (interpolation fidelity) first.
NumPy + the C kernel only.
"""
import argparse
import json
import os
import sys
import time
from datetime import datetime
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "dynamics"))

from mesh import VoronoiMesh                                    # noqa: E402
from regional import RegionalMesh, RegionalTRiSK, domain_mask   # noqa: E402
from sigma import SigmaLevels, P0, KAPPA, G0                    # noqa: E402
from sigma_regional import RegionalVoronoiSigma                 # noqa: E402
from v4c_grid import GridMap                                    # noqa: E402

BOX = (37.0, -82.0, 47.5, -66.0)          # the 12 km grid (config.DOMAIN)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mesh")
    ap.add_argument("dump")
    ap.add_argument("out")
    ap.add_argument("--hours", type=float, default=24.0)
    ap.add_argument("--threads", type=int, default=6)
    a = ap.parse_args()
    t_start = time.time()

    d = dict(np.load(a.dump, allow_pickle=False))
    g = VoronoiMesh.load(a.mesh)
    r = RegionalMesh(g, domain_mask(g, BOX))
    op = RegionalTRiSK(r)
    gm = GridMap(d["lat"], d["lon"], r)

    sig = np.asarray(d["sigma"])
    lev = SigmaLevels(len(sig))
    assert np.allclose(lev.sigma, sig) and abs(lev.p_top - float(d["p_top"])) < 1e-6, \
        "dump levels differ from SigmaLevels(nz) defaults"
    terrain_c = gm.to_cells(d["terrain"])
    phi_s = G0 * terrain_c

    # initial state and frozen/time-interpolated edges on the mesh
    def to_mesh(u, v, th, pi):
        return gm.to_edges(u, v), gm.to_cells(th), gm.to_cells(pi)
    u0, th0, pi0 = to_mesh(d["u"], d["v"], d["theta"], d["pi"])
    ft = np.asarray(d["frame_times"], float)
    frames = [to_mesh(d["frame_u"][k], d["frame_v"][k], d["frame_theta"][k], d["frame_pi"][k])
              for k in range(len(ft))]

    def lbc(t):
        if len(ft) == 1 or t <= ft[0]:
            return frames[0]
        if t >= ft[-1]:
            return frames[-1]
        k = int(np.searchsorted(ft, t)) - 1
        w = (t - ft[k]) / (ft[k + 1] - ft[k])
        return tuple((1 - w) * x + w * y for x, y in zip(frames[k], frames[k + 1]))

    # C1: interpolation fidelity, grid -> mesh -> grid, interior of the grid
    inner = np.zeros(d["terrain"].shape, bool)
    inner[15:-15, 15:-15] = True
    ps_g = float(d["p_top"]) + d["pi"]
    ps_back = gm.cells_to_grid(float(d["p_top"]) + pi0)
    th_back = gm.cells_to_grid(th0[-1])
    c1 = dict(rms_theta_lowest_K=float(np.sqrt(np.mean((th_back - d["theta"][-1])[inner] ** 2))),
              rms_ps_Pa=float(np.sqrt(np.mean((ps_back - ps_g)[inner] ** 2))),
              fallback_points=gm.n_fallback)

    # model
    z0_c = np.exp(gm.to_cells(np.log(np.maximum(d["z0"], 1e-6))))[None, :]
    land_c = (gm.to_cells(d["land"].astype(float)) >= 0.5)[None, :]
    probe = RegionalVoronoiSigma(r, lev, phi_s, op=op, dt=1.0, lbc=lbc, z0=z0_c)
    probe.u, probe.theta, probe.pi = u0.copy(), th0.copy(), pi0.copy()
    dt_max = probe.max_dt()
    per_hour = int(np.ceil(3600.0 / dt_max))
    dt = 3600.0 / per_hour
    m = RegionalVoronoiSigma(r, lev, phi_s, op=op, dt=dt, lbc=lbc, z0=z0_c)
    m.u, m.theta, m.pi = u0.copy(), th0.copy(), pi0.copy()
    m.use_c(a.threads)
    if d["Tg"].size:
        from land_surface import ForceRestoreSurface
        from surface import lowest_level_height
        start = np.datetime64(str(d["run_time"]), "s").astype(datetime)
        p1 = lev.p_top + lev.sigma[-1] * m.pi
        z1 = lowest_level_height(m.theta[:, None, :], m.pi[None, :], lev)
        ls = ForceRestoreSurface(np.degrees(r.latCell)[None, :], np.degrees(r.lonCell)[None, :],
                                 land_c, start, (m.theta[-1] * (p1 / P0) ** KAPPA)[None, :],
                                 z1, z0=z0_c)
        ls.Tg = gm.to_cells(d["Tg"])[None, :]        # the production start, not recomputed
        ls.T2 = gm.to_cells(d["T2"])[None, :]
        m.land_surface = ls
        m.theta_surface = ls.Tg / ((lev.p_top + m.pi[None, :]) / P0) ** KAPPA
    head = dict(cells=r.nCells, edges=r.nEdges, dt=dt, dt_max=dt_max, steps_per_hour=per_hour,
                frames=len(ft), land_surface=bool(d["Tg"].size), run_time=str(d["run_time"]),
                setup_s=round(time.time() - t_start, 1), C1=c1)
    print(json.dumps(head), flush=True)

    snaps, tgs, stopped = [], [], "completed"
    t0 = time.time()
    hours = int(round(a.hours))
    for h in range(1, hours + 1):
        for _ in range(per_hour):
            m.step()
        fin = bool(np.isfinite(m.u).all() and np.isfinite(m.theta).all() and np.isfinite(m.pi).all())
        if not fin:
            stopped = "diverged"
            print(json.dumps(dict(hour=h, finite=False)), flush=True)
            break
        ue, vn = m.wind.reconstruct(m.u)
        ug, vg = gm.winds_to_grid(ue, vn)
        snaps.append((h * 3600.0, ug, vg, gm.cells_to_grid(m.theta), gm.cells_to_grid(m.pi)))
        if m.land_surface is not None:
            tgs.append(gm.cells_to_grid(m.land_surface.Tg[0]))
        print(json.dumps(dict(hour=h, finite=True, umax=float(np.abs(m.u).max()),
                              ps_range_hpa=[float((m.pi.min() + lev.p_top) / 100),
                                            float((m.pi.max() + lev.p_top) / 100)],
                              wall_s=round(time.time() - t0, 1))), flush=True)

    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(f".{out.stem}.tmp{os.getpid()}.npz")
    np.savez_compressed(
        tmp,
        times_s=np.array([s[0] for s in snaps]),
        u=np.stack([s[1] for s in snaps]), v=np.stack([s[2] for s in snaps]),
        theta=np.stack([s[3] for s in snaps]), pi=np.stack([s[4] for s in snaps]),
        output_dtype=np.array("float64"), sigma=lev.sigma, p_top=lev.p_top,
        terrain=d["terrain"], lat=d["lat"], lon=d["lon"], run_time=d["run_time"],
        source=np.array(f"voronoi V4c ({Path(a.mesh).name}) from {Path(a.dump).name}"),
        hours_requested=hours, stopped=np.array(stopped), wall_s=time.time() - t_start,
        z0=d["z0"].astype(np.float32),
        **({"tg": np.stack(tgs)} if tgs else {}))
    os.replace(tmp, out)
    print(json.dumps(dict(wrote=str(out), snapshots=len(snaps), stopped=stopped,
                          wall_s=round(time.time() - t_start, 1))), flush=True)
    return 0 if stopped == "completed" else 3


if __name__ == "__main__":
    raise SystemExit(main())
