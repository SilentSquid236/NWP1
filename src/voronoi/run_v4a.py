"""
Stage V4a runs (v4a_predictions.txt).

    python run_v4a.py a1 LEVEL [DAYS]     rest over a mountain
    python run_v4a.py a3                  JW06 initial tendency, levels 4 and 5
    python run_v4a.py jw LEVEL DAYS [P]   JW06 steady state (P=0) or wave (P=1)

Meshes are read from $VORONOI_CACHE/mesh_L<level>.npz (made by run_v2.py) or
built. Results append to $VORONOI_OUT/v4a_results.jsonl.
"""
import json
import os
import sys
import time

import numpy as np

from mesh import VoronoiMesh, icosahedral_scvt
import sigma_core as sc

CACHE = os.environ.get("VORONOI_CACHE", ".")
OUT = os.environ.get("VORONOI_OUT", ".")


def mesh(level):
    p = os.path.join(CACHE, f"mesh_L{level}.npz")
    if os.path.exists(p):
        return VoronoiMesh.load(p)
    m = icosahedral_scvt(level)
    m.save(p)
    return m


def record(rec):
    print(json.dumps(rec), flush=True)
    with open(os.path.join(OUT, "v4a_results.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")


def run_days(model, days, every_h=24.0, diag=None):
    dt0 = model.max_dt()
    n = int(np.ceil(days * 86400 / dt0))
    dt = days * 86400 / n
    out_every = max(1, int(round(every_h * 3600 / dt)))
    series = []
    t0 = time.time()
    for k in range(1, n + 1):
        model.step(dt)
        if k % out_every == 0 or k == n:
            ok = np.isfinite(model.pi).all() and np.isfinite(model.u).all()
            series.append(diag(model) if diag else {})
            print(f"  day {model.time/86400:.2f}: {series[-1]} ({time.time()-t0:.0f} s)",
                  flush=True)
            if not ok:
                break
    return dt, n, series, time.time() - t0


def a1(level, days=5.0):
    m = mesh(level)
    mod = sc.VoronoiSigma(m)
    zs = sc.rest_over_mountain(mod)
    M0 = mod.mass()

    def diag(md):
        return {"day": round(md.time / 86400, 3), "max_u": float(np.abs(md.u).max()),
                "mass_rel": abs(md.mass() / M0 - 1)}
    dt, n, ser, wall = run_days(mod, days, diag=diag)
    record({"test": "A1", "level": level, "days": days, "dt": dt, "steps": n,
            "terrain_max_m": float(zs.max()), "series": ser, "wall_s": wall})


def a3():
    res = {"test": "A3"}
    for L in (4, 5):
        m = mesh(L)
        mod = sc.jablonowski_williamson(sc.VoronoiSigma(m))
        du, dth, dpi = mod.tendencies(mod.u, mod.theta, mod.pi)
        res[f"L{L}_du_rms"] = float(np.sqrt(np.mean(du ** 2)))
        res[f"L{L}_du_max"] = float(np.abs(du).max())
        res[f"L{L}_dpi_rms"] = float(np.sqrt(np.mean(dpi ** 2)))
        res[f"L{L}_dth_rms"] = float(np.sqrt(np.mean(dth ** 2)))
        res[f"L{L}_dc_mean_km"] = float(m.dcEdge.mean() / 1e3)
    res["ratio_du_rms_L4_L5"] = res["L4_du_rms"] / res["L5_du_rms"]
    record(res)


def jw(level, days, perturb):
    m = mesh(level)
    mod = sc.jablonowski_williamson(sc.VoronoiSigma(m), perturb=bool(perturb))
    u_init = mod.u.copy()
    M0 = mod.mass()
    lon, lat = np.degrees(m.lonCell), np.degrees(m.latCell)

    def diag(md):
        ps = md.surface_pressure() / 100
        i = int(np.argmin(ps))
        return {"day": round(md.time / 86400, 3),
                "du_rms": float(np.sqrt(np.mean((md.u - u_init) ** 2))),
                "ps_min": float(ps.min()), "ps_min_lat": float(lat[i]),
                "ps_min_lon": float(lon[i]), "ps_max": float(ps.max()),
                "mass_rel": abs(md.mass() / M0 - 1)}
    dt, n, ser, wall = run_days(mod, days, diag=diag)
    np.savez_compressed(os.path.join(OUT, f"v4a_jw_L{level}_p{int(perturb)}.npz"),
                        ps=mod.surface_pressure(), lon=lon, lat=lat,
                        T850=None if False else mod.temperature()[
                            np.argmin(np.abs(mod.lev.sigma * 8e4 + 2e4 - 85000))])
    record({"test": "JW", "level": level, "perturb": int(perturb), "days": days,
            "dt": dt, "steps": n, "series": ser, "wall_s": wall})


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "a1":
        a1(int(a[1]), float(a[2]) if len(a) > 2 else 5.0)
    elif a[0] == "a3":
        a3()
    elif a[0] == "jw":
        jw(int(a[1]), float(a[2]), int(a[3]) if len(a) > 3 else 0)
