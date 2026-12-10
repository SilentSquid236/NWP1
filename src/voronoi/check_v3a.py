"""
Stage V3a checks on the variable-resolution mesh (v3a_predictions.txt).

    python check_v3a.py MESH.npz [FIG.png]
"""
import sys
import time

import numpy as np

from mesh import VoronoiMesh
from operators import TRiSK
import mesh_vr as mv


def regions(m):
    lat, lon = np.degrees(m.latCell), np.degrees(m.lonCell)
    dp = mv.box_distance_km(lat, lon, mv.PATCH)
    dd = mv.box_distance_km(lat, lon, mv.DOMAIN)
    return {"patch": dp == 0,
            "transition": (dp > 0) & (dp < mv.TRANSITION_KM) & (dd == 0),
            "domain 12 km": (dp >= mv.TRANSITION_KM) & (dd == 0),
            "outside": dd > 0}


def near(m, lat, lon, k=20):
    x = np.array([np.cos(np.radians(lat)) * np.cos(np.radians(lon)),
                  np.cos(np.radians(lat)) * np.sin(np.radians(lon)),
                  np.sin(np.radians(lat))])
    return np.argsort(-(m.xCell @ x))[:k]


def main(path, fig=None):
    t0 = time.time()
    m = VoronoiMesh.load(path)
    print(f"loaded {m.nCells} cells in {time.time()-t0:.1f} s")
    # achieved spacing: mean dcEdge round each cell
    dc = np.zeros(m.nCells)
    for k in range(m.maxEdges):
        e = m.edgesOnCell[:, k]
        ok = e >= 0
        dc[ok] += m.dcEdge[e[ok]]
    dc = dc / m.nEdgesOnCell / 1e3
    tgt = mv.target_spacing(np.degrees(m.latCell), np.degrees(m.lonCell))
    ratio = dc / tgt
    reg = regions(m)
    inside = ~reg["outside"]
    print(f"\nM1 cells: global {m.nCells} (86 000-105 000), "
          f"inside domain {inside.sum()} (58 700-71 700)")
    print("\nM2 achieved/target spacing, median [5th, 95th pct]:")
    for k, s in reg.items():
        r = ratio[s]
        print(f"    {k:13s} {s.sum():6d} cells  {np.median(r):.3f} "
              f"[{np.percentile(r,5):.3f}, {np.percentile(r,95):.3f}]")
    for name, la, lo in (("Oswego", 43.455, -76.51), ("Syracuse", 43.048, -76.147),
                         ("40N 72W", 40.0, -72.0), ("Montague (Tug Hill)", 43.73, -75.52),
                         ("Kingston ON", 44.23, -76.48)):
        i = near(m, la, lo)
        print(f"    {name:20s} spacing {np.median(dc[i]):.2f} km "
              f"(target {np.median(tgt[i]):.2f})")
    q = m.check()
    op = TRiSK(m)
    rng = np.random.default_rng(1)
    psi = rng.standard_normal(m.nVertices)
    h = rng.standard_normal(m.nCells)
    d = np.abs(op.div(op.rot(psi))).max() / (
        np.abs(op.rot(psi)).max() * m.dvEdge.max() / m.areaCell.min())
    c = np.abs(op.curl(op.grad(h))).max() / (
        np.abs(op.grad(h)).max() * m.dcEdge.max() / m.areaTriangle.min())
    g = op.grad(op.vertex_to_cell(psi))
    p4 = np.abs(op.perp(op.rot(psi)) - g).max() / np.abs(g).max()
    rows, cols, vals = op._W
    nv = vals * m.dcEdge[rows] * m.dvEdge[rows]
    key = rows * m.nEdges + cols
    rkey = cols * m.nEdges + rows
    order = np.argsort(key)
    pos = np.searchsorted(key[order], rkey)
    asym = np.abs(nv + nv[order][pos]).max() / np.abs(nv).max()
    print(f"\nM3 Euler {q['euler']}; areas {q['area_cells_rel_err']:.1e}, "
          f"{q['area_tris_rel_err']:.1e}; div(rot) {d:.1e}; curl(grad) "
          f"{c:.1e}; TRiSK exactness {p4:.1e}; antisymmetry {asym:.1e}")
    print("\nM4 cells by number of sides:")
    for k, s in reg.items():
        ne = m.nEdgesOnCell[s]
        counts = {n: int((ne == n).sum()) for n in np.unique(ne)}
        print(f"    {k:13s} {counts}")
    # M5: acute triangles = all kites positive; triangles in the domain
    vlat, vlon = np.degrees(m.latVertex), np.degrees(m.lonVertex)
    vin = mv.box_distance_km(vlat, vlon, mv.DOMAIN) == 0
    kmin = m.kiteAreasOnVertex.min(1) / m.areaTriangle
    print(f"\nM5 triangles in domain with a non-positive kite: "
          f"{int((kmin[vin] <= 0).sum())} of {int(vin.sum())}; "
          f"min kite fraction {kmin[vin].min():.3f}; min dv/dc "
          f"{q['min_dvEdge_over_dcEdge']:.3f}")
    print(f"\nchecks took {time.time()-t0:.0f} s")
    if fig:
        plot(m, dc, fig)


def plot(m, dc, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    lat, lon = np.degrees(m.latCell), np.degrees(m.lonCell)
    fig, axs = plt.subplots(1, 2, figsize=(13, 5.2), constrained_layout=True)
    ax = axs[0]
    s = mv.box_distance_km(lat, lon, (36, -87, 48.5, -64)) == 0
    sc = ax.scatter(lon[s], lat[s], c=dc[s], s=0.3, cmap="viridis",
                    vmin=1.5, vmax=12, rasterized=True)
    for b, st in ((mv.PATCH, "w-"), (mv.DOMAIN, "k--")):
        la1, lo1, la2, lo2 = b
        ax.plot([lo1, lo2, lo2, lo1, lo1], [la1, la1, la2, la2, la1], st, lw=1)
    ax.set_xlim(-87, -64)
    ax.set_ylim(36, 48.5)
    ax.set_xlabel("longitude (deg)")
    ax.set_ylabel("latitude (deg)")
    ax.set_title("Cell spacing (km); white: 1.5 km box, dashed: domain",
                 fontsize=9)
    fig.colorbar(sc, ax=ax, label="mean cell-to-cell distance (km)")
    ax = axs[1]
    box = (43.25, -76.1, 43.85, -74.9)              # east edge of the box, Tug Hill
    sel = np.where(mv.box_distance_km(lat, lon, box) == 0)[0]
    polys, cols = [], []
    for i in sel:
        v = m.verticesOnCell[i, :m.nEdgesOnCell[i]]
        polys.append(np.stack([np.degrees(m.lonVertex[v]),
                               np.degrees(m.latVertex[v])], 1))
        cols.append(m.nEdgesOnCell[i])
    pc = PolyCollection(polys, array=np.array(cols), cmap="coolwarm",
                        edgecolors="k", linewidths=0.15)
    pc.set_clim(5, 7)
    ax.add_collection(pc)
    ax.set_xlim(box[1], box[3])
    ax.set_ylim(box[0], box[2])
    ax.axvline(mv.PATCH[3], color="g", lw=1.2)
    ax.set_aspect(1 / np.cos(np.radians(43.55)))
    ax.set_xlabel("longitude (deg)")
    ax.set_ylabel("latitude (deg)")
    ax.set_title("Voronoi cells at the 1.5 km box's east edge (green), Tug Hill\n"
                 "grey: 6 sides, blue: 5, red: 7", 
                 fontsize=9)
    fig.savefig(out, dpi=160)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
