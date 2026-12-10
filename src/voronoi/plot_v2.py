"""
Figures for the V2 record: case 5 free-surface height at day 15 and case 6
height at days 0 and 14 (level 6), and the energy drift of case 5.

    python plot_v2.py RESULT_DIR OUT.png
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt            # noqa: E402
import matplotlib.tri as mtri              # noqa: E402
import numpy as np                         # noqa: E402


def field(ax, lon, lat, z, levels, title):
    lon = np.degrees(lon)
    lat = np.degrees(lat)
    tri = mtri.Triangulation(lon, lat)
    # drop triangles that wrap across the date line
    x = lon[tri.triangles]
    tri.set_mask(x.max(1) - x.min(1) > 180)
    cs = ax.tricontour(tri, z, levels=levels, colors="k", linewidths=0.6)
    ax.clabel(cs, fmt="%d", fontsize=6)
    ax.set_xlim(-180, 180)
    ax.set_ylim(-90, 90)
    ax.set_xticks(range(-180, 181, 60))
    ax.set_yticks(range(-90, 91, 30))
    ax.set_title(title, fontsize=9)
    ax.set_xlabel("longitude (deg)", fontsize=8)
    ax.set_ylabel("latitude (deg)", fontsize=8)
    ax.tick_params(labelsize=7)


def main(d, out):
    t5 = np.load(f"{d}/v2_tc5_L6_dt1.npz")
    t6 = np.load(f"{d}/v2_tc6_L6.npz")
    s5 = {k: np.load(f"{d}/v2_tc5_L5_dt{k}.npz")["series"] for k in ("1", "2")}
    fig, axs = plt.subplots(2, 2, figsize=(11, 7.5), constrained_layout=True)
    field(axs[0, 0], t5["lon"], t5["lat"], t5["h"] + t5["b"],
          np.arange(5050, 6000, 50),
          "Case 5, free-surface height (m), day 15, level 6 (40 962 cells)")
    lv = np.arange(8100, 10600, 100)
    field(axs[1, 0], t6["lon"], t6["lat"], t6["h0"], lv,
          "Case 6, height (m), day 0, level 6")
    field(axs[1, 1], t6["lon"], t6["lat"], t6["h"], lv,
          "Case 6, height (m), day 14, level 6")
    ax = axs[0, 1]
    for k, ls in (("1", "-"), ("2", "--")):
        s = s5[k]
        ax.plot(s[:, 0], s[:, 2], ls, color="k",
                label=f"energy, dt{'' if k == '1' else '/2'}")
    ax.set_xlabel("day", fontsize=8)
    ax.set_ylabel("E(t)/E(0) - 1", fontsize=8)
    ax.set_title("Case 5 total energy drift, level 5, dt and dt/2",
                 fontsize=9)
    ax.legend(fontsize=7, frameon=False)
    ax.tick_params(labelsize=7)
    fig.savefig(out, dpi=150)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
