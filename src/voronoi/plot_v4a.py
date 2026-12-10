"""
V4a figure: Jablonowski-Williamson baroclinic wave on the Voronoi sigma core,
surface pressure and 850 hPa temperature at the end of the run (northern
hemisphere), and the steady-state run's surface pressure for comparison.

    python plot_v4a.py RESULT_DIR LEVEL OUT.png
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt          # noqa: E402
import matplotlib.tri as mtri            # noqa: E402
import numpy as np                       # noqa: E402


def tri(lon, lat):
    t = mtri.Triangulation(lon, lat)
    x = lon[t.triangles]
    t.set_mask(x.max(1) - x.min(1) > 180)
    return t


def main(d, level, out):
    w = np.load(f"{d}/v4a_jw_L{level}_p1.npz", allow_pickle=True)
    s = np.load(f"{d}/v4a_jw_L{level}_p0.npz", allow_pickle=True)
    fig, axs = plt.subplots(3, 1, figsize=(10, 10), constrained_layout=True)
    for ax, z, title, lv in (
            (axs[0], w["ps"] / 100, "Baroclinic wave, day 9: surface pressure (hPa)",
             np.arange(940, 1021, 5)),
            (axs[1], w["T850"], "Baroclinic wave, day 9: temperature at the level nearest 850 hPa (K)",
             np.arange(220, 311, 5)),
            (axs[2], s["ps"] / 100, "Steady state (no perturbation), day 9: surface pressure (hPa)",
             np.arange(990, 1011, 1))):
        lon, lat = w["lon"], w["lat"]
        t = tri(lon, lat)
        cf = ax.tricontourf(t, z, levels=lv, cmap="viridis", extend="both")
        ax.tricontour(t, z, levels=lv, colors="k", linewidths=0.3)
        fig.colorbar(cf, ax=ax, shrink=0.9)
        ax.set_xlim(-180, 180)
        ax.set_ylim(0, 90)
        ax.set_title(title, fontsize=9)
        ax.set_ylabel("latitude (deg)", fontsize=8)
        ax.tick_params(labelsize=7)
    axs[-1].set_xlabel("longitude (deg)", fontsize=8)
    fig.savefig(out, dpi=140)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), sys.argv[3])
