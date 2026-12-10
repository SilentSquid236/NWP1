"""
V3b figure: case-2 error on the global mesh after 24 h, the regional run's
difference from it, and the gravity-wave pulse with the part the regional
edge reflected, at 6 h.

    python plot_v3b.py v3b_fields.npz OUT.png
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt     # noqa: E402
import numpy as np                  # noqa: E402

import mesh_vr as mv                # noqa: E402


def panel(fig, ax, lon, lat, z, lim, title, cmap="RdBu_r"):
    sc = ax.scatter(lon, lat, c=z, s=0.25, cmap=cmap, vmin=-lim, vmax=lim,
                    rasterized=True)
    la1, lo1, la2, lo2 = mv.PATCH
    ax.plot([lo1, lo2, lo2, lo1, lo1], [la1, la1, la2, la2, la1], "k-", lw=0.8)
    ax.set_xlim(-85, -66)
    ax.set_ylim(37, 47.5)
    ax.set_title(title, fontsize=9)
    ax.tick_params(labelsize=7)
    fig.colorbar(sc, ax=ax, label="m", shrink=0.85)


def main(path, out):
    z = np.load(path)
    lon, lat = z["lon"], z["lat"]
    fig, axs = plt.subplots(2, 2, figsize=(12, 7.5), constrained_layout=True)
    e = z["err_g1"]
    panel(fig, axs[0, 0], lon, lat, e, np.percentile(np.abs(e), 99.5),
          "Case 2, global mesh, 24 h: height error (m)")
    d = z["diff_r1"]
    panel(fig, axs[0, 1], lon, lat, d, np.percentile(np.abs(d), 99.5),
          "Case 2, 24 h: regional run minus global run (m)")
    s = z["signal"]
    panel(fig, axs[1, 0], lon, lat, s, np.percentile(np.abs(s), 99.5),
          "Pulse, global mesh, 6 h: height signal (m)")
    r = z["reflection"]
    panel(fig, axs[1, 1], lon, lat, r, np.percentile(np.abs(s), 99.5),
          "Pulse, 6 h: regional minus global (same scale as the signal)")
    for ax in axs[1]:
        ax.set_xlabel("longitude (deg)", fontsize=8)
    for ax in axs[:, 0]:
        ax.set_ylabel("latitude (deg)", fontsize=8)
    fig.savefig(out, dpi=150)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
