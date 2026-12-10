"""
Q7: cost per cell per step of the Voronoi shallow water against the existing
C-grid shallow_water.py (src/dynamics), same machine, one process.

    python bench_v2.py            (needs ../dynamics on the path)
"""
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "dynamics"))

from grid import CGrid                        # noqa: E402
from shallow_water import ShallowWaterModel   # noqa: E402
from mesh import icosahedral_scvt             # noqa: E402
from operators import TRiSK                   # noqa: E402
import swe                                    # noqa: E402


def best_of(fn, reps=5):
    t = []
    for _ in range(reps):
        t0 = time.perf_counter()
        fn()
        t.append(time.perf_counter() - t0)
    return min(t)


def main():
    nsteps = 20
    m = icosahedral_scvt(5)                     # 10 242 cells
    op = TRiSK(m)
    h, u, b = swe.case5(m)
    mod = swe.ShallowWaterSphere(m, op, b=b)

    def run_v():
        hh, uu = h, u
        for _ in range(nsteps):
            hh, uu = mod.step(hh, uu, 100.0)
    tv = best_of(run_v) / nsteps / m.nCells * 1e6

    ny, nx = 101, 101                           # 10 201 cells
    g = CGrid(nx, ny, 100e3, 100e3)
    sw = ShallowWaterModel(g, H=5960.0)
    sw.h += np.random.default_rng(0).standard_normal((ny, nx))
    dt = 0.5 * sw.max_dt()
    state = (sw.u.copy(), sw.v.copy(), sw.h.copy())

    def run_c():
        sw.u, sw.v, sw.h = (a.copy() for a in state)
        for _ in range(nsteps):
            sw.step(dt)
    tc = best_of(run_c) / nsteps / (nx * ny) * 1e6
    print(f"Voronoi TRiSK: {tv:.3f} us per cell per step ({m.nCells} cells)")
    print(f"C-grid (shallow_water.py): {tc:.3f} us per cell per step "
          f"({nx*ny} cells)")
    print(f"ratio Voronoi / C-grid: {tv/tc:.2f}")


if __name__ == "__main__":
    main()
