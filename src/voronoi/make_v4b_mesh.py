"""
The V4b test mesh: mesh D's recipe (mesh_vr.py, row-seeded transition ring)
at 4x the spacing in the Lake Ontario box and 2x in the domain: 6 km in the
box, graded over 200 km to 24 km, coarse outside. Used for the 24 h gate runs
until the C kernel (V4d) makes mesh D itself affordable.

    python make_v4b_mesh.py OUT.npz [ITERATIONS]
"""
import sys
import time

import mesh_vr

mesh_vr.H_FINE, mesh_vr.H_DOMAIN = 6.0, 24.0

if __name__ == "__main__":
    t0 = time.time()
    m, it, hist = mesh_vr.build(int(sys.argv[2]) if len(sys.argv) > 2 else 2000, "rows")
    m.save(sys.argv[1])
    print(f"saved {sys.argv[1]}: {m.nCells} cells, {it} iterations, {time.time()-t0:.0f} s")
