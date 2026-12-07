"""
Stage V1 tests: the spherical Voronoi mesh and the TRiSK operators.

Predictions for these numbers are in v1_predictions.txt, written before the
code first ran. Exact identities are tested to round-off; convergence orders
are measured, printed and compared with the predictions.

Run:  python test_voronoi.py            (levels 3-6, about a minute)
      python test_voronoi.py --quick    (levels 3-5)
"""

import sys
import time

import numpy as np

from mesh import icosahedral_scvt, icosahedral_triangulation, VoronoiMesh
from operators import TRiSK

PASS, FAIL = "PASS", "FAIL"
results = []


def report(name, ok, detail):
    results.append(ok)
    print(f"  [{PASS if ok else FAIL}] {name}\n        {detail}")


# --- analytic test function F = x y + z^2 + x^2 z on the sphere ------------
def F(x):
    return x[:, 0] * x[:, 1] + x[:, 2] ** 2 + x[:, 0] ** 2 * x[:, 2]


def gradF_ambient(x):
    X, Y, Z = x[:, 0], x[:, 1], x[:, 2]
    return np.stack([Y + 2 * X * Z, X, 2 * Z + X ** 2], axis=1)


def surface_grad(x, R):
    g = gradF_ambient(x)
    return (g - np.sum(g * x, 1, keepdims=True) * x) / R


def surface_laplacian(x, R):
    X, Y, Z = x[:, 0], x[:, 1], x[:, 2]
    H = np.zeros((len(x), 3, 3))
    H[:, 0, 0] = 2 * Z
    H[:, 0, 1] = H[:, 1, 0] = 1.0
    H[:, 0, 2] = H[:, 2, 0] = 2 * X
    H[:, 2, 2] = 2.0
    tr = np.trace(H, axis1=1, axis2=2)
    xHx = np.einsum("ni,nij,nj->n", x, H, x)
    xg = np.sum(x * gradF_ambient(x), 1)
    return (tr - xHx - 2 * xg) / R ** 2


def l2(err, w):
    return np.sqrt(np.sum(w * err ** 2) / np.sum(w))


def linf(err):
    return np.abs(err).max()


# ---------------------------------------------------------------------------
def main(levels):
    rng = np.random.default_rng(20261205)
    conv = {k: [] for k in ("grad", "div", "curl", "lap", "perp")}
    dx = []
    meshes = {}
    for lev in levels:
        t0 = time.time()
        m = icosahedral_scvt(lev)
        tm = time.time() - t0
        t0 = time.time()
        op = TRiSK(m, sign=1.0)
        top = time.time() - t0
        meshes[lev] = (m, op)
        q = m.check()
        print(f"\nlevel {lev}: {m.nCells} cells, {m.nEdges} edges, "
              f"{m.nVertices} vertices; dcEdge {q['dc_km_min_max'][0]:.1f}-"
              f"{q['dc_km_min_max'][1]:.1f} km; mesh {tm:.1f} s, "
              f"weights {top:.1f} s")

        # P1
        report(f"P1 L{lev} Euler characteristic = 2", q["euler"] == 2,
               f"C - E + V = {q['euler']}")
        report(f"P1 L{lev} areas sum to the sphere",
               q["area_cells_rel_err"] < 1e-12 and q["area_tris_rel_err"] < 1e-12,
               f"cells {q['area_cells_rel_err']:.2e}, "
               f"triangles {q['area_tris_rel_err']:.2e}")
        # P2
        report(f"P2 L{lev} Delaunay and well-centred",
               q["min_dvEdge_over_dcEdge"] > 0 and q["min_kite_frac"] > 0,
               f"min dv/dc {q['min_dvEdge_over_dcEdge']:.3f}, "
               f"min kite/triangle {q['min_kite_frac']:.3f}")

        # P3
        psi = rng.standard_normal(m.nVertices)
        h = rng.standard_normal(m.nCells)
        d = op.div(op.rot(psi))
        scale = np.abs(op.rot(psi)).max() * m.dvEdge.max() / m.areaCell.min()
        c = op.curl(op.grad(h))
        scale_c = np.abs(op.grad(h)).max() * m.dcEdge.max() / m.areaTriangle.min()
        report(f"P3 L{lev} div(rot psi) = 0, curl(grad h) = 0",
               linf(d) / scale < 1e-12 and linf(c) / scale_c < 1e-12,
               f"div {linf(d)/scale:.1e}, curl {linf(c)/scale_c:.1e} (relative)")

        # P4 (as corrected in v1_predictions_erratum.txt): both signs
        gh = op.grad(op.vertex_to_cell(psi))
        res = {}
        for s in (1.0, -1.0):
            ops = op if s == 1.0 else TRiSK(m, sign=-1.0)
            r = ops.perp(ops.rot(psi)) - gh
            res[s] = linf(r) / linf(gh)
        ok = min(res.values()) < 1e-11 and max(res.values()) > 1e-2
        good = min(res, key=res.get)
        report(f"P4 L{lev} TRiSK geostrophic exactness (one sign only)", ok,
               f"sign +1: {res[1.0]:.1e}, sign -1: {res[-1.0]:.1e}; "
               f"exact sign {good:+.0f}")
        if good != 1.0:
            op = TRiSK(m, sign=good)
            meshes[lev] = (m, op)

        # P5
        rows, cols, vals = op._W
        N = {}
        for r_, c_, v_ in zip(rows, cols, vals * m.dcEdge[rows] * m.dvEdge[rows]):
            N[(int(r_), int(c_))] = N.get((int(r_), int(c_)), 0.0) + v_
        asym = max(abs(v + N.get((c_, r_), 0.0)) for (r_, c_), v in N.items())
        big = max(abs(v) for v in N.values())
        report(f"P5 L{lev} dc*dv*W antisymmetric", asym / big < 1e-13,
               f"max |N + N^T| / max |N| = {asym/big:.1e}")

        # convergence fields
        R = m.radius
        ge = surface_grad(m.xEdge, R)
        u_grad = np.sum(ge * m.normalEdge, 1)        # n . grad F
        ut_grad = np.sum(ge * m.tangentEdge, 1)      # t . grad F
        u_rot = -ut_grad                             # n . (k x grad F)
        Fc = F(m.xCell)
        lapc = surface_laplacian(m.xCell, R)
        lapv = surface_laplacian(m.xVertex, R)
        we = m.dcEdge * m.dvEdge
        conv["grad"].append(l2(op.grad(Fc) - u_grad, we))
        conv["div"].append(l2(op.div(u_grad) - lapc, m.areaCell))
        conv["curl"].append(l2(op.curl(u_rot) - lapv, m.areaTriangle))
        conv["lap"].append(l2(op.div(op.grad(Fc)) - lapc, m.areaCell))
        conv["perp"].append(l2(op.perp(u_grad) - ut_grad, we))
        dx.append(np.mean(m.dcEdge))

        if lev == levels[-1]:
            xr, fr = icosahedral_triangulation(lev)
            raw = VoronoiMesh(xr, fr, R).check()["cell_area_ratio"]
            report(f"P8 L{lev} Lloyd improves area uniformity",
                   raw > 1.5 and q["cell_area_ratio"] < 1.3,
                   f"max/min cell area: raw {raw:.3f}, SCVT "
                   f"{q['cell_area_ratio']:.3f}")

    # P6/P7 orders (last pair of levels)
    print("\nconvergence (L2 error; order between successive levels)")
    orders = {}
    for k, e in conv.items():
        o = [np.log(e[i] / e[i + 1]) / np.log(dx[i] / dx[i + 1])
             for i in range(len(e) - 1)]
        orders[k] = o[-1]
        print(f"    {k:5s} " + "  ".join(f"{v:.3e}" for v in e)
              + "   orders " + " ".join(f"{v:.2f}" for v in o))
    report("P6 grad order 1.8-2.2", 1.8 <= orders["grad"] <= 2.2,
           f"{orders['grad']:.2f}")
    report("P6 div order >= 1.5", orders["div"] >= 1.5, f"{orders['div']:.2f}")
    report("P6 curl order >= 1.0", orders["curl"] >= 1.0, f"{orders['curl']:.2f}")
    report("P6 Laplacian order >= 1.5", orders["lap"] >= 1.5,
           f"{orders['lap']:.2f}")
    report("P7 TRiSK perp order >= 0.5", orders["perp"] >= 0.5,
           f"{orders['perp']:.2f}")

    # round trip through save/load
    m, _ = meshes[levels[0]]
    import os
    import tempfile
    p = os.path.join(tempfile.gettempdir(), "v1_mesh_roundtrip.npz")
    m.save(p)
    m2 = VoronoiMesh.load(p)
    same_int = all(np.array_equal(getattr(m, a), getattr(m2, a))
                   for a in ("cellsOnEdge", "edgesOnCell", "verticesOnEdge",
                             "cellsOnVertex"))
    same_f = all(np.array_equal(getattr(m, a), getattr(m2, a))
                 for a in ("dcEdge", "dvEdge", "areaCell", "areaTriangle"))
    report("save/load round trip (bit for bit)", same_int and same_f,
           f"connectivity identical: {same_int}; metrics identical: {same_f}")

    print(f"\n{sum(results)}/{len(results)} passed")
    return all(results)


if __name__ == "__main__":
    lv = [3, 4, 5] if "--quick" in sys.argv else [3, 4, 5, 6]
    sys.exit(0 if main(lv) else 1)
