"""
Spherical centroidal Voronoi mesh (SCVT) for the Voronoi prototype (stage V1).

What this builds
----------------
A quasi-uniform mesh of the whole sphere in the form MPAS uses (Ringler et al.
2008; Skamarock et al. 2012):

  * cells      -- Voronoi polygons around generator points (mostly hexagons,
                  12 pentagons). Scalars (h, theta, pi) live at generators.
  * edges      -- one per pair of neighbouring cells. The normal velocity
                  u_e lives here, at the midpoint of the cell-to-cell arc.
  * vertices   -- Voronoi corners = circumcentres of the Delaunay triangles.
                  Vorticity lives here.

This is the C-grid staggering NWP1 already uses (src/dynamics/grid.py), moved
from a lat/lon rectangle onto an unstructured mesh.

How it is built (numpy only; the compute server allows no installs)
------------------------------------------------------------------
1. An icosahedron is bisected `level` times and projected onto the sphere.
   The resulting triangles are the Delaunay triangulation; their vertices are
   the Voronoi generators. 10*4**level + 2 cells.
2. Lloyd iteration (Du et al. 1999) moves each generator to the centroid of
   its Voronoi cell. The triangle topology is held fixed, so this is only
   valid while the triangulation stays Delaunay; `check()` verifies that
   afterwards instead of assuming it.

Conventions (all tested in test_voronoi.py)
-------------------------------------------
* cellsOnEdge[e] = (c0, c1); the edge normal n_e points from c0 to c1.
* tangent t_e = k x n_e (k = local vertical). verticesOnEdge[e] = (v0, v1)
  with v1 on the t_e side (the left of n_e). dvEdge is SIGNED: it is negative
  only if the Delaunay property fails on that edge.
* edgesOnCell / verticesOnCell / cellsOnCell are counter-clockwise; vertex k
  of a cell lies between its edges k and k+1.
* cellsOnVertex / edgesOnVertex are counter-clockwise.
* edgeSignOnCell[i,k]   = +1 if n points out of cell i.
* edgeSignOnVertex[v,k] = +1 if a counter-clockwise circuit of v runs along n.
* kiteAreasOnVertex[v,k] = area of (cell cellsOnVertex[v,k]) intersect
  (triangle v). areaCell and areaTriangle are the sums of kites, so they
  partition the sphere exactly by construction.

All lengths are in metres and areas in m^2 on a sphere of radius `radius`
(default 6 371 220 m, the value used by Williamson et al. 1992 and MPAS).
Positions are stored as unit vectors.
"""

import numpy as np

EARTH_RADIUS = 6371220.0   # m (Williamson et al. 1992; MPAS)

# ---------------------------------------------------------------------------
# spherical geometry helpers (unit vectors, vectorised over leading axis)


def _normalize(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def arc_length(a, b):
    """Great-circle angle between unit vectors (robust for small angles)."""
    return np.arctan2(np.linalg.norm(np.cross(a, b), axis=-1),
                      np.sum(a * b, axis=-1))


def signed_tri_area(a, b, c):
    """Signed spherical-excess area of the triangle a, b, c on the unit
    sphere: positive when a -> b -> c is counter-clockwise seen from outside
    (Van Oosterom and Strackee 1983)."""
    num = np.sum(a * np.cross(b, c), axis=-1)
    den = 1.0 + np.sum(a * b, axis=-1) + np.sum(b * c, axis=-1) \
        + np.sum(c * a, axis=-1)
    return 2.0 * np.arctan2(num, den)


def circumcentre(a, b, c):
    """Spherical circumcentre of triangle a, b, c (unit vector on the same
    side as the triangle)."""
    n = np.cross(b - a, c - a)
    n = _normalize(n)
    s = np.sign(np.sum(n * (a + b + c), axis=-1))
    return n * s[..., None]


def lonlat(x):
    lon = np.arctan2(x[..., 1], x[..., 0])
    lat = np.arcsin(np.clip(x[..., 2], -1.0, 1.0))
    return lon, lat


# ---------------------------------------------------------------------------
# icosahedral seed


def icosahedron():
    p = (1.0 + 5.0 ** 0.5) / 2.0
    v = np.array([(-1, p, 0), (1, p, 0), (-1, -p, 0), (1, -p, 0),
                  (0, -1, p), (0, 1, p), (0, -1, -p), (0, 1, -p),
                  (p, 0, -1), (p, 0, 1), (-p, 0, -1), (-p, 0, 1)], float)
    f = np.array([(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11),
                  (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6), (7, 1, 8),
                  (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9),
                  (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1)])
    v = _normalize(v)
    return v, _orient_ccw(v, f)


def _orient_ccw(x, f):
    a, b, c = x[f[:, 0]], x[f[:, 1]], x[f[:, 2]]
    flip = signed_tri_area(a, b, c) < 0
    f = f.copy()
    f[flip] = f[flip][:, [0, 2, 1]]
    return f


def bisect(x, f):
    """Split every triangle into four, new points projected to the sphere."""
    nv = len(x)
    pairs = np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]])
    pairs.sort(axis=1)
    uniq, inv = np.unique(pairs, axis=0, return_inverse=True)
    inv = inv.reshape(-1)
    mid = _normalize(x[uniq[:, 0]] + x[uniq[:, 1]])
    nf = len(f)
    ab, bc, ca = (nv + inv[:nf], nv + inv[nf:2 * nf], nv + inv[2 * nf:])
    a, b, c = f[:, 0], f[:, 1], f[:, 2]
    f2 = np.concatenate([np.stack([a, ab, ca], 1), np.stack([b, bc, ab], 1),
                         np.stack([c, ca, bc], 1), np.stack([ab, bc, ca], 1)])
    return np.concatenate([x, mid]), f2


def icosahedral_triangulation(level):
    x, f = icosahedron()
    for _ in range(level):
        x, f = bisect(x, f)
    return x, _orient_ccw(x, f)


# ---------------------------------------------------------------------------
# Lloyd iteration with fixed topology


def _kite_pieces(x, f):
    """For every triangle corner, the two sub-triangles of its kite:
    (corner, mid(corner,next), circumcentre) and
    (corner, circumcentre, mid(prev,corner)). Returns corner cell index,
    signed areas and planar centroids of the pieces (unit sphere)."""
    xc = circumcentre(x[f[:, 0]], x[f[:, 1]], x[f[:, 2]])
    cells, areas, cents = [], [], []
    for k in range(3):
        a = x[f[:, k]]
        b = x[f[:, (k + 1) % 3]]
        c = x[f[:, (k + 2) % 3]]
        mab = _normalize(a + b)
        mca = _normalize(c + a)
        for p, q in ((mab, xc), (xc, mca)):
            cells.append(f[:, k])
            areas.append(signed_tri_area(a, p, q))
            cents.append(a + p + q)
    return (np.concatenate(cells), np.concatenate(areas),
            np.concatenate(cents))


def lloyd(x, f, max_iter=2000, tol=1e-12, verbose=False):
    """Move generators to their Voronoi-cell centroids (topology fixed).
    Returns new generators and the number of iterations used."""
    n = len(x)
    for it in range(1, max_iter + 1):
        cell, area, cent = _kite_pieces(x, f)
        acc = np.stack([np.bincount(cell, area * cent[:, d], minlength=n)
                        for d in range(3)], axis=1)
        xn = _normalize(acc)
        move = arc_length(x, xn).max()
        x = xn
        if verbose and it % 100 == 0:
            print(f"    lloyd {it}: max move {move:.3e} rad")
        if move < tol:
            break
    return x, it


# ---------------------------------------------------------------------------
# the mesh


class VoronoiMesh:
    """Connectivity and metric terms of a spherical Voronoi/Delaunay pair.
    Field names follow MPAS so the literature maps onto the code."""

    def __init__(self, xCell, triangles, radius=EARTH_RADIUS):
        self.radius = float(radius)
        x = np.asarray(xCell, float)
        # renormalising unit vectors changes last bits, and the circumcentres
        # amplify that ~100x; leave vectors that are already unit untouched so
        # save -> load reproduces the mesh bit for bit
        if np.abs(np.linalg.norm(x, axis=1) - 1.0).max() > 1e-15:
            x = _normalize(x)
        f = _orient_ccw(x, np.asarray(triangles))
        self.xCell = x
        self.cellsOnVertex = f
        self.nCells, self.nVertices = len(x), len(f)
        R, R2 = self.radius, self.radius ** 2

        # --- vertices (triangle circumcentres)
        self.xVertex = circumcentre(x[f[:, 0]], x[f[:, 1]], x[f[:, 2]])

        # --- edges: unique cell pairs; left triangle of directed c0->c1
        nv = self.nVertices
        directed = np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]])
        tri_of = np.tile(np.arange(nv), 3)
        key = np.sort(directed, axis=1)
        uniq, inv = np.unique(key, axis=0, return_inverse=True)
        inv = inv.reshape(-1)
        self.nEdges = ne = len(uniq)
        self.cellsOnEdge = uniq                      # c0 < c1
        v0 = np.full(ne, -1)
        v1 = np.full(ne, -1)
        forward = directed[:, 0] == uniq[inv, 0]     # directed c0 -> c1
        v1[inv[forward]] = tri_of[forward]           # triangle on the left
        v0[inv[~forward]] = tri_of[~forward]
        assert (v0 >= 0).all() and (v1 >= 0).all(), "open surface"
        self.verticesOnEdge = np.stack([v0, v1], axis=1)
        # edgesOnVertex in the same order as the directed edges (a,b),(b,c),(c,a)
        self.edgesOnVertex = inv.reshape(3, nv).T.copy()
        cov = f
        self.edgeSignOnVertex = np.where(
            self.verticesOnEdge[self.edgesOnVertex, 1]
            == np.arange(nv)[:, None], 1, -1)

        c0, c1 = uniq[:, 0], uniq[:, 1]
        xa, xb = x[c0], x[c1]
        self.xEdge = _normalize(xa + xb)
        d = xb - xa
        d = d - np.sum(d * self.xEdge, -1, keepdims=True) * self.xEdge
        self.normalEdge = _normalize(d)
        self.tangentEdge = np.cross(self.xEdge, self.normalEdge)
        self.dcEdge = R * arc_length(xa, xb)
        xv0, xv1 = self.xVertex[v0], self.xVertex[v1]
        sgn = np.sign(np.sum((xv1 - xv0) * self.tangentEdge, -1))
        self.dvEdge = R * arc_length(xv0, xv1) * sgn

        # --- per-cell ordered lists (counter-clockwise)
        self._build_cell_lists(f, directed, tri_of, inv)

        # --- kites, cell and triangle areas
        kites = np.zeros((nv, 3))
        for k in range(3):
            a = x[cov[:, k]]
            b = x[cov[:, (k + 1) % 3]]
            c = x[cov[:, (k + 2) % 3]]
            xc = self.xVertex
            kites[:, k] = (signed_tri_area(a, _normalize(a + b), xc)
                           + signed_tri_area(a, xc, _normalize(c + a)))
        self.kiteAreasOnVertex = R2 * kites
        self.areaTriangle = self.kiteAreasOnVertex.sum(axis=1)
        self.areaCell = np.bincount(cov.ravel(),
                                    self.kiteAreasOnVertex.ravel(),
                                    minlength=self.nCells)

        self.lonCell, self.latCell = lonlat(self.xCell)
        self.lonEdge, self.latEdge = lonlat(self.xEdge)
        self.lonVertex, self.latVertex = lonlat(self.xVertex)

    def _build_cell_lists(self, f, directed, tri_of, inv):
        """Walk round each cell. For a CCW triangle (a, b, c) the triangle
        that follows it counter-clockwise round a is the one with directed
        edge (a, c) -- i.e. its corner a is followed by c."""
        nc = self.nCells
        # corner table: for triangle t, corner a, next b, edge index of (a,b)
        nv = len(f)
        ca = np.concatenate([f[:, 0], f[:, 1], f[:, 2]])
        cb = np.concatenate([f[:, 1], f[:, 2], f[:, 0]])
        ct = np.tile(np.arange(nv), 3)
        ce = inv                    # same ordering as `directed`
        lookup = {}
        for r in range(len(ca)):
            lookup[(int(ca[r]), int(cb[r]))] = r
        nEdgesOnCell = np.bincount(ca, minlength=nc)
        maxE = int(nEdgesOnCell.max())
        eoc = np.full((nc, maxE), -1)
        voc = np.full((nc, maxE), -1)
        coc = np.full((nc, maxE), -1)
        first = np.full(nc, -1)
        first[ca[::-1]] = np.arange(len(ca))[::-1]
        for i in range(nc):
            r = int(first[i])
            for k in range(int(nEdgesOnCell[i])):
                b = int(cb[r])
                eoc[i, k] = ce[r]          # edge (i, b_k)
                coc[i, k] = b
                voc[i, k] = ct[r]          # triangle (i, b_k, b_{k+1})
                # next triangle round i: corner i followed by c = third vertex
                t = ct[r]
                tri = f[t]
                c = int(tri[(list(tri).index(i) + 2) % 3])
                r = lookup[(i, c)]
            assert r == first[i], f"cell {i} not closed"
        self.nEdgesOnCell = nEdgesOnCell
        self.maxEdges = maxE
        self.edgesOnCell = eoc
        self.verticesOnCell = voc
        self.cellsOnCell = coc
        valid = eoc >= 0
        es = np.where(self.cellsOnEdge[np.where(valid, eoc, 0), 0]
                      == np.arange(nc)[:, None], 1, -1)
        self.edgeSignOnCell = np.where(valid, es, 0)

    # -----------------------------------------------------------------------
    def check(self):
        """Return a dict of mesh-quality numbers; the tests decide pass/fail."""
        R2 = self.radius ** 2
        sphere = 4.0 * np.pi * R2
        out = {
            "euler": self.nCells - self.nEdges + self.nVertices,
            "area_cells_rel_err": abs(self.areaCell.sum() / sphere - 1),
            "area_tris_rel_err": abs(self.areaTriangle.sum() / sphere - 1),
            "min_dvEdge_over_dcEdge": float((self.dvEdge / self.dcEdge).min()),
            "min_kite_frac": float((self.kiteAreasOnVertex
                                    / self.areaTriangle[:, None]).min()),
            "cell_area_ratio": float(self.areaCell.max() / self.areaCell.min()),
            "dc_km_min_max": (self.dcEdge.min() / 1e3, self.dcEdge.max() / 1e3),
        }
        return out

    # -----------------------------------------------------------------------
    _SAVE = ("xCell", "cellsOnVertex")

    def save(self, path):
        np.savez_compressed(path, xCell=self.xCell,
                            triangles=self.cellsOnVertex, radius=self.radius)

    @classmethod
    def load(cls, path):
        z = np.load(path)
        return cls(z["xCell"], z["triangles"], float(z["radius"]))


def icosahedral_scvt(level, lloyd_iter=2000, tol=1e-12, radius=EARTH_RADIUS,
                     verbose=False):
    """Quasi-uniform global SCVT: 10*4**level + 2 cells.
    level 4 ~ 480 km, 5 ~ 240 km, 6 ~ 120 km, 7 ~ 60 km spacing."""
    x, f = icosahedral_triangulation(level)
    if lloyd_iter:
        x, _ = lloyd(x, f, max_iter=lloyd_iter, tol=tol, verbose=verbose)
    return VoronoiMesh(x, f, radius)
