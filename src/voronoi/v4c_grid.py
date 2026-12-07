"""
Test V4c: moving fields between the production 12 km grid and a regional
Voronoi mesh (v4c_predictions.txt, md5 67b9c9af). NumPy only, so it runs on
the server.

Grid -> mesh: bilinear in (lat, lon) on the grid's regular lat/lon spacing.
  Scalars at cell centres. Wind: the grid's u lives on western cell faces
  (x - dx/2) and v on southern faces (y - dy/2) (grid.py); the east wind is
  sampled from the u faces and the north wind from the v faces at each edge
  midpoint, then dotted with the edge normal.
Mesh -> grid: barycentric in the triangle of three cell centres (a Voronoi
  vertex) that holds the target point, found by nearest cell then a search of
  that cell's vertices; nearest cell where no triangle holds the point (the
  cut's outer edge). Scalars to grid centres; the cells' reconstructed east
  wind to the u faces, north wind to the v faces.
"""
import numpy as np


class GridMap:
    def __init__(self, lat2d, lon2d, mesh):
        lat2d, lon2d = np.asarray(lat2d, float), np.asarray(lon2d, float)
        if lat2d.ndim == 1:
            lat2d, lon2d = np.meshgrid(lat2d, lon2d, indexing="ij")
        self.lat, self.lon = lat2d, lon2d
        self.ny, self.nx = lat2d.shape
        self.lat0, self.dlat = lat2d[0, 0], lat2d[1, 0] - lat2d[0, 0]
        self.lon0, self.dlon = lon2d[0, 0], lon2d[0, 1] - lon2d[0, 0]
        assert np.allclose(lat2d, self.lat0 + self.dlat * np.arange(self.ny)[:, None], atol=1e-6)
        assert np.allclose(lon2d, self.lon0 + self.dlon * np.arange(self.nx)[None, :], atol=1e-6)
        self.m = mesh
        self.clat = np.degrees(mesh.latCell)
        self.clon = np.degrees(mesh.lonCell)
        self.elat = np.degrees(mesh.latEdge)
        self.elon = np.degrees(mesh.lonEdge)
        # edge normal components along east / north at the edge midpoint
        lo, la = np.radians(self.elon), np.radians(self.elat)
        east = np.stack([-np.sin(lo), np.cos(lo), np.zeros_like(lo)], 1)
        north = np.stack([-np.sin(la) * np.cos(lo), -np.sin(la) * np.sin(lo), np.cos(la)], 1)
        self.n_e = np.sum(mesh.normalEdge * east, 1)
        self.n_n = np.sum(mesh.normalEdge * north, 1)
        # mesh -> grid weights for centres, u faces, v faces
        self.w_c = self._weights(lat2d, lon2d)
        self.w_u = self._weights(lat2d, lon2d - 0.5 * self.dlon)
        self.w_v = self._weights(lat2d - 0.5 * self.dlat, lon2d)

    # ---- grid -> mesh ---------------------------------------------------------
    def _bilinear(self, f, lat, lon, lat0, lon0):
        """f (..., ny, nx) at points (lat, lon); grid origin (lat0, lon0)."""
        y = np.clip((lat - lat0) / self.dlat, 0, self.ny - 1)
        x = np.clip((lon - lon0) / self.dlon, 0, self.nx - 1)
        j0 = np.minimum(np.floor(y).astype(int), self.ny - 2)
        i0 = np.minimum(np.floor(x).astype(int), self.nx - 2)
        fy, fx = y - j0, x - i0
        return ((1 - fy) * (1 - fx) * f[..., j0, i0] + (1 - fy) * fx * f[..., j0, i0 + 1]
                + fy * (1 - fx) * f[..., j0 + 1, i0] + fy * fx * f[..., j0 + 1, i0 + 1])

    def to_cells(self, f):
        return self._bilinear(np.asarray(f, float), self.clat, self.clon, self.lat0, self.lon0)

    def to_edges(self, u, v):
        """Grid u (western faces), v (southern faces) -> edge-normal wind."""
        ue = self._bilinear(np.asarray(u, float), self.elat, self.elon,
                            self.lat0, self.lon0 - 0.5 * self.dlon)
        vn = self._bilinear(np.asarray(v, float), self.elat, self.elon,
                            self.lat0 - 0.5 * self.dlat, self.lon0)
        return ue * self.n_e + vn * self.n_n

    # ---- mesh -> grid ---------------------------------------------------------
    def _weights(self, lat2d, lon2d):
        m = self.m
        lat0 = np.radians(np.mean(self.clat))
        cx, cy = np.radians(self.clon) * np.cos(lat0), np.radians(self.clat)
        px = (np.radians(lon2d) * np.cos(lat0)).ravel()
        py = np.radians(lat2d).ravel()
        n = px.size
        near = np.empty(n, int)
        for s in range(0, n, 2000):                     # nearest cell, chunked
            d = (px[s:s + 2000, None] - cx[None, :]) ** 2 + (py[s:s + 2000, None] - cy[None, :]) ** 2
            near[s:s + 2000] = np.argmin(d, 1)
        idx = np.repeat(near[:, None], 3, 1)
        w = np.zeros((n, 3))
        w[:, 0] = 1.0
        found = np.zeros(n, bool)
        voc = m.verticesOnCell[near]                     # (n, maxE)
        for j in range(voc.shape[1]):
            v = voc[:, j]
            ok = (v >= 0) & ~found
            if not ok.any():
                continue
            vv = np.where(v >= 0, v, 0)
            cov = m.cellsOnVertex[vv]                    # (n, 3)
            okc = ok & (cov >= 0).all(1)
            c = np.where(cov >= 0, cov, 0)
            x1, y1 = cx[c[:, 0]], cy[c[:, 0]]
            x2, y2 = cx[c[:, 1]], cy[c[:, 1]]
            x3, y3 = cx[c[:, 2]], cy[c[:, 2]]
            det = (y2 - y3) * (x1 - x3) + (x3 - x2) * (y1 - y3)
            det = np.where(det == 0, 1e-300, det)
            l1 = ((y2 - y3) * (px - x3) + (x3 - x2) * (py - y3)) / det
            l2 = ((y3 - y1) * (px - x3) + (x1 - x3) * (py - y3)) / det
            l3 = 1 - l1 - l2
            inside = okc & (l1 >= -1e-9) & (l2 >= -1e-9) & (l3 >= -1e-9)
            idx[inside] = c[inside]
            w[inside] = np.stack([l1, l2, l3], 1)[inside]
            found |= inside
        self.n_fallback = getattr(self, "n_fallback", 0) + int((~found).sum())
        return idx.reshape(lat2d.shape + (3,)), w.reshape(lat2d.shape + (3,))

    @staticmethod
    def _apply(wts, f):
        idx, w = wts
        return np.sum(np.asarray(f)[..., idx] * w, axis=-1)

    def cells_to_grid(self, f):
        return self._apply(self.w_c, f)

    def winds_to_grid(self, ue, vn):
        """Cell east / north wind -> grid u (western faces), v (southern faces)."""
        return self._apply(self.w_u, ue), self._apply(self.w_v, vn)
