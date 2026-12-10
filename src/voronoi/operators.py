"""
TRiSK discrete operators on a spherical Voronoi C-grid (stage V1).

The operators are the "mimetic" set of Thuburn et al. (2009) and Ringler et
al. (2010), the scheme of the MPAS atmosphere (Skamarock et al. 2012):

  grad      cell   -> edge    (h[c1] - h[c0]) / dcEdge          normal gradient
  div       edge   -> cell    sum(sign * dvEdge * u) / areaCell
  curl      edge   -> vertex  sum(sign * dcEdge * u) / areaTriangle
  grad_t    vertex -> edge    (psi[v1] - psi[v0]) / dvEdge      tangential grad
  rot       vertex -> edge    -(psi[v1] - psi[v0]) / dvEdge     n . (k x grad psi)
  cell_to_vertex / vertex_to_cell   kite-area weighted averages
  perp      edge   -> edge    TRiSK reconstruction of the tangential velocity
  kinetic_energy  edge -> cell  sum(dcEdge*dvEdge/4 * u^2) / areaCell

Exact properties (proved in the papers, tested to round-off in
test_voronoi.py, not assumed):
  div(rot psi) = 0,  curl(grad h) = 0                       (mimetic)
  perp(rot psi) = grad(vertex_to_cell psi), psi at vertices  (steady geostrophic
                                                             modes, Thuburn 2009)
  dcEdge*dvEdge*W is antisymmetric                          (Coriolis does no work)

Everything is numpy with precomputed index arrays: no SciPy, so the operators
run on the compute server as it is.
"""

import numpy as np


class TRiSK:
    def __init__(self, mesh, sign=1.0):
        """sign: global orientation factor of the TRiSK weights. It is fixed
        by the geostrophic-exactness test, not chosen by hand: the test runs
        both and only one can pass."""
        self.m = m = mesh
        self.c0 = m.cellsOnEdge[:, 0]
        self.c1 = m.cellsOnEdge[:, 1]
        self.v0 = m.verticesOnEdge[:, 0]
        self.v1 = m.verticesOnEdge[:, 1]
        self._build_weights(sign)

    # --- basic operators ----------------------------------------------------
    def grad(self, h):
        return (h[self.c1] - h[self.c0]) / self.m.dcEdge

    def div(self, u):
        m = self.m
        flux = m.dvEdge * u
        return (np.bincount(self.c0, flux, minlength=m.nCells)
                - np.bincount(self.c1, flux, minlength=m.nCells)) / m.areaCell

    def curl(self, u):
        m = self.m
        circ = m.dcEdge * u
        return (np.bincount(self.v1, circ, minlength=m.nVertices)
                - np.bincount(self.v0, circ, minlength=m.nVertices)) \
            / m.areaTriangle

    def grad_t(self, psi):
        return (psi[self.v1] - psi[self.v0]) / self.m.dvEdge

    def rot(self, psi):
        return -self.grad_t(psi)

    def cell_to_vertex(self, h):
        m = self.m
        return (m.kiteAreasOnVertex * h[m.cellsOnVertex]).sum(1) / m.areaTriangle

    def vertex_to_cell(self, q):
        m = self.m
        w = m.kiteAreasOnVertex * q[:, None]
        return np.bincount(m.cellsOnVertex.ravel(), w.ravel(),
                           minlength=m.nCells) / m.areaCell

    def vertex_to_edge(self, q):
        return 0.5 * (q[self.v0] + q[self.v1])

    def cell_to_edge(self, h):
        return 0.5 * (h[self.c0] + h[self.c1])

    def kinetic_energy(self, u):
        m = self.m
        e = 0.25 * m.dcEdge * m.dvEdge * u * u
        return (np.bincount(self.c0, e, minlength=m.nCells)
                + np.bincount(self.c1, e, minlength=m.nCells)) / m.areaCell

    # --- TRiSK tangential reconstruction --------------------------------
    def _build_weights(self, sign):
        """weightsOnEdge (Thuburn et al. 2009, eq. 33; Ringler et al. 2010).

        For edge e on cell i, walk counter-clockwise round i from e. At each
        later edge e', R is the summed kite fraction (kite / areaCell) of the
        vertices passed so far, and

            W[e, e'] = sign * s(e,i) * s(e',i) * (1/2 - R) * dvEdge[e'] / dcEdge[e]

        with s = +1 where the edge normal points out of i.
        """
        m = self.m
        nc = m.nCells
        # kite fraction of cell i at its k-th vertex (between edges k, k+1)
        kfrac = np.zeros((nc, m.maxEdges))
        for k in range(3):
            cells = m.cellsOnVertex[:, k]
            # position of each vertex in its cell's vertex list
            pos = np.argmax(m.verticesOnCell[cells]
                            == np.arange(m.nVertices)[:, None], axis=1)
            kfrac[cells, pos] = m.kiteAreasOnVertex[:, k] / m.areaCell[cells]

        rows, cols, vals = [], [], []
        # a regional mesh (regional.py) marks the cells cut by the domain
        # edge as incomplete; they contribute no weights (their edges are
        # specified from the driving data)
        complete = getattr(m, "complete", None)
        for i in range(nc):
            if complete is not None and not complete[i]:
                continue
            n = int(m.nEdgesOnCell[i])
            eo = m.edgesOnCell[i, :n]
            so = m.edgeSignOnCell[i, :n]
            kf = kfrac[i, :n]
            for p in range(n):
                R = 0.0
                for k in range(1, n):
                    R += kf[(p + k - 1) % n]
                    q = (p + k) % n
                    rows.append(eo[p])
                    cols.append(eo[q])
                    vals.append(sign * so[p] * so[q] * (0.5 - R))
        rows = np.asarray(rows)
        cols = np.asarray(cols)
        vals = np.asarray(vals) * m.dvEdge[cols] / m.dcEdge[rows]
        # pack per edge (an edge has nEdgesOnCell-1 partners in each cell)
        order = np.argsort(rows, kind="stable")
        rows, cols, vals = rows[order], cols[order], vals[order]
        cnt = np.bincount(rows, minlength=m.nEdges)
        maxn = int(cnt.max())
        start = np.concatenate([[0], np.cumsum(cnt)[:-1]])
        slot = np.arange(len(rows)) - start[rows]
        self.nEdgesOnEdge = cnt
        self.edgesOnEdge = np.zeros((m.nEdges, maxn), dtype=np.int64)
        self.weightsOnEdge = np.zeros((m.nEdges, maxn))
        self.edgesOnEdge[rows, slot] = cols
        self.weightsOnEdge[rows, slot] = vals
        # COO copy for tests
        self._W = (rows, cols, vals)

    def perp(self, u):
        """Tangential velocity (along t_e = k x n_e) reconstructed from the
        normal velocities of the neighbouring edges."""
        return (self.weightsOnEdge * u[self.edgesOnEdge]).sum(axis=1)

    def perp_flux(self, u, q_edge):
        """Energy-conserving PV flux of Ringler et al. (2010), eq. 49:
        sum_e' W[e,e'] u_e' (q_e + q_e') / 2."""
        qe = q_edge[:, None]
        qp = q_edge[self.edgesOnEdge]
        return (self.weightsOnEdge * u[self.edgesOnEdge] * 0.5 * (qe + qp)).sum(1)
