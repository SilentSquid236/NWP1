"""
Regional cut of a spherical Voronoi mesh, its lateral edge zones, and
regional shallow water (stage V3b).

The limited-area method of MPAS (Skamarock et al. 2018): take the cells of a
global mesh that lie in the domain, number the cell layers in from the cut
(layer 1 touches the outside), set the outermost `n_spec` layers from the
driving data at every stage and relax the next `n_relax` layers toward it.

Kept: cells in the domain; edges between two kept cells; vertices whose
three cells are kept. Layer-1 cells are therefore missing some edges and
vertices ("incomplete"); every quantity computed with them is overwritten
by the specified zone. From layer 2 inward every stencil is whole, so the
model there is the global model, operator for operator (test V3b B1).

numpy only: the model needs nothing more than mesh.py and operators.py.
"""

import numpy as np

from mesh import lonlat
from operators import TRiSK
import swe


class RegionalMesh:
    def __init__(self, g, keep, n_spec=2, n_relax=5):
        keep = np.asarray(keep, bool)
        self.radius = g.radius
        self.n_spec, self.n_relax = int(n_spec), int(n_relax)
        cg = np.where(keep)[0]
        cmap = np.full(g.nCells, -1)
        cmap[cg] = np.arange(len(cg))
        ce = g.cellsOnEdge
        eg = np.where(keep[ce[:, 0]] & keep[ce[:, 1]])[0]
        emap = np.full(g.nEdges, -1)
        emap[eg] = np.arange(len(eg))
        vg = np.where(keep[g.cellsOnVertex].all(1))[0]
        vmap = np.full(g.nVertices, -1)
        vmap[vg] = np.arange(len(vg))
        self.globalCell, self.globalEdge, self.globalVertex = cg, eg, vg
        self.nCells, self.nEdges, self.nVertices = len(cg), len(eg), len(vg)

        # edges
        self.cellsOnEdge = cmap[ce[eg]]
        voe = g.verticesOnEdge[eg]
        self.verticesOnEdge = vmap[voe]                    # -1 where cut
        for a in ("dcEdge", "dvEdge", "xEdge", "normalEdge", "tangentEdge"):
            setattr(self, a, getattr(g, a)[eg])
        # vertices
        self.cellsOnVertex = cmap[g.cellsOnVertex[vg]]
        self.edgesOnVertex = emap[g.edgesOnVertex[vg]]
        self.edgeSignOnVertex = g.edgeSignOnVertex[vg]
        self.kiteAreasOnVertex = g.kiteAreasOnVertex[vg]
        self.areaTriangle = g.areaTriangle[vg]
        self.xVertex = g.xVertex[vg]
        # cells
        self.xCell = g.xCell[cg]
        self.areaCell = g.areaCell[cg]
        self.nEdgesOnCell = g.nEdgesOnCell[cg]
        self.maxEdges = g.maxEdges
        eoc, voc, coc = (g.edgesOnCell[cg], g.verticesOnCell[cg],
                         g.cellsOnCell[cg])
        valid = eoc >= 0
        self.edgesOnCell = np.where(valid, emap[np.where(valid, eoc, 0)], -1)
        self.verticesOnCell = np.where(valid, vmap[np.where(valid, voc, 0)], -1)
        self.cellsOnCell = np.where(valid, cmap[np.where(valid, coc, 0)], -1)
        self.edgeSignOnCell = g.edgeSignOnCell[cg]
        k = np.arange(self.maxEdges)[None, :] < self.nEdgesOnCell[:, None]
        self.complete = ((self.edgesOnCell >= 0) | ~k).all(1) & \
            ((self.verticesOnCell >= 0) | ~k).all(1)
        self.lonCell, self.latCell = lonlat(self.xCell)
        self.lonEdge, self.latEdge = lonlat(self.xEdge)
        self.lonVertex, self.latVertex = lonlat(self.xVertex)

        # cell layers, counted in from the cut (layer 1 has an outside neighbour)
        big = 10 ** 6
        layer = np.full(self.nCells, big)
        nb = self.cellsOnCell
        outside_nb = ((nb < 0) & k).any(1)
        layer[outside_nb] = 1
        for L in range(2, self.n_spec + self.n_relax + 2):
            nbl = np.where(nb >= 0, layer[np.where(nb >= 0, nb, 0)], big)
            new = (layer == big) & (nbl == L - 1).any(1)
            layer[new] = L
        self.cellLayer = layer
        self.edgeLayer = np.minimum(layer[self.cellsOnEdge[:, 0]],
                                    layer[self.cellsOnEdge[:, 1]])
        # an edge with a cut vertex is always specified
        cutv = (self.verticesOnEdge < 0).any(1)
        self.edgeLayer = np.where(cutv, 1, self.edgeLayer)

    def check(self):
        sp, rl = self.n_spec, self.n_relax
        return {
            "cells": self.nCells, "edges": self.nEdges,
            "vertices": self.nVertices,
            "incomplete_cells": int((~self.complete).sum()),
            "incomplete_beyond_layer1": int((~self.complete
                                             & (self.cellLayer > 1)).sum()),
            "spec_cells": int((self.cellLayer <= sp).sum()),
            "relax_cells": int(((self.cellLayer > sp)
                                & (self.cellLayer <= sp + rl)).sum()),
            "interior_cells": int((self.cellLayer > sp + rl).sum()),
        }


class RegionalTRiSK(TRiSK):
    """TRiSK on a regional mesh: the few operators that read a cut vertex
    are masked; values there only feed the specified zone."""

    def curl(self, u):
        m = self.m
        circ = m.dcEdge * u
        ok1, ok0 = self.v1 >= 0, self.v0 >= 0
        return (np.bincount(self.v1[ok1], circ[ok1], minlength=m.nVertices)
                - np.bincount(self.v0[ok0], circ[ok0], minlength=m.nVertices)) \
            / m.areaTriangle

    def grad_t(self, psi):
        ok = (self.v0 >= 0) & (self.v1 >= 0)
        p1 = psi[np.where(ok, self.v1, 0)]
        p0 = psi[np.where(ok, self.v0, 0)]
        return np.where(ok, (p1 - p0) / self.m.dvEdge, 0.0)

    def vertex_to_edge(self, q):
        a = q[np.where(self.v0 >= 0, self.v0, 0)]
        b = q[np.where(self.v1 >= 0, self.v1, 0)]
        a = np.where(self.v0 >= 0, a, b)
        b = np.where(self.v1 >= 0, b, a)
        return 0.5 * (a + b)


class RegionalShallowWater(swe.ShallowWaterSphere):
    """V2 shallow water with specified and relaxed edge zones.

    lbc(t) -> (h, u) on the regional mesh gives the driving data."""

    def __init__(self, mesh, op, lbc, relax_weights=(1.0, 0.8, 0.6, 0.4, 0.2),
                 relax_rate=None, **kw):
        """relax_rate (1/s) multiplies the weights; None means 1/(10 dt),
        the MPAS choice, which ties the rate to the time step."""
        super().__init__(mesh, op, **kw)
        self.relax_rate = relax_rate
        self.lbc = lbc
        sp, rl = mesh.n_spec, mesh.n_relax
        assert len(relax_weights) == rl
        w = np.zeros(sp + rl + 2)
        w[sp + 1:sp + rl + 1] = relax_weights
        self.wc = w[np.minimum(mesh.cellLayer, sp + rl + 1)]
        self.we = w[np.minimum(mesh.edgeLayer, sp + rl + 1)]
        self.spec_c = mesh.cellLayer <= sp
        self.spec_e = mesh.edgeLayer <= sp
        self.t = 0.0
        self.dt = None

    def _apply_spec(self, h, u, t):
        hb, ub = self.lbc(t)
        h = np.where(self.spec_c, hb, h)
        u = np.where(self.spec_e, ub, u)
        return h, u

    def _tend(self, h, u, t, dt):
        dh, du = self.tendencies(h, u)
        hb, ub = self.lbc(t)
        rate = self.relax_rate if self.relax_rate else 1.0 / (10.0 * dt)
        dh = dh + rate * self.wc * (hb - h)
        du = du + rate * self.we * (ub - u)
        return dh, du

    def step(self, h, u, dt):
        t = self.t
        dh, du = self._tend(h, u, t, dt)
        h1, u1 = self._apply_spec(h + dt / 3 * dh, u + dt / 3 * du, t + dt / 3)
        dh, du = self._tend(h1, u1, t + dt / 3, dt)
        h2, u2 = self._apply_spec(h + dt / 2 * dh, u + dt / 2 * du, t + dt / 2)
        dh, du = self._tend(h2, u2, t + dt / 2, dt)
        self.t = t + dt
        return self._apply_spec(h + dt * dh, u + dt * du, self.t)


def domain_mask(g, box=(37.0, -85.0, 47.5, -66.0)):
    lat, lon = np.degrees(g.latCell), np.degrees(g.lonCell)
    la1, lo1, la2, lo2 = box
    return (lat >= la1) & (lat <= la2) & (lon >= lo1) & (lon <= lo2)
