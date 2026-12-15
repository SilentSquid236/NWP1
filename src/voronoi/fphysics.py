"""
Stage V4h: the column physics, cell winds and lateral relaxation of the
split-explicit Voronoi core in Fortran (fortran/vk_winds.f90,
fortran/vk_physics.f90), called through fkernels. Each class mirrors the
NumPy object it replaces and is tested against it (test_v4h.py).

Predictions: v4h_predictions.txt (md5 2b1a4160).
"""
import ctypes

import numpy as np

import fkernels
from fkernels import f64, idx1, ptr

_i, _l = ctypes.c_int, ctypes.c_int64


class FCellWinds:
    """sigma_regional.CellWinds in Fortran: reconstruct(u) -> (ue, vn) and
    project(ve, vn) -> u, same shapes as the NumPy object."""

    def __init__(self, cellwinds, threads=None):
        cw = cellwinds
        self.lib = fkernels.load()
        if threads:
            fkernels.set_threads(self.lib, threads)
        self.ne = int(cw.ne)
        self.nc = int(cw.eoc.shape[0])
        self.me = int(cw.eoc.shape[1])
        # NumPy pads with the dummy edge index ne; Fortran pads with 0
        eoc = np.where(cw.eoc >= cw.ne, -1, cw.eoc)
        self.eoc = idx1(eoc)
        self.w_e, self.w_n = f64(cw.w_e), f64(cw.w_n)
        self.c0, self.c1 = idx1(cw.c0), idx1(cw.c1)
        self.pe0, self.pn0 = f64(cw.pe0), f64(cw.pn0)
        self.pe1, self.pn1 = f64(cw.pe1), f64(cw.pn1)

    def reconstruct(self, u):
        u = f64(u)
        nz = u.shape[0]
        ue, vn = np.empty((nz, self.nc)), np.empty((nz, self.nc))
        self.lib.vkf_reconstruct(_i(nz), _l(self.nc), _l(self.ne), _i(self.me),
                                 ptr(self.eoc), ptr(self.w_e), ptr(self.w_n),
                                 ptr(u), ptr(ue), ptr(vn))
        return ue, vn

    def project(self, ve, vn):
        ve, vn = f64(ve), f64(vn)
        nz = ve.shape[0]
        u = np.empty((nz, self.ne))
        self.lib.vkf_project(_i(nz), _l(self.nc), _l(self.ne), ptr(self.c0), ptr(self.c1),
                             ptr(self.pe0), ptr(self.pn0), ptr(self.pe1), ptr(self.pn1),
                             ptr(ve), ptr(vn), ptr(u))
        return u
