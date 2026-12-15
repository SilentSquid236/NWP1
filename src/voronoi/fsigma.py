"""
Stage V4i: the adiabatic tendency (and, Task 7, the fused small steps) of the
Voronoi sigma core in Fortran (fortran/vk_tend.f90, fortran/vk_small.f90).

FSigmaTendency(model, threads) has the constructor and the calls of
csigma.CSigmaTendency -- __call__(u, theta, pi, mode) -> (du, dtheta, dpi)
and small(...) -- so model.use_fortran(threads, parts=(..., "tendency",
"small")) swaps it in for the C object. The C stays the reference
(test_v4i.py).

Predictions: v4i_predictions.txt (md5 93ca5089).
"""
import ctypes

import numpy as np

import fkernels
from fkernels import f64, ptr

_i, _l, _d = ctypes.c_int, ctypes.c_int64, ctypes.c_double


def _one(a, n=None):
    """0-based table -> 1-based int64; entries >= n (the C's padding) -> 0."""
    a = np.asarray(a, dtype=np.int64)
    if n is not None:
        a = np.where(a >= n, -1, a)
    return np.ascontiguousarray(np.where(a < 0, 0, a + 1), dtype=np.int64)


class FSigmaTendency:
    def __init__(self, model, threads=None):
        self.lib = fkernels.load()
        fkernels.set_constants(self.lib)
        self.threads = threads
        if threads:
            fkernels.set_threads(self.lib, threads)
        o, m, lev = model.ops, model.m, model.lev
        self.model = model
        nz, nc, ne, nv = lev.nz, o.nc, o.ne, o.nv
        self.dims = (nz, nc, ne, nv)
        self.maxE = o.eoc.shape[1]
        self.maxn = o.eoe.shape[1]
        self.t = dict(
            c0=_one(o.c0), c1=_one(o.c1), v0=_one(o.v0, nv), v1=_one(o.v1, nv),
            vmissing=fkernels.u8(o.vmissing), eoc=_one(o.eoc, ne), div_w=f64(o.div_w),
            ke_w=f64(o.ke_w), eov=_one(o.eov), curl_w=f64(o.curl_w), cov=_one(o.cov),
            c2v_w=f64(o.c2v_w), eoe=_one(o.eoe), w=f64(o.w),
            dc=f64(m.dcEdge), dv=f64(m.dvEdge), area=f64(m.areaCell))
        self.hyper = 1 if model.hyper_tau else 0
        self.coef = dict(nu_e=f64(model.nu_e if self.hyper else np.zeros(ne)),
                         nu_c=f64(model.nu_c if self.hyper else np.zeros(nc)))
        self.lv = dict(sigma=f64(lev.sigma), sigma_half=f64(lev.sigma_half), ds=f64(lev.dsigma))
        self.mode = {"tref": 0, "level_mean": 1}[model.theta_diffusion]
        self.W = {name: np.zeros(shape) for name, shape in (
            ("pe", ne), ("F", (nz, ne)), ("divF", (nz, nc)), ("sdot", (nz + 1, nc)),
            ("p", (nz, nc)), ("lnp", (nz, nc)), ("T", (nz, nc)), ("phi", (nz, nc)),
            ("T0", nz), ("lnpbar", nz), ("piv", nv), ("q", (nz, nv)), ("qe", (nz, ne)),
            ("K", (nz, nc)), ("sdot_e", (nz + 1, ne)), ("Fth", (nz, ne)), ("wc1", (nz, nc)),
            ("wc2", (nz, nc)), ("we1", (nz, ne)), ("we2", (nz, ne)), ("wv1", (nz, nv)))}

    def _threads(self):
        if self.threads:
            fkernels.set_threads(self.lib, self.threads)

    def __call__(self, u, theta, pi, mode=7):
        nz, nc, ne, nv = self.dims
        mdl = self.model
        self._threads()
        u, theta, pi = f64(u), f64(theta), f64(pi)
        du, dth, dpi = np.empty((nz, ne)), np.empty((nz, nc)), np.empty(nc)
        t, W = self.t, self.W
        self.lib.vkf_sigma_tend(
            _i(nz), _l(nc), _l(ne), _l(nv), _i(self.maxE), _i(self.maxn),
            *[ptr(t[k]) for k in ("c0", "c1", "v0", "v1", "vmissing", "eoc", "div_w", "ke_w",
                                  "eov", "curl_w", "cov", "c2v_w", "eoe", "w", "dc", "dv",
                                  "area")],
            ptr(f64(mdl.fv)), ptr(f64(mdl.phi_s)), ptr(self.coef["nu_e"]), ptr(self.coef["nu_c"]),
            ptr(self.lv["sigma"]), ptr(self.lv["sigma_half"]), ptr(self.lv["ds"]),
            _d(mdl.lev.p_top), _i(self.hyper), _i(self.mode), _i(int(mode)),
            ptr(u), ptr(theta), ptr(pi), ptr(du), ptr(dth), ptr(dpi),
            *[ptr(W[k]) for k in ("pe", "F", "divF", "sdot", "p", "lnp", "T", "phi", "T0",
                                  "lnpbar", "piv", "q", "qe", "K", "sdot_e", "Fth", "wc1",
                                  "wc2", "we1", "we2", "wv1")])
        return du, dth, dpi
