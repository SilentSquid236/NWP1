"""
V4d: the adiabatic tendency of the Voronoi sigma core in C.

CSigmaTendency(model, threads)(u, theta, pi) -> (du, dtheta, dpi), equal to
sigma_core.VoronoiSigma.tendencies (test_v4d.py checks it). It reads the
model's LayerOps tables, levels, terrain, Coriolis and diffusion
coefficients once; the kernel is vk_sigma_tend in voronoi_kernels.c, built
and cached by ckernels.load(). Use it through model.use_c(threads).

Predictions: v4d_predictions.txt (md5 56485615).
"""
import ctypes

import numpy as np

import ckernels

_D = ctypes.POINTER(ctypes.c_double)
_L = ctypes.POINTER(ctypes.c_int64)
_U8 = ctypes.POINTER(ctypes.c_uint8)


def _c(a, dtype):
    return np.ascontiguousarray(a, dtype=dtype)


class CSigmaTendency:
    def __init__(self, model, threads=None):
        self.lib = ckernels.load()
        from constants import RD, P0, KAPPA
        self.lib.vk_sigma_constants(ctypes.c_double(RD), ctypes.c_double(P0),
                                    ctypes.c_double(KAPPA))
        if threads:
            self.lib.vk_set_threads(int(threads))
        o, m, lev = model.ops, model.m, model.lev
        self.model = model
        nz, nc, ne, nv = lev.nz, o.nc, o.ne, o.nv
        self.dims = (nz, nc, ne, nv)
        self.maxE = o.eoc.shape[1]
        self.maxn = o.eoe.shape[1]
        i64, f8 = np.int64, np.float64
        self.t = dict(
            c0=_c(o.c0, i64), c1=_c(o.c1, i64), v0=_c(o.v0, i64), v1=_c(o.v1, i64),
            vmissing=_c(o.vmissing, np.uint8), eoc=_c(o.eoc, i64), div_w=_c(o.div_w, f8),
            ke_w=_c(o.ke_w, f8), eov=_c(o.eov, i64), curl_w=_c(o.curl_w, f8),
            cov=_c(o.cov, i64), c2v_w=_c(o.c2v_w, f8), eoe=_c(o.eoe, i64), w=_c(o.w, f8),
            dc=_c(m.dcEdge, f8), dv=_c(m.dvEdge, f8), area=_c(m.areaCell, f8))
        self.hyper = 1 if model.hyper_tau else 0
        z_e, z_c = np.zeros(ne), np.zeros(nc)
        self.coef = dict(nu_e=_c(model.nu_e if self.hyper else z_e, f8),
                         nu_c=_c(model.nu_c if self.hyper else z_c, f8))
        self.lv = dict(sigma=_c(lev.sigma, f8), sigma_half=_c(lev.sigma_half, f8),
                       ds=_c(lev.dsigma, f8))
        self.mode = {"tref": 0, "level_mean": 1}[model.theta_diffusion]
        W = {}
        for name, shape in (("pe", ne), ("F", (nz, ne)), ("divF", (nz, nc)),
                            ("sdot", (nz + 1, nc)), ("p", (nz, nc)), ("lnp", (nz, nc)),
                            ("T", (nz, nc)), ("phi", (nz, nc)), ("T0", nz), ("lnpbar", nz),
                            ("piv", nv), ("q", (nz, nv)), ("qe", (nz, ne)), ("K", (nz, nc)),
                            ("sdot_e", (nz + 1, ne)), ("Fth", (nz, ne)), ("wc1", (nz, nc)),
                            ("wc2", (nz, nc)), ("we1", (nz, ne)), ("we2", (nz, ne)),
                            ("wv1", (nz, nv))):
            W[name] = np.zeros(shape)
        self.W = W

    def __call__(self, u, theta, pi, mode=7):
        nz, nc, ne, nv = self.dims
        mdl = self.model
        u = _c(u, np.float64)
        theta = _c(theta, np.float64)
        pi = _c(pi, np.float64)
        fv = _c(mdl.fv, np.float64)
        phis = _c(mdl.phi_s, np.float64)
        du, dth, dpi = np.empty((nz, ne)), np.empty((nz, nc)), np.empty(nc)
        t, W = self.t, self.W
        D = lambda a: a.ctypes.data_as(_D)                       # noqa: E731
        L = lambda a: a.ctypes.data_as(_L)                       # noqa: E731
        self.lib.vk_sigma_tend(
            ctypes.c_int(nz), ctypes.c_int64(nc), ctypes.c_int64(ne), ctypes.c_int64(nv),
            ctypes.c_int(self.maxE), ctypes.c_int(self.maxn),
            L(t["c0"]), L(t["c1"]), L(t["v0"]), L(t["v1"]),
            t["vmissing"].ctypes.data_as(_U8), L(t["eoc"]), D(t["div_w"]), D(t["ke_w"]),
            L(t["eov"]), D(t["curl_w"]), L(t["cov"]), D(t["c2v_w"]), L(t["eoe"]), D(t["w"]),
            D(t["dc"]), D(t["dv"]), D(t["area"]), D(fv), D(phis),
            D(self.coef["nu_e"]), D(self.coef["nu_c"]),
            D(self.lv["sigma"]), D(self.lv["sigma_half"]), D(self.lv["ds"]),
            ctypes.c_double(mdl.lev.p_top), ctypes.c_int(self.hyper), ctypes.c_int(self.mode),
            ctypes.c_int(int(mode)),
            D(u), D(theta), D(pi), D(du), D(dth), D(dpi),
            *[D(W[k]) for k in ("pe", "F", "divF", "sdot", "p", "lnp", "T", "phi", "T0",
                                "lnpbar", "piv", "q", "qe", "K", "sdot_e", "Fth", "wc1",
                                "wc2", "we1", "we2", "wv1")])
        return du, dth, dpi

    # ---- V4f: one RK stage of split-explicit small steps --------------------
    def small(self, u, theta, pi, Su, St, Sp, nsub, dts, nu_small, spec_e, spec_c,
              lb0, lb1):
        """All nsub small steps of a stage (vk_sigma_small); returns new
        (u, theta, pi). lb0, lb1: lateral data (u, theta, pi) at the stage's
        start and end; spec_e, spec_c: the specified zone."""
        nz, nc, ne, nv = self.dims
        mdl = self.model
        t, W = self.t, self.W
        D = lambda a: a.ctypes.data_as(_D)                       # noqa: E731
        L = lambda a: a.ctypes.data_as(_L)                       # noqa: E731
        f8 = np.float64
        u = np.array(u, dtype=f8, order="C")
        th = np.array(theta, dtype=f8, order="C")
        pi_ = np.array(pi, dtype=f8, order="C")
        if not hasattr(self, "_sw"):
            self._sw = {k: np.zeros(s) for k, s in (
                ("psi", (nz, nc)), ("dvu", (nz, nc)), ("dpi", nc), ("dth", (nz, nc)))}
            self._phis = _c(mdl.phi_s, f8)
        sw = self._sw
        arr = [_c(a, f8) for a in (Su, St, Sp, lb0[0], lb0[1], lb0[2], lb1[0], lb1[1], lb1[2])]
        se = _c(spec_e, np.uint8)
        sc = _c(spec_c, np.uint8)
        nu = None if nu_small is None else _c(nu_small, f8)
        self.lib.vk_sigma_small(
            ctypes.c_int(nz), ctypes.c_int64(nc), ctypes.c_int64(ne), ctypes.c_int(self.maxE),
            ctypes.c_int(int(nsub)), ctypes.c_double(dts),
            L(t["c0"]), L(t["c1"]), L(t["eoc"]), D(t["div_w"]), D(t["dc"]), D(t["area"]),
            D(self._phis), (D(nu) if nu is not None else ctypes.cast(None, _D)),
            D(self.lv["sigma"]), D(self.lv["sigma_half"]), D(self.lv["ds"]),
            ctypes.c_double(mdl.lev.p_top),
            *[D(a) for a in arr[:3]], se.ctypes.data_as(_U8), sc.ctypes.data_as(_U8),
            *[D(a) for a in arr[3:]],
            D(u), D(th), D(pi_),
            D(W["pe"]), D(W["F"]), D(W["divF"]), D(W["sdot"]), D(W["p"]), D(W["lnp"]),
            D(W["T"]), D(W["phi"]), D(W["T0"]), D(sw["psi"]), D(W["Fth"]), D(sw["dvu"]),
            D(sw["dpi"]), D(sw["dth"]))
        return u, th, pi_
