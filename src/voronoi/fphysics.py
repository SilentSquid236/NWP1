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


_d = ctypes.c_double
STABILITY = {"cutoff": 1, "louis": 2}


def _drag_ri_crit():
    """surface_drag's own default ri_crit, read live (physics_tendencies
    does not pass one)."""
    import inspect
    from surface import surface_drag
    return inspect.signature(surface_drag).parameters["ri_crit"].default


class FColumnPhysics:
    """VoronoiSigmaPhysics' column physics in Fortran. tendencies() mirrors
    physics_tendencies(); drag() and mixing() mirror the production
    functions on (nz, nCells) arrays. Instance knobs (z0, theta_surface,
    land_surface, ri_crit, k_max, mixing_length, drag, mixing) are read from
    the model at every call, as the NumPy path does."""

    def __init__(self, model, threads=None):
        from land_surface import LOUIS_B, LOUIS_D, LOUIS_CM, LOUIS_CH
        self.model = model
        self.lib = fkernels.load()
        if threads:
            fkernels.set_threads(self.lib, threads)
        fkernels.set_constants(self.lib)
        self.lib.vkf_louis_constants(_d(LOUIS_B), _d(LOUIS_D), _d(LOUIS_CM), _d(LOUIS_CH))
        self.wind = FCellWinds(model.wind, threads)
        lev = model.lev
        self.nz = int(lev.nz)
        self.sigma, self.sigma_half = f64(lev.sigma), f64(lev.sigma_half)
        self.p_top = float(lev.p_top)
        self.nc = self.wind.nc
        self.drag_ri_crit = _drag_ri_crit()

    def _cells(self, a):
        return f64(np.broadcast_to(np.asarray(a, dtype=np.float64), (1, self.nc)).reshape(self.nc))

    def _drag_into(self, due, dvn, ue, vn, theta, pi, z0, theta_s, stability):
        has_ts = theta_s is not None
        ts = self._cells(theta_s) if has_ts else np.zeros(self.nc)
        self.lib.vkf_drag(_i(self.nz), _l(self.nc), ptr(self.sigma), ptr(self.sigma_half),
                          _d(self.p_top), _i(STABILITY[stability] if has_ts else 0),
                          _i(int(has_ts)), ptr(self._cells(z0)), ptr(ts),
                          _d(self.drag_ri_crit), ptr(f64(ue)), ptr(f64(vn)), ptr(f64(theta)),
                          ptr(f64(pi)), ptr(due), ptr(dvn))

    def _mix_into(self, due, dvn, dth, ue, vn, theta, pi):
        m = self.model
        self.lib.vkf_mixing(_i(self.nz), _l(self.nc), ptr(self.sigma), ptr(self.sigma_half),
                            _d(self.p_top), _d(m.ri_crit), _d(m.k_max), _d(m.mixing_length),
                            ptr(f64(ue)), ptr(f64(vn)), ptr(f64(theta)), ptr(f64(pi)),
                            ptr(due), ptr(dvn), ptr(dth))

    def drag(self, ue, vn, theta, pi, z0, theta_s, stability):
        """surface_drag(...) -> (du, dv), each (nz, nCells)."""
        due, dvn = np.zeros((self.nz, self.nc)), np.zeros((self.nz, self.nc))
        self._drag_into(due, dvn, ue, vn, theta, pi, z0, theta_s, stability)
        return due, dvn

    def mixing(self, ue, vn, theta, pi):
        """vertical_mixing(...) with the model's ri_crit, k_max and
        mixing_length -> (du, dv, dtheta)."""
        z = [np.zeros((self.nz, self.nc)) for _ in range(3)]
        self._mix_into(*z, ue, vn, theta, pi)
        return tuple(z)

    def tendencies(self, u, theta, pi):
        """physics_tendencies(u, theta, pi) -> (due, dvn, dth, ue, vn)."""
        m = self.model
        ue, vn = self.wind.reconstruct(u)
        due, dvn, dth = (np.zeros((self.nz, self.nc)) for _ in range(3))
        theta, pi = f64(theta), f64(pi)
        if m.drag:
            self._drag_into(due, dvn, ue, vn, theta, pi, m.z0, m.theta_surface,
                            "louis" if m.land_surface is not None else "cutoff")
        if m.mixing:
            self._mix_into(due, dvn, dth, ue, vn, theta, pi)
        return due, dvn, dth, ue, vn

    # ---- land surface and convective adjustment (H3) ------------------------
    def land_surface(self, dt, t_mid):
        """VoronoiSigmaPhysics.step_land_surface(dt, t_mid): the lowest
        layer heated or cooled, the ground temperature stepped in the
        production ForceRestoreSurface's own arrays, theta_surface set. The
        solar geometry (ls.sw_down) stays in Python; ls.last is not filled."""
        import math
        from land_surface import SIGMA_SB, EPS_G, U_MIN, TAU_D
        m, ls = self.model, self.model.land_surface
        self.lib.vkf_land_constants(_d(SIGMA_SB), _d(EPS_G), _d(U_MIN))
        ue, vn = self.wind.reconstruct(m.u[-1:])
        sw = self._cells(ls.sw_down(t_mid + 0.5 * dt))
        theta = f64(m.theta)
        tg = self._cells(ls.Tg).copy()
        thg = np.empty(self.nc)
        self.lib.vkf_land_surface(
            _i(self.nz), _l(self.nc), ptr(self.sigma), ptr(self.sigma_half),
            ptr(f64(m.lev.dsigma)), _d(self.p_top), ptr(fkernels.u8(self._cells(ls.land))),
            ptr(self._cells(ls.z0)), _d(ls.C_G), _d(ls.albedo), _d(ls.ef), _d(ls.eps_a),
            _i(int(ls.long_tail)), _d(2.0 * math.pi / TAU_D), ptr(sw), ptr(f64(ue[0])),
            ptr(f64(vn[0])), ptr(f64(m.pi)), _d(dt), ptr(theta), ptr(tg),
            ptr(self._cells(ls.T2)), ptr(thg))
        m.theta = theta
        ls.Tg = tg.reshape(1, -1)
        m.theta_surface = thg.reshape(1, -1)

    def pav(self, theta, ue, vn, pi, tol=1e-10):
        """dry_convective_adjustment_pav(..., mix_momentum=True) ->
        (theta, ue, vn) as new arrays; the inputs are not modified."""
        th, u, v = (np.array(a, dtype=np.float64, order="C") for a in (theta, ue, vn))
        self.lib.vkf_pav(_i(self.nz), _l(self.nc), ptr(f64(self.model.lev.dsigma)), _d(tol),
                         ptr(f64(pi)), ptr(th), ptr(u), ptr(v))
        return th, u, v

    def adjust(self, dt=None, t_mid=None):
        """VoronoiSigmaPhysics.adjust: land surface first, then PAV with
        momentum mixed at cells; the change in cell winds goes back to edges."""
        m = self.model
        if m.land_surface is not None and dt is not None:
            self.land_surface(dt, t_mid)
        if not m.convection:
            return
        ue, vn = self.wind.reconstruct(m.u)
        th, a, b = self.pav(m.theta, ue, vn, m.pi)
        m.theta = th
        m.u = m.u + self.wind.project(a - ue, b - vn)

    # ---- whole-array terms of the split step (H4) ----------------------------
    @staticmethod
    def _shape2(a):
        a = f64(a)
        return a, (1 if a.ndim == 1 else a.shape[0]), a.shape[-1]

    def relax(self, a, x, xb, w, rate):
        """a + rate * w * (xb - x); w per edge or cell, arrays (nz, n) or (n,)."""
        a, nz, n = self._shape2(a)
        out = np.empty_like(a)
        self.lib.vkf_relax(_l(n), _i(nz), _d(rate), ptr(f64(w)), ptr(a), ptr(f64(x)),
                           ptr(f64(xb)), ptr(out))
        return out

    def spec(self, x, xb, mask):
        """np.where(mask, xb, x) for a mask per edge or cell."""
        x, nz, n = self._shape2(x)
        out = np.empty_like(x)
        self.lib.vkf_spec(_l(n), _i(nz), ptr(self._mask(mask)), ptr(x),
                          ptr(f64(xb)), ptr(out))
        return out

    def sponge(self, a, x, xref, s):
        """a - s * (x - xref) with s one value per level."""
        a, nz, n = self._shape2(a)
        out = np.empty_like(a)
        self.lib.vkf_sponge(_l(n), _i(nz), ptr(f64(np.reshape(s, -1))), ptr(a), ptr(f64(x)),
                            ptr(f64(xref)), ptr(out))
        return out

    def _mask(self, mask):
        cache = self.__dict__.setdefault("_masks", {})
        key = id(mask)
        if key not in cache or cache[key][0] is not mask:
            cache[key] = (mask, fkernels.u8(mask))
        return cache[key][1]
