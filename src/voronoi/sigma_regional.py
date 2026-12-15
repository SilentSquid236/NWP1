"""
Stage V4b: column physics, sponge, divergence damping and lateral edge zones
for the Voronoi sigma core (sigma_core.VoronoiSigma, stage V4a).

Predictions and design: v4b_predictions.txt (md5 829ca50c), written first.

Winds at cells. The core carries only the normal wind on edges. The column
physics needs a wind vector per column, so each cell gets (east, north) by a
least-squares fit to the normal winds of its own edges, in the cell's
tangent plane. Momentum tendencies computed at cells go back to an edge as
the mean of its two cells' vectors dotted with the edge normal (the MPAS
coupling of physics to the dynamics).

Column physics = the production functions from src/dynamics, called
unchanged on (nz, 1, nCells) arrays:
  turbulence.vertical_mixing   inside every RK stage (Richardson K)
  surface.surface_drag         inside every RK stage (z0, "cutoff")
  convection.dry_convective_adjustment_pav   after the step (momentum mixed)
Sponge: production profile on the top levels, u relaxed to a frozen
reference (the state at the first step). Divergence damping: du = nu
grad(div u), nu = C dcEdge^2 / dt (production C, local spacing).

Edge zones (RegionalVoronoiSigma): 2 specified + 5 relaxed cell layers, as
regional.RegionalShallowWater does for shallow water, for u, theta and pi.

numpy only.
"""
import numpy as np

from sigma_core import VoronoiSigma, _lonlat
from turbulence import vertical_mixing, RI_CRIT, K_MAX, MIXING_LENGTH
from surface import surface_drag
from convection import dry_convective_adjustment_pav


def east_north(x):
    lon, lat = _lonlat(x)
    e = np.stack([-np.sin(lon), np.cos(lon), np.zeros_like(lon)], 1)
    n = np.stack([-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon),
                  np.cos(lat)], 1)
    return e, n


class CellWinds:
    """Least-squares cell winds from edge normal winds, and the projection of
    cell vectors back to edges."""

    def __init__(self, mesh):
        m = mesh
        self.ne = m.nEdges
        e, n = east_north(m.xCell)
        self.e_c, self.n_c = e, n
        eoc = m.edgesOnCell
        k = np.arange(eoc.shape[1])[None, :] < m.nEdgesOnCell[:, None]
        valid = (eoc >= 0) & k
        self.eoc = np.where(valid, eoc, self.ne)               # pad -> dummy edge
        nrm = np.concatenate([m.normalEdge, np.zeros((1, 3))])[self.eoc]   # (nc, me, 3)
        a1 = np.einsum("cmk,ck->cm", nrm, e) * valid           # n_e . east_c
        a2 = np.einsum("cmk,ck->cm", nrm, n) * valid
        M11, M12, M22 = (a1 * a1).sum(1), (a1 * a2).sum(1), (a2 * a2).sum(1)
        det = M11 * M22 - M12 ** 2
        ok = det > 1e-8 * np.maximum(M11 * M22, 1e-300)
        det = np.where(ok, det, 1.0)
        # (east, north) = Minv @ [sum a1 u, sum a2 u]
        self.w_e = np.where(ok[:, None], (M22[:, None] * a1 - M12[:, None] * a2) / det[:, None], 0)
        self.w_n = np.where(ok[:, None], (M11[:, None] * a2 - M12[:, None] * a1) / det[:, None], 0)
        self.ok = ok
        # projection: edge <- mean over its two cells of (east, north) . n_e
        c0, c1 = m.cellsOnEdge[:, 0], m.cellsOnEdge[:, 1]
        self.c0, self.c1 = c0, c1
        ne_ = m.normalEdge
        self.pe0 = np.sum(e[c0] * ne_, 1)
        self.pn0 = np.sum(n[c0] * ne_, 1)
        self.pe1 = np.sum(e[c1] * ne_, 1)
        self.pn1 = np.sum(n[c1] * ne_, 1)

    def reconstruct(self, u):
        """u (nz, nEdges) -> (east, north), each (nz, nCells)."""
        up = np.concatenate([u, np.zeros(u.shape[:-1] + (1,))], axis=-1)[..., self.eoc]
        return np.sum(up * self.w_e, -1), np.sum(up * self.w_n, -1)

    def project(self, ve, vn):
        """cell vectors (east, north), each (nz, nCells) -> normal component
        at edges, (nz, nEdges)."""
        return 0.5 * (ve[..., self.c0] * self.pe0 + vn[..., self.c0] * self.pn0
                      + ve[..., self.c1] * self.pe1 + vn[..., self.c1] * self.pn1)


def sponge_profile(nz, levels=5, rate=1.0 / 900.0):
    """primitive_sigma's sponge weights (cosine, top `levels`)."""
    s = np.zeros(nz)
    for k in range(levels):
        frac = (levels - k) / levels
        s[k] = rate * 0.5 * (1 - np.cos(np.pi * frac))
    return s


class VoronoiSigmaPhysics(VoronoiSigma):
    """V4a core + production column physics, sponge, divergence damping."""

    def __init__(self, mesh, levels=None, phi_s=None, op=None, *, dt,
                 mixing=True, drag=True, z0=0.1, convection=True,
                 sponge_levels=5, sponge_rate=1.0 / 900.0, div_damp=0.0064,
                 ri_crit=None, k_max=None, mixing_length=None, hyper_nu="stencil", **kw):
        super().__init__(mesh, levels, phi_s, op=op, hyper_nu=hyper_nu, **kw)
        self.dt = float(dt)
        self.wind = CellWinds(mesh)
        self.mixing, self.drag, self.convection = mixing, drag, convection
        # z0: scalar or a (1, nCells) map. land_surface: a production
        # land_surface.ForceRestoreSurface on (1, nCells) arrays, or None;
        # with it the drag uses Louis stability and theta_surface, as
        # PrimitiveSigma does (V4c).
        self.z0 = z0
        self.land_surface = None
        self.theta_surface = None
        self.ri_crit = RI_CRIT if ri_crit is None else ri_crit
        self.k_max = K_MAX if k_max is None else k_max
        self.mixing_length = MIXING_LENGTH if mixing_length is None else mixing_length
        self.sponge = sponge_profile(self.lev.nz, sponge_levels, sponge_rate)[:, None]
        self.sponge_on = sponge_levels > 0
        self.u_ref = None
        self.nu_dd = div_damp * mesh.dcEdge ** 2 / self.dt if div_damp else None

    # columns as production wants them: (nz, 1, nCells), pi (1, nCells)
    @staticmethod
    def _col(a):
        return a[:, None, :]

    # ---- V4h: Fortran (fphysics.py, fortran/); NumPy stays the reference ----
    FORTRAN_PARTS = frozenset({"physics", "tendency", "small"})

    def use_fortran(self, threads=None, parts=("physics",)):
        """Run the given parts in Fortran: "physics" = cell winds, column
        physics, land surface, PAV, sponge, lateral relaxation and the
        specified-zone reset (stage V4h, v4h_predictions.txt); "tendency"
        and "small" (together) = the adiabatic tendency and the fused small
        steps in place of the C kernels (stage V4i, v4i_predictions.txt)."""
        parts = set(parts)
        bad = parts - self.FORTRAN_PARTS
        if bad:
            raise ValueError(f"unknown Fortran parts {sorted(bad)}; known {sorted(self.FORTRAN_PARTS)}")
        import fphysics
        if "physics" in parts:
            self._fp = fphysics.FColumnPhysics(self, threads)
        if parts & {"tendency", "small"}:
            # V4i: the Fortran tendency object takes the C one's place;
            # it serves both the tendency calls and the fused small steps
            if parts & {"tendency", "small"} != {"tendency", "small"}:
                raise ValueError('"tendency" and "small" go together (one object serves both)')
            import fsigma
            self._ck = fsigma.FSigmaTendency(self, threads)
        self._fparts = parts
        return self

    def _f(self):
        return getattr(self, "_fp", None)

    def _project(self, ve, vn):
        fp = self._f()
        return (fp.wind if fp is not None else self.wind).project(ve, vn)

    def _sponge(self, du, u):
        fp = self._f()
        if fp is not None:
            return fp.sponge(du, u, self.u_ref, self.sponge)
        return du - self.sponge * (u - self.u_ref)

    def physics_tendencies(self, u, theta, pi):
        """Cell (east, north) momentum tendencies and theta tendency from
        drag and mixing; returned at cells. Also returns the cell winds."""
        if self._f() is not None:
            return self._fp.tendencies(u, theta, pi)
        ue, vn = self.wind.reconstruct(u)
        due = np.zeros_like(ue)
        dvn = np.zeros_like(vn)
        dth = np.zeros_like(theta)
        th3, pi2 = self._col(theta), pi[None, :]
        if self.drag:
            ls = self.land_surface is not None
            a, b, _ = surface_drag(self._col(ue), self._col(vn), th3, pi2, self.lev,
                                   z0=self.z0, theta_s=self.theta_surface,
                                   stability="louis" if ls else "cutoff")
            due += a[:, 0, :]
            dvn += b[:, 0, :]
        if self.mixing:
            a, b, c, _ = vertical_mixing(self._col(ue), self._col(vn), th3, pi2, self.lev,
                                         ri_crit=self.ri_crit, k_max=self.k_max,
                                         mixing_length=self.mixing_length)
            due += a[:, 0, :]
            dvn += b[:, 0, :]
            dth += c[:, 0, :]
        return due, dvn, dth, ue, vn

    def tendencies(self, u, theta, pi):
        du, dth, dpi = super().tendencies(u, theta, pi)
        if self.drag or self.mixing:
            due, dvn, dthp, _, _ = self.physics_tendencies(u, theta, pi)
            du = du + self._project(due, dvn)
            dth = dth + dthp
        if self.nu_dd is not None:
            o = self.ops
            du = du + self.nu_dd * o.grad(o.div(u))
        if self.sponge_on and self.u_ref is not None:
            du = self._sponge(du, u)
        return du, dth, dpi

    def step_land_surface(self, dt, t_mid):
        """Production land surface on the cell columns (PrimitiveSigma.
        _step_land_surface): ground temperature forward, lowest layer heated
        or cooled, theta_surface for the drag."""
        if self._f() is not None:
            return self._fp.land_surface(dt, t_mid)
        from surface import lowest_level_height
        lev = self.lev
        p1 = lev.p_top + lev.sigma[-1] * self.pi
        dp1 = lev.dsigma[-1] * self.pi
        ps = lev.p_top + self.pi
        z1 = lowest_level_height(self._col(self.theta), self.pi[None, :], lev)[0]
        ue, vn = self.wind.reconstruct(self.u[-1:])
        rate, theta_g = self.land_surface.step(
            t_mid, dt, ue[0][None, :], vn[0][None, :], self.theta[-1][None, :],
            ps[None, :], p1[None, :], dp1[None, :], z1[None, :] if z1.ndim == 1 else z1)
        self.theta[-1] = self.theta[-1] + dt * np.asarray(rate).reshape(-1)
        self.theta_surface = np.asarray(theta_g).reshape(1, -1)

    def adjust(self, dt=None, t_mid=None):
        """After the step, as PrimitiveSigma: land surface first, then the
        dry convective adjustment (production PAV), momentum mixed at cells;
        the change in the cell winds goes back to edges."""
        if self._f() is not None:
            return self._fp.adjust(dt, t_mid)
        if self.land_surface is not None and dt is not None:
            self.step_land_surface(dt, t_mid)
        if not self.convection:
            return
        ue, vn = self.wind.reconstruct(self.u)
        th, a, b, _ = dry_convective_adjustment_pav(
            self._col(self.theta), self._col(ue), self._col(vn), self.pi[None, :],
            self.lev, mix_momentum=True)
        self.theta = th[:, 0, :]
        self.u = self.u + self.wind.project(a[:, 0, :] - ue, b[:, 0, :] - vn)

    def step(self, dt=None):
        dt = self.dt if dt is None else dt
        if self.sponge_on and self.u_ref is None:
            self.u_ref = self.u.copy()
        super().step(dt)
        self.adjust(dt, self.time - 0.5 * dt)


class RegionalVoronoiSigma(VoronoiSigmaPhysics):
    """V4b on a regional cut (regional.RegionalMesh): 2 specified + 5 relaxed
    cell layers for u, theta and pi. lbc(t) -> (u, theta, pi) on the regional
    mesh gives the driving data."""

    def __init__(self, mesh, levels=None, phi_s=None, op=None, *, lbc,
                 relax_weights=(1.0, 0.8, 0.6, 0.4, 0.2), **kw):
        super().__init__(mesh, levels, phi_s, op=op, **kw)
        self.lbc = lbc
        sp, rl = mesh.n_spec, mesh.n_relax
        assert len(relax_weights) == rl
        w = np.zeros(sp + rl + 2)
        w[sp + 1:sp + rl + 1] = relax_weights
        self.wc = w[np.minimum(mesh.cellLayer, sp + rl + 1)]
        self.we = w[np.minimum(mesh.edgeLayer, sp + rl + 1)]
        self.spec_c = mesh.cellLayer <= sp
        self.spec_e = mesh.edgeLayer <= sp
        self.rate = 1.0 / (10.0 * self.dt)          # MPAS: ties the rate to dt

    def tendencies(self, u, theta, pi):
        du, dth, dpi = super().tendencies(u, theta, pi)
        return self._relax(du, dth, dpi, u, theta, pi, *self.lbc(self.time))

    def _relax(self, du, dth, dpi, u, theta, pi, ub, tb, pb):
        fp = self._f()
        if fp is not None:
            return (fp.relax(du, u, ub, self.we, self.rate), fp.relax(dth, theta, tb, self.wc, self.rate),
                    fp.relax(dpi, pi, pb, self.wc, self.rate))
        du = du + self.rate * self.we * (ub - u)
        dth = dth + self.rate * self.wc * (tb - theta)
        dpi = dpi + self.rate * self.wc * (pb - pi)
        return du, dth, dpi

    def _spec(self, u, theta, pi, t):
        ub, tb, pb = self.lbc(t)
        fp = self._f()
        if fp is not None:
            return (fp.spec(u, ub, self.spec_e), fp.spec(theta, tb, self.spec_c),
                    fp.spec(pi, pb, self.spec_c))
        return (np.where(self.spec_e, ub, u), np.where(self.spec_c, tb, theta),
                np.where(self.spec_c, pb, pi))

    def step(self, dt=None):
        dt = self.dt if dt is None else dt
        if self.sponge_on and self.u_ref is None:
            self.u_ref = self.u.copy()
        u0, t0, p0, t = self.u, self.theta, self.pi, self.time
        du, dt_, dp = self.tendencies(u0, t0, p0)
        u1, t1, p1 = self._spec(u0 + dt / 3 * du, t0 + dt / 3 * dt_, p0 + dt / 3 * dp, t + dt / 3)
        self.time = t + dt / 3
        du, dt_, dp = self.tendencies(u1, t1, p1)
        u2, t2, p2 = self._spec(u0 + dt / 2 * du, t0 + dt / 2 * dt_, p0 + dt / 2 * dp, t + dt / 2)
        self.time = t + dt / 2
        du, dt_, dp = self.tendencies(u2, t2, p2)
        self.time = t + dt
        self.u, self.theta, self.pi = self._spec(u0 + dt * du, t0 + dt * dt_, p0 + dt * dp, self.time)
        self.adjust(dt, t + 0.5 * dt)
        self.u, self.theta, self.pi = self._spec(self.u, self.theta, self.pi, self.time)


class SplitRegionalVoronoiSigma(RegionalVoronoiSigma):
    """
    V4e: split-explicit time stepping (Wicker and Skamarock 2002, as MPAS;
    v4e_predictions.txt, md5 14a2a2b6).

    dt is the large step; ns small steps of dt / ns integrate the fast terms
    (pressure-gradient force; mass continuity and the theta flux). Each RK3
    stage (dt/3, dt/2, dt) evaluates the slow tendency once at the stage
    state -- the adiabatic SLOW part, column physics, sponge and lateral
    relaxation -- then runs ns/3, ns/2, ns forward-backward small steps from
    the state at the start of the step: u with the PGF of the current mass
    field, then pi and theta with the new u. Divergence damping acts in the
    small step (nu = C dc^2 / dt_small). Specified edge zones are reset after
    every small step. ns must be a multiple of 6.
    """

    def __init__(self, mesh, levels=None, phi_s=None, op=None, *, ns=6, **kw):
        div_damp = kw.pop("div_damp", 0.0064)
        super().__init__(mesh, levels, phi_s, op=op, div_damp=0.0, **kw)
        if ns % 6:
            raise ValueError("ns must be a multiple of 6")
        self.ns = int(ns)
        self.dt_small = self.dt / self.ns
        self.nu_small = div_damp * mesh.dcEdge ** 2 / self.dt_small if div_damp else None

    def slow_tendencies(self, u, theta, pi):
        du, dth, dpi = VoronoiSigma.tendencies(self, u, theta, pi, self.SLOW)
        if self.drag or self.mixing:
            due, dvn, dthp, _, _ = self.physics_tendencies(u, theta, pi)
            du = du + self._project(due, dvn)
            dth = dth + dthp
        if self.sponge_on and self.u_ref is not None:
            du = self._sponge(du, u)
        return self._relax(du, dth, dpi, u, theta, pi, *self.lbc(self.time))

    def step(self, dt=None):
        dt = self.dt
        if self.sponge_on and self.u_ref is None:
            self.u_ref = self.u.copy()
        u0, t0, p0, tstart = self.u, self.theta, self.pi, self.time
        us, ts, ps = u0, t0, p0                               # stage state
        dts = self.dt_small
        o = self.ops
        for nsub in (self.ns // 3, self.ns // 2, self.ns):
            self.time = tstart + (0.0 if nsub == self.ns // 3 else
                                  dt / 3 if nsub == self.ns // 2 else dt / 2)
            Su, St, Sp = self.slow_tendencies(us, ts, ps)
            ck = getattr(self, "_ck", None)
            if ck is not None and getattr(self, "fused", True):
                # V4f: the stage's small steps in one C call
                us, ts, ps = ck.small(u0, t0, p0, Su, St, Sp, nsub, dts, self.nu_small,
                                      self.spec_e, self.spec_c, self.lbc(tstart),
                                      self.lbc(tstart + nsub * dts))
                continue
            u, th, pi = u0, t0, p0
            for j in range(nsub):
                du = VoronoiSigma.tendencies(self, u, th, pi, self.PGF)[0]
                if self.nu_small is not None:
                    du = du + self.nu_small * o.grad(o.div(u))
                u = u + dts * (Su + du)
                _, dth, dpi = VoronoiSigma.tendencies(self, u, th, pi, self.MASS)
                th = th + dts * (St + dth)
                pi = pi + dts * (Sp + dpi)
                u, th, pi = self._spec(u, th, pi, tstart + (j + 1) * dts)
            us, ts, ps = u, th, pi
        self.u, self.theta, self.pi = us, ts, ps
        self.time = tstart + dt
        self.adjust(dt, tstart + 0.5 * dt)
        self.u, self.theta, self.pi = self._spec(self.u, self.theta, self.pi, self.time)
