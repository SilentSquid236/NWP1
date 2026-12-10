"""
Dry hydrostatic primitive equations on sigma levels, on a Voronoi C-grid
(stage V4a: the adiabatic core).

The production core (src/dynamics/primitive_sigma.py) with its horizontal
operators replaced by TRiSK (Thuburn et al. 2009; Ringler et al. 2010), in
the arrangement of the MPAS hydrostatic core (Skamarock et al. 2012):

  prognostic  u      normal velocity on edges, per level     (nz, nEdges)
              theta  potential temperature at cells           (nz, nCells)
              pi     p_s - p_top at cells                     (nCells,)

  dpi/dt    = -sum_k div(pi_e u_k) dsigma_k                    (column integral,
  pi sdot   = -partial sum - sigma_half dpi/dt                  as production)
  du/dt     = q (pi u)_perp - grad K - sdot du/dsigma + F_pg - nu4 del4 u
  dtheta/dt = -(div(F theta_e) - theta div F)/pi - sdot dtheta/dsigma - nu4 del4 theta
  F_pg      = -[grad(Phi + R T0 ln p) + R (T - T0)_e grad ln p]   (reference form)
  q         = (zeta + f) / pi_v     at vertices; energy-conserving PV flux

The column pieces are the production ones, imported from src/dynamics:
SigmaLevels, hydrostatic_geopotential, vertical_advection. They take
(nz, ny, nx) arrays; here ny = 1 and nx = the number of cells or edges.

numpy only. The fused C version comes after the core is validated.
"""
import os
import sys

import numpy as np

_DYN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "dynamics")
if _DYN not in sys.path:
    sys.path.insert(0, _DYN)

from sigma import (SigmaLevels, hydrostatic_geopotential,  # noqa: E402
                   vertical_advection, RD, CP, KAPPA, P0, G0)
from operators import TRiSK                                # noqa: E402

OMEGA = 7.292e-5


class LayerOps:
    """TRiSK operators applied to all levels at once: fields are (nz, n).
    Index tables are padded with a dummy entry (value 0) so cut regional
    meshes work the same way (-1 -> dummy)."""

    def __init__(self, mesh, op=None):
        m = self.m = mesh
        self.op = op or TRiSK(mesh)
        nc, ne, nv = m.nCells, m.nEdges, m.nVertices
        self.nc, self.ne, self.nv = nc, ne, nv
        self.c0 = m.cellsOnEdge[:, 0]
        self.c1 = m.cellsOnEdge[:, 1]
        v0, v1 = m.verticesOnEdge[:, 0], m.verticesOnEdge[:, 1]
        self.v0 = np.where(v0 >= 0, v0, np.where(v1 >= 0, v1, nv))
        self.v1 = np.where(v1 >= 0, v1, self.v0)
        self.vmissing = (v0 < 0) | (v1 < 0)
        eoc = m.edgesOnCell
        k = np.arange(eoc.shape[1])[None, :] < m.nEdgesOnCell[:, None]
        valid = (eoc >= 0) & k
        self.eoc = np.where(valid, eoc, ne)
        sign = np.where(valid, m.edgeSignOnCell, 0)
        dvp = np.append(m.dvEdge, 0.0)
        dcp = np.append(m.dcEdge, 0.0)
        self.div_w = sign * dvp[self.eoc] / m.areaCell[:, None]
        self.ke_w = 0.25 * dcp[self.eoc] * dvp[self.eoc] / m.areaCell[:, None]
        self.eov = m.edgesOnVertex
        self.curl_w = m.edgeSignOnVertex * m.dcEdge[self.eov] / m.areaTriangle[:, None]
        self.cov = m.cellsOnVertex
        self.c2v_w = m.kiteAreasOnVertex / m.areaTriangle[:, None]
        # vertex -> cell (kite weighted)
        self.eoe = self.op.edgesOnEdge
        self.w = self.op.weightsOnEdge
        self.dc, self.dv = m.dcEdge, m.dvEdge

    @staticmethod
    def _pad(a):
        return np.concatenate([a, np.zeros(a.shape[:-1] + (1,))], axis=-1)

    def grad(self, h):                       # cells -> edges
        return (h[..., self.c1] - h[..., self.c0]) / self.dc

    def div(self, F):                        # edges -> cells
        return np.sum(self._pad(F)[..., self.eoc] * self.div_w, axis=-1)

    def curl(self, u):                       # edges -> vertices
        return np.sum(u[..., self.eov] * self.curl_w, axis=-1)

    def rot(self, psi):                      # vertices -> edges, n.(k x grad psi)
        p = self._pad(psi)
        r = -(p[..., self.v1] - p[..., self.v0]) / self.dv
        return np.where(self.vmissing, 0.0, r)

    def cell_to_edge(self, h):
        return 0.5 * (h[..., self.c0] + h[..., self.c1])

    def cell_to_vertex(self, h):
        return np.sum(h[..., self.cov] * self.c2v_w, axis=-1)

    def vertex_to_edge(self, q):
        p = self._pad(q)
        return 0.5 * (p[..., self.v0] + p[..., self.v1])

    def kinetic_energy(self, u):
        return np.sum(self._pad(u * u)[..., self.eoc] * self.ke_w, axis=-1)

    def perp_flux(self, F, qe):
        Fj = F[..., self.eoe]
        qj = qe[..., self.eoe]
        return np.sum(self.w * Fj * (0.5 * (qe[..., None] + qj)), axis=-1)

    def lap_scalar(self, h):
        return self.div(self.grad(h))

    def lap_vector(self, u):
        return self.grad(self.div(u)) + self.rot(self.curl(u))


def edge_stencil_diag(mesh):
    """Diagonal of grad(div) + rot(curl) at each edge:
    (dc/dv)(1/A_v0 + 1/A_v1) + (dv/dc)(1/A_c0 + 1/A_c1). A cut vertex
    (regional meshes, -1) contributes nothing."""
    m = mesh
    voe = m.verticesOnEdge
    inv_av = np.where(voe >= 0, 1.0 / m.areaTriangle[np.where(voe >= 0, voe, 0)], 0.0)
    inv_ac = 1.0 / m.areaCell[m.cellsOnEdge]
    return (m.dcEdge / m.dvEdge) * inv_av.sum(1) + (m.dvEdge / m.dcEdge) * inv_ac.sum(1)


def hyper_stencil_factor(mesh):
    """(D_reg / D_e)^2, D_reg = 28 / (3 dc^2) the regular-hexagon value."""
    d_reg = 28.0 / (3.0 * mesh.dcEdge ** 2)
    return (d_reg / edge_stencil_diag(mesh)) ** 2


class VoronoiSigma:
    def __init__(self, mesh, levels=None, phi_s=None, fv=None, op=None,
                 hyper_tau=3 * 3600.0, omega=OMEGA, theta_diffusion="tref",
                 hyper_nu="spacing"):
        self.m = mesh
        self.lev = levels or SigmaLevels(20)
        self.ops = LayerOps(mesh, op)
        nz = self.lev.nz
        self.phi_s = np.zeros(mesh.nCells) if phi_s is None else np.asarray(phi_s, float)
        self.fv = (2 * omega * mesh.xVertex[:, 2]) if fv is None else fv
        self.ds = self.lev.dsigma[:, None]
        self.s_half = self.lev.sigma_half[:, None]
        # del^4 coefficients: damp the grid-scale mode in hyper_tau. The
        # largest eigenvalue of the hexagonal Laplacian is ~6/d^2, of del^4
        # ~36/d^4, so nu = d^4 / (36 tau), with d the local spacing.
        self.hyper_tau = hyper_tau
        self.theta_diffusion = theta_diffusion
        if hyper_tau:
            dcell = self.ops.cell_to_edge  # noqa: F841 (documentation)
            dc_cell = np.sum(np.where(self.ops.eoc < mesh.nEdges,
                                      np.append(mesh.dcEdge, 0.0)[self.ops.eoc], 0),
                             axis=1) / mesh.nEdgesOnCell
            self.nu_e = mesh.dcEdge ** 4 / (36 * hyper_tau)
            if hyper_nu == "stencil":
                # V4b erratum (v4b_predictions_erratum.txt): scale each edge's
                # coefficient by its own vector-Laplacian stencil, so that the
                # grid-scale damping rate is 1/tau at every edge. rot() divides
                # by dvEdge, and a short Voronoi edge (dv/dc 0.01-0.1 in the
                # transition ring of variable meshes) otherwise breaks the
                # explicit limit. Factor 1 on a regular hexagonal mesh.
                self.nu_e = self.nu_e * hyper_stencil_factor(mesh)
            elif hyper_nu != "spacing":
                raise ValueError(f"hyper_nu {hyper_nu!r}")
            self.nu_c = dc_cell ** 4 / (36 * hyper_tau)
        self.time = 0.0
        self.u = np.zeros((nz, mesh.nEdges))
        self.theta = np.zeros((nz, mesh.nCells))
        self.pi = np.zeros(mesh.nCells)

    # --- diagnostics ---------------------------------------------------------
    def pressure(self, pi=None):
        pi = self.pi if pi is None else pi
        return self.lev.p_top + self.lev.sigma[:, None] * pi[None, :]

    def temperature(self, theta=None, pi=None):
        theta = self.theta if theta is None else theta
        return theta * (self.pressure(pi) / P0) ** KAPPA

    def geopotential(self, theta, pi):
        return hydrostatic_geopotential(theta[:, None, :], pi[None, :], self.lev,
                                        phi_surface=self.phi_s[None, :])[:, 0, :]

    def mass(self, pi=None):
        pi = self.pi if pi is None else pi
        return float(np.sum(self.m.areaCell * pi))

    # --- tendencies ----------------------------------------------------------
    def continuity(self, u, pi):
        o = self.ops
        F = o.cell_to_edge(pi)[None, :] * u                  # (nz, ne)
        div = o.div(F)                                       # (nz, nc)
        total = np.sum(div * self.ds, axis=0)
        dpi = -total
        partial = np.concatenate([np.zeros((1, div.shape[1])),
                                  np.cumsum(div * self.ds, axis=0)], axis=0)
        sdot = (-partial - self.s_half * dpi[None, :]) / pi[None, :]
        return dpi, sdot, F, div

    def use_c(self, threads=None):
        """V4d: compute the adiabatic tendency with the fused C kernel
        (csigma.py, voronoi_kernels.c). NumPy stays the reference."""
        import csigma
        self._ck = csigma.CSigmaTendency(self, threads)
        return self

    # Parts of the tendency (V4e split-explicit stepping): PGF = the
    # pressure-gradient force on u; MASS = dpi and the theta tendency from
    # the horizontal theta flux and its vertical advection; SLOW = the rest of
    # du (PV flux with Coriolis, kinetic-energy gradient, vertical advection
    # of u) and both del^4 terms. FULL = all three, the V4a tendency.
    PGF, MASS, SLOW, FULL = 1, 2, 4, 7

    def tendencies(self, u, theta, pi, mode=7):
        if getattr(self, "_ck", None) is not None:
            return self._ck(u, theta, pi, mode)
        o, lev = self.ops, self.lev
        du = np.zeros_like(u)
        dth = np.zeros_like(theta)
        dpi, sdot, F, divF = self.continuity(u, pi)
        p = self.pressure(pi)
        lnp = np.log(p)
        A = self.m.areaCell
        T = theta * (p / P0) ** KAPPA
        T0 = (T @ A / A.sum())[:, None]                      # area-weighted level mean
        if mode & self.PGF:
            phi = self.geopotential(theta, pi)
            psi = phi + RD * T0 * lnp
            du = du - (o.grad(psi) + RD * o.cell_to_edge(T - T0) * o.grad(lnp))
        if mode & self.SLOW:
            # momentum, vector-invariant
            piv = o.cell_to_vertex(pi)
            q = (o.curl(u) + self.fv[None, :]) / piv[None, :]
            qe = o.vertex_to_edge(q)
            K = o.kinetic_energy(u)
            sdot_e = o.cell_to_edge(sdot)
            du = du + (o.perp_flux(F, qe) - o.grad(K)
                       - vertical_advection(u[:, None, :], sdot_e[:, None, :], lev)[:, 0, :])
        if mode & self.MASS:
            # theta, flux form horizontally
            Fth = F * o.cell_to_edge(theta)
            dth = dth + (-(o.div(Fth) - theta * divF) / pi[None, :]
                         - vertical_advection(theta[:, None, :], sdot[:, None, :], lev)[:, 0, :])
        else:
            dpi = np.zeros_like(dpi)
        if self.hyper_tau and mode & self.SLOW:
            du = du - self.nu_e * o.lap_vector(o.lap_vector(u))
            if self.theta_diffusion == "level_mean":
                # as production: theta minus its level mean, along sigma
                # surfaces (spurious over terrain: V4a A1, P-90)
                th = theta - theta.mean(axis=1, keepdims=True)
            else:
                # "tref": theta minus a reference theta_ref(p) at each
                # cell's own pressure, theta_ref = T_ref(p) (P0/p)^kappa with
                # T_ref the level-mean temperature interpolated in ln p.
                # Zero for an isothermal state over any terrain.
                lnp_bar = (lnp @ A) / A.sum()
                Tref = np.interp(lnp, lnp_bar, T0[:, 0])
                th = theta - Tref * (P0 / p) ** KAPPA
            dth = dth - self.nu_c * o.lap_scalar(o.lap_scalar(th))
        return du, dth, dpi

    def step(self, dt):
        u0, t0, p0 = self.u, self.theta, self.pi
        du, dt_, dp = self.tendencies(u0, t0, p0)
        u1, t1, p1 = u0 + dt / 3 * du, t0 + dt / 3 * dt_, p0 + dt / 3 * dp
        du, dt_, dp = self.tendencies(u1, t1, p1)
        u2, t2, p2 = u0 + dt / 2 * du, t0 + dt / 2 * dt_, p0 + dt / 2 * dp
        du, dt_, dp = self.tendencies(u2, t2, p2)
        self.u, self.theta, self.pi = u0 + dt * du, t0 + dt * dt_, p0 + dt * dp
        self.time += dt

    def max_dt(self, safety=0.6):
        """Lamb-wave CFL as production (sqrt(R T_max) + max|u|, sqrt 2)."""
        T = np.clip(self.temperature(), 150, 350)
        c = np.sqrt(RD * T.max()) + np.abs(self.u).max()
        return safety * self.m.dcEdge.min() / (c * np.sqrt(2.0))

    def surface_pressure(self):
        return self.lev.p_top + self.pi


# --- test states ---------------------------------------------------------------
def _lonlat(x):
    return np.arctan2(x[:, 1], x[:, 0]), np.arcsin(np.clip(x[:, 2], -1, 1))


def _east(x):
    lon, _ = _lonlat(x)
    return np.stack([-np.sin(lon), np.cos(lon), np.zeros_like(lon)], 1)


def rest_over_mountain(model, T=250.0, h0=2000.0, half_width=1000e3,
                       centre=(40.0, -100.0)):
    """Isothermal atmosphere at rest; p_s in hydrostatic balance with a
    Gaussian mountain: p_s = 1e5 exp(-g z_s / (R T))."""
    m = model.m
    la, lo = np.radians(centre)
    x0 = np.array([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])
    d = m.radius * np.arccos(np.clip(m.xCell @ x0, -1, 1))
    zs = h0 * np.exp(-(d / half_width) ** 2)
    model.phi_s = G0 * zs
    ps = 1e5 * np.exp(-G0 * zs / (RD * T))
    model.pi = ps - model.lev.p_top
    model.theta = T * (P0 / model.pressure()) ** KAPPA
    model.u[:] = 0.0
    return zs


JW = dict(u0=35.0, eta0=0.252, etat=0.2, T0=288.0, gamma=0.005, dT=4.8e5)


def _jw_fields(eta, lat, a, omega):
    u0, eta0, etat = JW["u0"], JW["eta0"], JW["etat"]
    etav = (eta - eta0) * np.pi / 2
    s, c = np.sin(lat), np.cos(lat)
    u = u0 * np.cos(etav) ** 1.5 * np.sin(2 * lat) ** 2
    Tbar = JW["T0"] * eta ** (RD * JW["gamma"] / G0)
    Tbar = Tbar + np.where(eta < etat, JW["dT"] * np.clip(etat - eta, 0, None) ** 5, 0.0)
    A = -2 * s ** 6 * (c ** 2 + 1.0 / 3.0) + 10.0 / 63.0
    B = 1.6 * c ** 3 * (s ** 2 + 2.0 / 3.0) - np.pi / 4
    T = Tbar + 0.75 * (eta * np.pi * u0 / RD) * np.sin(etav) * np.sqrt(np.cos(etav)) * (
        A * 2 * u0 * np.cos(etav) ** 1.5 + B * a * omega)
    return u, T


def jablonowski_williamson(model, perturb=False, omega=OMEGA):
    """Jablonowski and Williamson (2006) steady state, optionally with the
    1 m/s zonal-wind perturbation at 20 E, 40 N. p_s = 1000 hPa; eta =
    p / p_s at each full level."""
    m, lev = model.m, model.lev
    a = m.radius
    ps = 1e5
    model.pi = np.full(m.nCells, ps - lev.p_top)
    p = model.pressure()                                     # (nz, nc)
    eta = p / ps
    _, latc = _lonlat(m.xCell)
    _, T = _jw_fields(eta, latc[None, :], a, omega)
    model.theta = T * (P0 / p) ** KAPPA
    # surface geopotential
    etavs = (1 - JW["eta0"]) * np.pi / 2
    s, c = np.sin(latc), np.cos(latc)
    A = -2 * s ** 6 * (c ** 2 + 1.0 / 3.0) + 10.0 / 63.0
    B = 1.6 * c ** 3 * (s ** 2 + 2.0 / 3.0) - np.pi / 4
    model.phi_s = JW["u0"] * np.cos(etavs) ** 1.5 * (
        A * JW["u0"] * np.cos(etavs) ** 1.5 + B * a * omega)
    # wind on edges
    pe = lev.p_top + lev.sigma[:, None] * (ps - lev.p_top)
    eta_e = np.broadcast_to(pe / ps, (lev.nz, m.nEdges))
    lone, late = _lonlat(m.xEdge)
    ue, _ = _jw_fields(eta_e, late[None, :], a, omega)
    if perturb:
        lc, pc = np.radians(20.0), np.radians(40.0)
        xc = np.array([np.cos(pc) * np.cos(lc), np.cos(pc) * np.sin(lc), np.sin(pc)])
        r = np.arccos(np.clip(m.xEdge @ xc, -1, 1))          # radians on unit sphere
        ue = ue + 1.0 * np.exp(-(r / 0.1) ** 2)[None, :]
    nproj = np.sum(_east(m.xEdge) * m.normalEdge, 1)
    model.u = ue * nproj[None, :]
    return model
