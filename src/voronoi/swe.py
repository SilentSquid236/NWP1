"""
Shallow water on the sphere with TRiSK on a Voronoi C-grid (stage V2).

Equations, vector-invariant form, depth h above topography b:

    dh/dt = -div(h u)
    du/dt = + q F_perp - grad(K + g (h + b))        q = (zeta + f) / h

Discretisation: the energy-conserving form of Ringler et al. (2010).
  * F_e = h_e u_e with h_e the mean of the two cells (flux form, so mass
    telescopes to round-off);
  * q at vertices, with h interpolated to vertices by kite areas;
    q_e = mean of the two vertices;
  * PV flux sum_e' W[e,e'] F[e'] (q_e + q_e')/2, whose antisymmetry makes the
    Coriolis/vorticity term do no work;
  * K at cells from the dc*dv/4 form.
Together these make the total energy E (see `energy`) an exact invariant of
the semi-discrete equations; only the time scheme loses it.

Time stepping: the three-stage Runge-Kutta of Wicker and Skamarock (2002),
as in src/dynamics/shallow_water.py.

Sign convention (derived in operators.py): the tangential direction is
t = k x n, and the normal component of -q k x F is +q (F . t).

Test cases: Williamson et al. (1992), cases 2, 5 and 6.
"""

import numpy as np

G_W92 = 9.80616          # m s^-2, Williamson et al. (1992)
OMEGA = 7.292e-5         # s^-1


class ShallowWaterSphere:
    def __init__(self, mesh, op, g=G_W92, omega=OMEGA, b=None, fv=None):
        self.m, self.op = mesh, op
        self.g = float(g)
        self.b = np.zeros(mesh.nCells) if b is None else np.asarray(b, float)
        # Coriolis at vertices (where vorticity lives)
        self.fv = (2.0 * omega * mesh.xVertex[:, 2]) if fv is None else fv
        self.dvdc = mesh.dvEdge * mesh.dcEdge

    # --- tendencies -------------------------------------------------------
    def tendencies(self, h, u):
        op = self.op
        he = op.cell_to_edge(h)
        F = he * u
        dh = -op.div(F)
        hv = op.cell_to_vertex(h)
        q = (op.curl(u) + self.fv) / hv
        qe = op.vertex_to_edge(q)
        B = op.kinetic_energy(u) + self.g * (h + self.b)
        du = op.perp_flux(F, qe) - op.grad(B)
        return dh, du

    def step(self, h, u, dt):
        """Wicker-Skamarock RK3."""
        dh, du = self.tendencies(h, u)
        h1, u1 = h + dt / 3 * dh, u + dt / 3 * du
        dh, du = self.tendencies(h1, u1)
        h2, u2 = h + dt / 2 * dh, u + dt / 2 * du
        dh, du = self.tendencies(h2, u2)
        return h + dt * dh, u + dt * du

    # --- invariants -------------------------------------------------------
    def mass(self, h):
        return np.sum(self.m.areaCell * h)

    def energy(self, h, u):
        """E = sum_i A_i [h_i K_i + g h_i (h_i/2 + b_i)]."""
        A = self.m.areaCell
        K = self.op.kinetic_energy(u)
        return np.sum(A * (h * K + self.g * h * (0.5 * h + self.b)))

    def energy_tendency_terms(self, h, u):
        """The two parts of dE/dt from the semi-discrete tendencies:
        from h: sum_i A_i (K_i + g(h_i + b_i)) dh_i;
        from u: sum_e dc dv h_e u_e du_e, since the kinetic part of E is
        sum_e (dc dv / 2) h_e u_e^2. They must cancel to round-off."""
        dh, du = self.tendencies(h, u)
        A = self.m.areaCell
        K = self.op.kinetic_energy(u)
        th = np.sum(A * (K + self.g * (h + self.b)) * dh)
        # d/du of sum_i A_i h_i K_i, K_i = sum_e dc dv u_e^2 / (4 A_i)
        he = self.op.cell_to_edge(h)
        tu = np.sum(self.dvdc * he * u * du)
        return th, tu

    def potential_enstrophy(self, h, u):
        hv = self.op.cell_to_vertex(h)
        q = (self.op.curl(u) + self.fv) / hv
        return 0.5 * np.sum(self.m.areaTriangle * hv * q * q)

    def max_dt(self, h, u, courant=0.5):
        c = np.sqrt(self.g * h.max()) + np.abs(u).max()
        return courant * self.m.dcEdge.min() / c


# ---------------------------------------------------------------------------
# Williamson et al. (1992) initial states. Vectors are Cartesian; the edge
# normal velocity is V(xEdge) . normalEdge.


def _east_north(x):
    lon = np.arctan2(x[:, 1], x[:, 0])
    lat = np.arcsin(np.clip(x[:, 2], -1, 1))
    e = np.stack([-np.sin(lon), np.cos(lon), np.zeros_like(lon)], 1)
    n = np.stack([-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon),
                  np.cos(lat)], 1)
    return lon, lat, e, n


def case2(m, alpha=np.pi / 4, g=G_W92, omega=OMEGA):
    """Steady zonal geostrophic flow, rotated by alpha (Coriolis rotated with
    it). Returns h, u, fv; the exact solution is the initial state."""
    a = m.radius
    u0 = 2 * np.pi * a / (12 * 86400.0)
    gh0 = 2.94e4
    ax = np.array([-np.sin(alpha), 0.0, np.cos(alpha)])
    h = (gh0 - (a * omega * u0 + 0.5 * u0 ** 2)
         * (m.xCell @ ax) ** 2) / g
    V = u0 * np.cross(ax, m.xEdge)
    u = np.sum(V * m.normalEdge, 1)
    fv = 2 * omega * (m.xVertex @ ax)
    return h, u, fv


def case5(m, g=G_W92, omega=OMEGA):
    """Zonal flow over an isolated mountain. Returns depth h, u, b."""
    a = m.radius
    u0, h0, b0 = 20.0, 5960.0, 2000.0
    Rm = np.pi / 9
    lonc, latc = 1.5 * np.pi, np.pi / 6
    lon, lat, _, _ = _east_north(m.xCell)
    dl = np.angle(np.exp(1j * (lon - lonc)))          # wrap to (-pi, pi]
    r = np.minimum(Rm, np.sqrt(dl ** 2 + (lat - latc) ** 2))
    b = b0 * (1 - r / Rm)
    surf = h0 - (a * omega * u0 + 0.5 * u0 ** 2) * np.sin(lat) ** 2 / g
    lon_e, lat_e, e_e, _ = _east_north(m.xEdge)
    V = u0 * np.cos(lat_e)[:, None] * e_e
    u = np.sum(V * m.normalEdge, 1)
    return surf - b, u, b


def case6(m, g=G_W92, omega=OMEGA, R=4):
    """Rossby-Haurwitz wave, wavenumber R. Returns h, u."""
    a = m.radius
    w = K = 7.848e-6
    h0 = 8000.0
    lon, lat, _, _ = _east_north(m.xCell)
    c = np.cos(lat)
    A = (0.5 * w * (2 * omega + w) * c ** 2
         + 0.25 * K ** 2 * c ** (2 * R)
         * ((R + 1) * c ** 2 + (2 * R ** 2 - R - 2))
         - 0.25 * K ** 2 * 2 * R ** 2 * c ** (2 * R - 2))
    Bf = (2 * (omega + w) * K / ((R + 1) * (R + 2)) * c ** R
          * ((R ** 2 + 2 * R + 2) - (R + 1) ** 2 * c ** 2))
    C = 0.25 * K ** 2 * c ** (2 * R) * ((R + 1) * c ** 2 - (R + 2))
    gh = g * h0 + a ** 2 * (A + Bf * np.cos(R * lon) + C * np.cos(2 * R * lon))
    lon_e, lat_e, e_e, n_e = _east_north(m.xEdge)
    ce, se = np.cos(lat_e), np.sin(lat_e)
    uu = (a * w * ce + a * K * ce ** (R - 1)
          * (R * se ** 2 - ce ** 2) * np.cos(R * lon_e))
    vv = -a * K * R * ce ** (R - 1) * se * np.sin(R * lon_e)
    V = uu[:, None] * e_e + vv[:, None] * n_e
    return gh / g, np.sum(V * m.normalEdge, 1)


def haurwitz_speed(omega=OMEGA, R=4, w=7.848e-6):
    """Non-divergent eastward angular phase speed (rad/s)."""
    return (R * (3 + R) * w - 2 * omega) / ((1 + R) * (2 + R))


def wave_phase(m, h, R=4, band=(np.radians(30), np.radians(70))):
    """Longitude (rad) of the wavenumber-R crest of h in a latitude band."""
    lon, lat = m.lonCell, m.latCell
    sel = (lat > band[0]) & (lat < band[1])
    w = m.areaCell[sel]
    z = np.sum(w * h[sel] * np.exp(-1j * R * lon[sel]))
    # h ~ cos(R (lon - lon0)) gives z ~ exp(-i R lon0): the crest is at
    # -angle(z)/R (the first version returned +angle(z)/R; see the V2 erratum)
    return -np.angle(z) / R


def wave_amplitude(m, h, R=4, band=(np.radians(30), np.radians(70))):
    """Area-weighted amplitude of the wavenumber-R part of h in a band."""
    lon, lat = m.lonCell, m.latCell
    sel = (lat > band[0]) & (lat < band[1])
    w = m.areaCell[sel]
    return 2 * abs(np.sum(w * h[sel] * np.exp(-1j * R * lon[sel]))) / w.sum()


def norms(m, h, h_true):
    """Williamson et al. (1992) normalised l1, l2, l_inf."""
    A = m.areaCell
    d = h - h_true
    return (np.sum(A * np.abs(d)) / np.sum(A * np.abs(h_true)),
            np.sqrt(np.sum(A * d * d) / np.sum(A * h_true * h_true)),
            np.abs(d).max() / np.abs(h_true).max())
