"""
Dry hydrostatic primitive equations on terrain-following sigma levels.

Prognostic: u, v, theta, and pi = p_s - p_top (the column's pressure depth).
Diagnosed each step: Phi (hydrostatic), sigma_dot (continuity).

    dpi/dt = -integral_0^1 div(pi V) dsigma
    du/dt  = -adv_h(u) - sigma_dot du/dsigma + f v + F_x
    dv/dt  = -adv_h(v) - sigma_dot dv/dsigma - f u + F_y
    dth/dt = -adv_h(th) - sigma_dot dth/dsigma
    F      = -grad_sigma(Phi) - (R T / p) sigma grad(pi)

WHAT CHANGED FROM THE PRESSURE-COORDINATE VERSION

Surface pressure is now PROGNOSTIC. That is the whole point: in pressure
coordinates omega had to vanish at both ends of a column that could not move,
which over-constrained the system and required a correction whose residual fed
a divergence/vertical-velocity feedback. Measured consequence: divergence
within 2-3 hours on real analyses at every damping setting tried.

Here sigma_dot = 0 at lid and ground falls out of the formulation, verified
to 0.00e+00 in test_sigma.py, and the column exchanges mass through a moving
surface instead.

Terrain comes with the coordinate rather than being a separate feature.
"""

import numpy as np

from backend import xp_of, to_numpy, set_threads, TORCH
from grid import CGrid
from sigma import (SigmaLevels, hydrostatic_geopotential, continuity,
                   vertical_advection, pressure_gradient_force,
                   RD, CP, KAPPA, P0, G0)
from subgrid import (hyperdiffusion, recommended_hyper_coeff, hyper_stability_dt,
                     divergence_damping, divergence_damping_stability_dt)
import turbulence
from turbulence import vertical_mixing, richardson, mixing_stability_dt, eddy_diffusivity
from surface import surface_drag, drag_stability_dt, ROUGHNESS
from convection import dry_convective_adjustment, dry_convective_adjustment_pav
from radiation import radiative_top_flux, top_flux_stability_dt


class PrimitiveSigma:
    def __init__(self, grid: CGrid, levels: SigmaLevels, terrain=None,
                 hyper=None, stochastic=None, ref_pgf=True,
                 sponge_levels=5, sponge_rate=1.0 / 900.0, mixing=True,
                 drag=True, z0=0.1, theta_surface=None,
                 convection=True, radiative_top=False,
                 radiation_sign=-1.0, radiation_tau=3 * 3600.0,
                 k_max=None, ri_crit=None, mixing_length=None,
                 sponge_ref_tau=None):
        self.grid = grid
        # sponge_ref_tau (s; test J2, P-82/P-49, 2026-10-15): if set, the sponge
        # reference follows the wind with this time constant instead of staying
        # frozen at the initial state, so the sponge damps fast departures
        # (reflected waves) but no longer holds the jet where the analysis put it.
        # None = frozen, as before.
        self.sponge_ref_tau = (float(sponge_ref_tau)
                               if sponge_ref_tau is not None and sponge_ref_tau > 0 else None)
        self.lev = levels

        shape = (levels.nz, grid.ny, grid.nx)
        self.u = np.zeros(shape)
        self.v = np.zeros(shape)
        self.theta = np.zeros(shape)
        self.pi = np.full((grid.ny, grid.nx), 95_000.0)

        # Surface geopotential. Zero terrain is flat ground at sea level.
        self.terrain = (np.zeros((grid.ny, grid.nx)) if terrain is None
                        else np.asarray(terrain, dtype=float))
        self.phi_s = G0 * self.terrain

        self.hyper = (recommended_hyper_coeff(grid) if hyper is None
                      else float(hyper))
        # Divergence damping coefficient, m^2/s. Off (0) unless set; see
        # subgrid.divergence_damping and P-60.
        self.div_damp = 0.0
        # Convective adjustment algorithm: "pav" (pool-adjacent-violators,
        # exact in one pass; the default since test AC, P-63) or "sweep"
        # (segment mixing, capped at 20 sweeps; the old model).
        self.conv_scheme = "pav"
        # Whether the adjustment mixes u and v with theta (P-67 test AG).
        self.conv_mix_momentum = True
        # Prescribed diurnal surface heat flux (diurnal.DiurnalHeating), or
        # None for the old model with no sun (P-59).
        self.surface_heating = None
        # Force-restore ground temperature with its own energy budget
        # (land_surface.ForceRestoreSurface), or None (P-59 step 2, test AK).
        # When set, it supplies theta_surface to the drag every step and the
        # drag uses the Louis (1979) long-tail stability function.
        self.land_surface = None
        # Horizontal advection scheme: "centred2" (default) or "upwind3"
        # (third-order upwind-biased; P-67 test AL).
        self.advection = "centred2"
        # What the del^4 diffusion of theta acts on (P-90, test P90). "tref"
        # (default since 2026-12-06, test P90): theta minus theta_ref(p), the
        # level-mean temperature interpolated in ln p to each cell's own
        # pressure. "level_mean" (the model before): theta minus its mean on
        # each sigma surface. Over terrain a sigma surface spans a range of
        # pressure, so "level_mean" mixes air of different theta across the
        # slope and makes wind from an atmosphere at rest: 0.0125 m/s in 12 h
        # over the real 12 km terrain, all of the drift once blamed on the
        # sigma pressure-gradient force (RESEARCH_LOG 2026-09). "tref" holds
        # that atmosphere to 5e-11 m/s.
        self.theta_diffusion = "tref"
        self.stochastic = stochastic

        # Reference-state pressure-gradient force. The plain form is stable on
        # flat ground but not over terrain -- see docs/RESEARCH_LOG.md.
        self.ref_pgf = bool(ref_pgf)

        # ABSORBING LAYER at the model top.
        #
        # Flow over terrain excites vertically propagating gravity waves. The
        # rigid lid reflects them straight back down, where they interfere
        # with the upgoing waves and grow. Cross-sections show exactly this:
        # over flat ground the vertical velocity is horizontally uniform and
        # harmless, while over a mountain cellular structure appears on the
        # flanks and extends upward until the run dies.
        #
        # The sponge relaxes the wind toward a REFERENCE state rather than
        # toward the horizontal mean. Relaxing to the mean also absorbs the
        # waves, but it flattens a jet -- legitimate structure -- which the
        # thermal-wind test caught when the pressure-coordinate version was
        # written that way.
        # SPONGE DEPTH: LEFT AT 5, AND THE REASON IS A CORRECTION.
        #
        # Eddy kinetic energy of a growing baroclinic wave, 48 h, 48x48x20
        # (P-49 in docs/PROBLEMS.md):
        #
        #   sponge |    6 h     12 h     24 h     48 h   | 48h/6h
        #        0 | 6.5e+03  4.2e+03  3.7e+03  1.2e+04  |  1.83  grows
        #        2 | 3.6e+03  2.9e+03  1.7e+03  1.6e+03  |  0.44  decays
        #        3 | 2.8e+03  2.1e+03  1.0e+03  7.9e+02  |  0.28  decays
        #        5 | 2.0e+03  1.3e+03  8.1e+02  6.9e+02  |  0.34  decays
        #
        # EVERY setting turns growth into decay, including two levels of
        # twenty, so depth is not what causes the damage and reducing it does
        # not reduce the damage -- three levels decays FASTER than five by
        # the ratio that matters.
        #
        # The default was briefly cut to 3 on that mistaken reading. It
        # regressed two suites (the decisive noisy case 12/12 -> 11/12, and
        # the Ekman spiral) and improved nothing, so it is back at 5. The
        # real fix is a radiative upper boundary, not a shallower blanket.
        self.sponge_levels = int(sponge_levels)
        self.sponge_rate = float(sponge_rate)
        self._sponge = np.zeros((levels.nz, 1, 1))
        for k in range(self.sponge_levels):
            frac = (self.sponge_levels - k) / self.sponge_levels
            self._sponge[k, 0, 0] = self.sponge_rate * 0.5 * (
                1 - np.cos(np.pi * frac))
        self._u_ref = None
        self._v_ref = None

        # Richardson-number vertical mixing. The model develops real shear
        # instability and without this has nothing to dissipate it.
        self.mixing = bool(mixing)
        self._K_last = None

        # THE MIXING KNOBS LIVE HERE, ON THE INSTANCE -- NOT AS MODULE
        # GLOBALS. If you are about to write `turbulence.K_MAX = x` to run a
        # sensitivity ladder: it does nothing. The defaults are bound into
        # `vertical_mixing`'s signature when the module is imported, so every
        # call keeps the import-time value and the ladder returns identical
        # numbers at every setting. That is exactly how P-40 recorded
        # "K_MAX 100 / 300 / 1000 -> 6/12, 6/12, 6/12" as a clean elimination;
        # re-run through this constructor the ladder separates, and the ceiling
        # was worth two forecast hours (P-40; the numbers are in turbulence.py
        # beside K_MAX, measured 2026-09-12).
        # Pass k_max= / ri_crit= / mixing_length= here instead.
        self.k_max = turbulence.K_MAX if k_max is None else float(k_max)
        self.ri_crit = turbulence.RI_CRIT if ri_crit is None else float(ri_crit)
        self.mixing_length = (turbulence.MIXING_LENGTH if mixing_length is None
                              else float(mixing_length))

        # Surface drag. Mixing redistributes momentum within a column; only
        # drag REMOVES it. Without a sink the near-surface wind has nothing
        # holding it back and the mixing scheme fights a source it cannot
        # switch off.
        self.drag = bool(drag)
        # A scalar, or an (ny, nx) map (land/sea roughness; test AM).
        self.z0 = float(z0) if np.ndim(z0) == 0 else np.asarray(z0, dtype=float)
        self.theta_surface = theta_surface     # None => neutral surface layer
        self._drag_info = None

        # DRY CONVECTIVE ADJUSTMENT. A post-step adjustment, not a tendency.
        #
        # Measured over 2500 m terrain: the wind never runs away (41 m/s from
        # start to finish), but the minimum Richardson number falls
        # monotonically -- 11.5 at hour 1, 0.23 at hour 9, NEGATIVE at hour 10
        # -- and the run dies at hour 12. Ri < 0 is static instability: the
        # mountain wave has overturned. Diffusive mixing with K capped at
        # 100 m^2/s relaxes a 600 m layer in an hour, which is slower than the
        # wave steepens. Overturning has to be removed by rearrangement.
        self.convection = bool(convection)
        self._conv_info = None

        # RADIATIVE UPPER BOUNDARY (P-49). Off by default until it is measured
        # on the production cases; the sponge stays until something better is
        # demonstrated, not merely written.
        #
        # A rigid lid reflects because nothing crosses it. This lets vertical
        # wave flux leave instead, using the hydrostatic radiation condition
        # w(k) = |k| phi'(k) / N. It damps nothing, so it has no equivalent of
        # the sponge's cost: balanced flow does not propagate vertically and
        # therefore radiates nothing.
        self.radiative_top = bool(radiative_top)
        self.radiation_sign = float(radiation_sign)
        self._top_flux = None
        # Running low-pass of the lid geopotential. The boundary radiates the
        # deviation from this, so a steady terrain-induced anomaly -- which
        # has no intrinsic frequency and does not propagate -- radiates
        # nothing. See radiation.radiative_top_flux.
        self.radiation_tau = float(radiation_tau)
        self._phi_top_ref = None
        self._pi_ref = None

        self.time = 0.0
        self.step_count = 0

    # --- diagnostics -------------------------------------------------------

    @property
    def surface_pressure(self):
        return self.lev.p_top + self.pi

    def pressure(self):
        return self.lev.pressure(self.pi)

    def temperature(self):
        return self.theta * (self.pressure() / P0) ** KAPPA

    def geopotential(self, theta=None, pi=None):
        return hydrostatic_geopotential(
            self.theta if theta is None else theta,
            self.pi if pi is None else pi,
            self.lev, phi_surface=self.phi_s)

    def sigma_dot(self, u=None, v=None, pi=None):
        _, sd = continuity(self.u if u is None else u,
                           self.v if v is None else v,
                           self.pi if pi is None else pi,
                           self.lev, self.grid)
        return sd

    # --- operators ---------------------------------------------------------

    def _horiz_adv(self, a, u_at_a, v_at_a):
        """
        Horizontal advection u da/dx + v da/dy, advective form.

        "centred2" (the default since the 3D core): second-order centred.
        It is non-dissipative, so 2-dx structure is neither moved nor damped
        except by the hyperdiffusion, and its dispersion error can raise a
        local maximum. The P-67 budget (2026-10-02) measured that at the
        28 Sep hot spot: at a strict local speed maximum this term was
        +7 to +66 m/s per hour along the wind. The continuous term is zero
        there.

        "upwind3": third-order upwind-biased (Wicker and Skamarock 2002),
        written as the fourth-order centred difference plus a
        fourth-derivative damping scaled by |u|:

            u da/dx = u D4(a) + |u| (a[i+2] - 4a[i+1] + 6a[i] - 4a[i-1] + a[i-2]) / (12 dx)

        It is dissipative only at the shortest scales, and it is the
        horizontal-advection family the S1 non-hydrostatic core would use
        (docs/CAM_DESIGN.md).
        """
        gr = self.grid
        if self.advection == "centred2":
            dadx = 0.5 * (gr.dx_forward(a) + gr.dx_backward(a))
            dady = 0.5 * (gr.dy_forward(a) + gr.dy_backward(a))
            return u_at_a * dadx + v_at_a * dady
        if self.advection != "upwind3":
            raise ValueError(f"unknown advection {self.advection!r}")
        xp = xp_of(a)
        out = None
        for axis, vel, d in ((1, u_at_a, gr.dx), (0, v_at_a, gr.dy)):
            p1, m1 = gr.shift(a, 1, axis), gr.shift(a, -1, axis)
            p2, m2 = gr.shift(a, 2, axis), gr.shift(a, -2, axis)
            d4 = (-p2 + 8.0 * p1 - 8.0 * m1 + m2) / (12.0 * d)
            diss = (p2 - 4.0 * p1 + 6.0 * a - 4.0 * m1 + m2) / (12.0 * d)
            term = vel * d4 + xp.abs(vel) * diss
            out = term if out is None else out + term
        return out

    def _laplacian(self, a):
        gr = self.grid
        return ((gr.shift(a, 1, 1) - 2 * a + gr.shift(a, -1, 1)) / gr.dx**2 +
                (gr.shift(a, 1, 0) - 2 * a + gr.shift(a, -1, 0)) / gr.dy**2)

    def set_reference(self, u=None, v=None):
        """
        Freeze the state the sponge relaxes toward. Called automatically on the
        first step if not set explicitly.
        """
        uu = self.u if u is None else u
        vv = self.v if v is None else v
        xp = xp_of(uu)
        self._u_ref = xp.copy(xp.asarray(uu)) if xp.name == "torch" else uu.copy()
        self._v_ref = xp.copy(xp.asarray(vv)) if xp.name == "torch" else vv.copy()

    def _theta_ref(self, T_ref, pi, xp):
        """
        theta_ref(p) = T(p) (P0/p)^kappa at every point (P-90).

        T(p) is the level-mean temperature T_ref (one value per sigma level,
        the reference the pressure-gradient force uses), placed at the
        level-mean pressures and interpolated piecewise-linearly in ln p to
        each point's own pressure, extrapolated linearly beyond the top and
        bottom levels. For an isothermal atmosphere T(p) is constant and
        theta - theta_ref is exactly zero, at rest over any terrain.
        """
        p = self.lev.pressure(pi)
        x = xp.log(p)
        xb = xp.log(xp.mean(p, axis=(1, 2)))
        nz = self.lev.nz
        slope = (T_ref[1:] - T_ref[:-1]) / (xb[1:] - xb[:-1])
        # j = the segment [xb[j], xb[j+1]] holding x; the end segments extend
        # beyond the end levels
        if xp.name == "torch":
            import torch
            j = torch.bucketize(x, xb.contiguous(), right=True) - 1
            j = torch.clamp(j, 0, nz - 2)
        else:
            j = np.clip(np.searchsorted(xb, x, side="right") - 1, 0, nz - 2)
        T = T_ref[j] + slope[j] * (x - xb[j])
        return T * (P0 / p) ** KAPPA

    def tendencies(self, u, v, theta, pi):
        gr, lev = self.grid, self.lev
        xp = xp_of(u, theta, pi)

        phi = hydrostatic_geopotential(theta, pi, lev, phi_surface=self.phi_s)

        top_flux = None
        if self.radiative_top:
            top_flux = radiative_top_flux(phi, theta, pi, lev, gr,
                                          sign=self.radiation_sign,
                                          reference=self._phi_top_ref,
                                          pi_reference=self._pi_ref)
            self._top_flux = top_flux
        dpi_dt, sd = continuity(u, v, pi, lev, gr, top_flux=top_flux)
        # Reference profile: the horizontal-mean temperature on each sigma
        # surface. Recomputed each call so it tracks the evolving state.
        T_ref = xp.mean(theta * (lev.pressure(pi) / P0) ** KAPPA, axis=(1, 2))
        fx, fy = pressure_gradient_force(phi, theta, pi, lev, gr,
                                         reference=T_ref if self.ref_pgf else None)

        v_at_u = gr.v_to_u(v)
        u_at_v = gr.u_to_v(u)

        du = (-self._horiz_adv(u, u, v_at_u)
              - vertical_advection(u, sd, lev)
              + xp.asarray(gr.f_u) * v_at_u + fx)

        dv = (-self._horiz_adv(v, u_at_v, v)
              - vertical_advection(v, sd, lev)
              - xp.asarray(gr.f_v) * u_at_v + fy)

        u_at_h = 0.5 * (u + gr.shift(u, 1, 1))
        v_at_h = 0.5 * (v + gr.shift(v, 1, 0))
        dth = (-self._horiz_adv(theta, u_at_h, v_at_h)
               - vertical_advection(theta, sd, lev))

        if self.hyper > 0:
            du = du + hyperdiffusion(u, gr, self.hyper)
            dv = dv + hyperdiffusion(v, gr, self.hyper)
            if self.theta_diffusion == "tref":
                th_ref = self._theta_ref(T_ref, pi, xp)
            else:
                th_ref = xp.mean(theta, axis=(1, 2), keepdims=True)
            dth = dth + hyperdiffusion(theta - th_ref, gr, self.hyper)
            # (divergence damping, when on, follows this block)
            # NOTE: no diffusion on pi. Hyperdiffusion is only conservative on
            # a periodic domain; applied to the prognostic surface pressure on
            # a bounded domain it acts as a MASS SOURCE. Measured: p_s
            # inflating from 1088 to 1243 hPa over three hours. Grid-scale
            # noise in pi has to be controlled by the wind field that
            # generates it, not by diffusing mass.

        if self.div_damp > 0:
            ddu, ddv = divergence_damping(u, v, gr, self.div_damp)
            du = du + ddu
            dv = dv + ddv

        if self.drag:
            ddu, ddv, info = surface_drag(
                u, v, theta, pi, lev, z0=self.z0, theta_s=self.theta_surface,
                stability="louis" if self.land_surface is not None else "cutoff")
            du = du + ddu
            dv = dv + ddv
            self._drag_info = info

        if self.mixing:
            mu, mv, mth, K = vertical_mixing(
                u, v, theta, pi, lev,
                ri_crit=self.ri_crit, k_max=self.k_max,
                mixing_length=self.mixing_length)
            du = du + mu
            dv = dv + mv
            dth = dth + mth
            self._K_last = K

        if self.sponge_levels > 0 and self._u_ref is not None:
            sponge = xp.asarray(self._sponge)
            du = du - sponge * (u - self._u_ref)
            dv = dv - sponge * (v - self._v_ref)

        if self.stochastic is not None:
            du = self.stochastic.apply(du)
            dv = self.stochastic.apply(dv)
            dth = self.stochastic.apply(dth)

        return du, dv, dth, dpi_dt

    # --- time stepping -----------------------------------------------------

    def max_dt(self, safety=0.6, wave_speed=None):
        """
        CFL limit.

        With PROGNOSTIC surface pressure the fastest signal is the EXTERNAL
        (Lamb) wave at sqrt(R*T) ~ 300 m/s, not the internal gravity wave.
        Pressure coordinates with a rigid lid suppress that mode, so the
        pressure-coordinate core could use ~100 m/s -- carrying that number
        over here makes dt about 3x too large, and the model blows up with
        surface pressure going NEGATIVE within ~20 steps.

        This is the cost of a prognostic free surface, and it is why
        operational models split the fast external mode off into a
        sub-stepped or semi-implicit solver rather than resolving it
        explicitly.
        """
        gr = self.grid
        xp = xp_of(self.u)
        if wave_speed is None:
            T = xp.clip(self.temperature(), 150.0, 350.0)
            wave_speed = float(np.sqrt(RD * float(T.max())))
        speed = wave_speed + max(float(xp.abs(self.u).max()),
                                 float(xp.abs(self.v).max()), 1e-9)
        dt_h = safety * min(gr.dx, gr.dy) / (speed * np.sqrt(2.0))

        sd = float(xp.abs(self.sigma_dot()).max())
        dt_v = np.inf
        if sd > 0:
            dt_v = safety * self.lev.dsigma.min() / sd

        dt_top = np.inf
        if self.radiative_top and self._top_flux is not None:
            dt_top = top_flux_stability_dt(self._top_flux, self.pi, self.lev)

        # Explicit vertical mixing: dt <= 0.4 dz^2 / K (turbulence.
        # mixing_stability_dt). Added 2026-10-19 (P-84): on the default grid the
        # layers near the ground are hundreds of metres apart and this limit is
        # hundreds of seconds, so it never binds; on a grid concentrated at the
        # ground it can. Before the first step K is computed from the state.
        dt_mix = np.inf
        if self.mixing:
            Ri, _, S2, dz = richardson(self.u, self.v, self.theta, self.pi, self.lev)
            K = self._K_last
            if K is None:
                K = eddy_diffusivity(Ri, S2, self.ri_crit, self.k_max, self.mixing_length)
            kmax = float(K.max())
            if kmax > 0:
                dt_mix = 0.4 * float(dz.min()) ** 2 / kmax

        return float(min(dt_h, dt_v, dt_top, dt_mix,
                         hyper_stability_dt(gr, self.hyper),
                         divergence_damping_stability_dt(gr, self.div_damp)))

    def step(self, dt):
        if self.sponge_levels > 0 and self._u_ref is None:
            self.set_reference()
        if self.stochastic is not None:
            self.stochastic.advance(dt)

        u0, v0, t0, p0 = self.u, self.v, self.theta, self.pi

        # Three-stage Runge-Kutta, dt/3, dt/2, dt (Wicker and Skamarock 2002).
        du, dv, dth, dp = self.tendencies(u0, v0, t0, p0)
        u1, v1, t1, p1 = (u0 + dt / 3 * du, v0 + dt / 3 * dv,
                          t0 + dt / 3 * dth, p0 + dt / 3 * dp)

        du, dv, dth, dp = self.tendencies(u1, v1, t1, p1)
        u2, v2, t2, p2 = (u0 + dt / 2 * du, v0 + dt / 2 * dv,
                          t0 + dt / 2 * dth, p0 + dt / 2 * dp)

        du, dv, dth, dp = self.tendencies(u2, v2, t2, p2)
        self.u = u0 + dt * du
        self.v = v0 + dt * dv
        self.theta = t0 + dt * dth
        self.pi = p0 + dt * dp

        # Post-step adjustments. These enforce an inequality on the state and
        # have no meaningful time derivative, so they are applied to the
        # completed step rather than inside the Runge-Kutta stages -- an
        # intermediate stage would otherwise re-create the instability the
        # final state is meant to be free of.
        #
        # The surface heat flux goes in first, at mid-step time, so the
        # adjustment below mixes a layer the sun has just made unstable in
        # the same step.
        if self.surface_heating is not None:
            rate = self.surface_heating.theta_tendency(
                self.time + 0.5 * dt, to_numpy(self.pi), self.lev)
            if xp_of(self.theta).name != "numpy":
                import torch
                rate = torch.from_numpy(rate)
            self.theta[-1] = self.theta[-1] + dt * rate
        if self.land_surface is not None:
            self._step_land_surface(dt)
        if self.convection:
            if self.conv_scheme == "pav":
                adjust = dry_convective_adjustment_pav
            elif self.conv_scheme == "sweep":
                adjust = dry_convective_adjustment
            else:
                raise ValueError(f"unknown conv_scheme {self.conv_scheme!r}")
            self.theta, self.u, self.v, self._conv_info = \
                adjust(self.theta, self.u, self.v, self.pi, self.lev,
                       mix_momentum=self.conv_mix_momentum)

        if self.radiative_top:
            phi_top = self.geopotential()[0]
            a = min(dt / self.radiation_tau, 1.0)
            if self._phi_top_ref is None:
                self._phi_top_ref = phi_top.copy()
                self._pi_ref = self.pi.copy()
            else:
                self._phi_top_ref += a * (phi_top - self._phi_top_ref)
                self._pi_ref += a * (self.pi - self._pi_ref)

        if self.sponge_ref_tau is not None and self._u_ref is not None:
            a = min(dt / self.sponge_ref_tau, 1.0)
            self._u_ref = self._u_ref + a * (self.u - self._u_ref)
            self._v_ref = self._v_ref + a * (self.v - self._v_ref)

        self.time += dt
        self.step_count += 1

    def _step_land_surface(self, dt):
        """Advance the ground temperature; heat or cool the lowest layer."""
        from surface import lowest_level_height
        lev = self.lev
        th = to_numpy(self.theta)
        pi = to_numpy(self.pi)
        sig = np.asarray(to_numpy(lev.sigma), dtype=float)
        dsig = np.asarray(to_numpy(lev.dsigma), dtype=float)
        p1 = lev.p_top + sig[-1] * pi
        dp1 = dsig[-1] * pi
        ps = lev.p_top + pi
        z1 = to_numpy(lowest_level_height(self.theta, self.pi, lev))
        rate, theta_g = self.land_surface.step(
            self.time + 0.5 * dt, dt, to_numpy(self.u)[-1], to_numpy(self.v)[-1],
            th[-1], ps, p1, dp1, z1)
        if xp_of(self.theta).name != "numpy":
            import torch
            rate = torch.from_numpy(rate)
            theta_g = torch.from_numpy(np.ascontiguousarray(theta_g))
        self.theta[-1] = self.theta[-1] + dt * rate
        self.theta_surface = theta_g

    def run(self, duration, dt=None, callback=None, every=0, adaptive=True,
            recheck_steps=50):
        """
        Integrate forward.

        ADAPTIVE TIMESTEP. The CFL limit depends on the wind, which grows
        during a run -- a dt chosen from the initial state can be violated an
        hour later, and the failure looks like a physics instability rather
        than a stale timestep. Re-checking periodically and subdividing costs
        one diagnostic evaluation per check.
        """
        dt = dt or self.max_dt()
        elapsed = 0.0
        k = 0
        while elapsed < duration - 1e-9:
            if adaptive and k % recheck_steps == 0:
                limit = self.max_dt()
                if dt > limit:
                    dt = limit
            step_dt = min(dt, duration - elapsed)
            self.step(step_dt)
            elapsed += step_dt
            k += 1
            if callback and every and k % every == 0:
                callback(self)
            if not bool(xp_of(self.pi).isfinite(self.pi).all()):
                break
        return k

    # --- backends ----------------------------------------------------------

    @property
    def backend(self):
        return xp_of(self.u).name

    def to_backend(self, name="torch", threads=None):
        """
        Move the prognostic state to a backend: "torch" (multi-threaded CPU,
        float64) or "numpy". Grid and level constants stay NumPy and are
        converted, once and cached, where the core meets them. Returns the
        number of torch threads in use (None for numpy).
        """
        if name == "numpy":
            for k in ("u", "v", "theta", "pi", "_u_ref", "_v_ref",
                      "_phi_top_ref", "_pi_ref"):
                if getattr(self, k, None) is not None:
                    setattr(self, k, np.asarray(to_numpy(getattr(self, k)), dtype=float))
            return None
        if name != "torch":
            raise ValueError(f"unknown backend {name!r}")
        if TORCH is None:
            raise RuntimeError("PyTorch is not installed; use the numpy backend")
        if self.stochastic is not None or self.radiative_top:
            raise NotImplementedError("the torch backend does not yet cover "
                                      "stochastic physics or the radiative top")
        n = set_threads(threads) if threads else None
        import torch
        for k in ("u", "v", "theta", "pi", "_u_ref", "_v_ref"):
            a = getattr(self, k, None)
            if a is not None:
                setattr(self, k, torch.as_tensor(np.asarray(a, dtype=float)).clone())
        if self.theta_surface is not None and not np.isscalar(self.theta_surface):
            self.theta_surface = torch.as_tensor(np.asarray(self.theta_surface, dtype=float))
        if not np.isscalar(self.z0):
            self.z0 = torch.as_tensor(np.asarray(self.z0, dtype=float))
        return n if n is not None else torch.get_num_threads()

    @staticmethod
    def as_numpy(a):
        return to_numpy(a)

    # --- integrals ---------------------------------------------------------

    def total_mass(self):
        """Column mass ~ integral of pi over the domain."""
        return float(self.pi.sum() * self.grid.dx * self.grid.dy / G0)

    def total_theta(self):
        ds = self.lev.dsigma.reshape(-1, 1, 1)
        return float((self.theta * self.pi * ds).sum())

    @property
    def lamb_wave_speed(self):
        """External gravity wave speed, sqrt(R T) -- sets the timestep."""
        return float(np.sqrt(RD * np.clip(self.temperature(), 150, 350).max()))

    def diagnostics(self):
        sd = self.sigma_dot()
        return {
            "time_h": self.time / 3600,
            "steps": self.step_count,
            "mass": self.total_mass(),
            "theta_int": self.total_theta(),
            "max|u|": float(np.abs(self.u).max()),
            "max|sigma_dot|": float(np.abs(sd).max()),
            "p_s_min_hPa": float(self.surface_pressure.min() / 100),
            "p_s_max_hPa": float(self.surface_pressure.max() / 100),
            "theta_min": float(self.theta.min()),
            "theta_max": float(self.theta.max()),
        }

    def __repr__(self):
        return (f"PrimitiveSigma({self.lev.nz}x{self.grid.ny}x{self.grid.nx}, "
                f"terrain {self.terrain.min():.0f}-{self.terrain.max():.0f} m, "
                f"t={self.time/3600:.2f}h)")
