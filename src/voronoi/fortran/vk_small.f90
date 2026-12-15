! Stage V4i: all nsub forward-backward small steps of one RK stage of the
! split-explicit scheme (sigma_regional.SplitRegionalVoronoiSigma.step), in
! one call, translated loop for loop from vk_sigma_small in
! voronoi_kernels.c. From (u, th, pi) = the state at the start of the large
! step (overwritten with the result), each small step j:
!   u  += dts (Su + PGF(pi, th) + nu_small grad(div u))
!   th += dts (St + MASS_theta(u_new, th, pi)); pi += dts (Sp + MASS_pi)
!   specified zone reset to lb0 + j/nsub (lb1 - lb0).
! has_nu = 0: no divergence damping (nu_small is then not read).
module vk_small
  use, intrinsic :: iso_c_binding
  use vk_kinds
  use vk_tend, only: vadv
  implicit none
contains

  subroutine vkf_sigma_small(nz, nc, ne, maxe, nsub, dts, c0, c1, eoc, div_w, dc, area, &
      phi_s, has_nu, nu_small, sigma, sigma_half, ds, p_top, su, st, sp, spec_e, spec_c, &
      ub0, tb0, pb0, ub1, tb1, pb1, u, th, pi, &
      pe, f, divf, sdot, p, lnp, t, phi, t0, psi, fth, dvu, dpi, dth) &
      bind(C, name="vkf_sigma_small")
    integer(c_int), value :: nz, maxe, nsub, has_nu
    integer(c_int64_t), value :: nc, ne
    real(c_double), value :: dts, p_top
    integer(c_int64_t), intent(in) :: c0(ne), c1(ne), eoc(maxe, nc)
    real(c_double), intent(in) :: div_w(maxe, nc), dc(ne), area(nc), phi_s(nc), nu_small(ne), &
        sigma(nz), sigma_half(nz + 1), ds(nz), su(ne, nz), st(nc, nz), sp(nc)
    integer(c_int8_t), intent(in) :: spec_e(ne), spec_c(nc)
    real(c_double), intent(in) :: ub0(ne, nz), tb0(nc, nz), pb0(nc), ub1(ne, nz), &
        tb1(nc, nz), pb1(nc)
    real(c_double), intent(inout) :: u(ne, nz), th(nc, nz), pi(nc)
    real(c_double), intent(inout) :: pe(ne), f(ne, nz), divf(nc, nz), sdot(nc, nz + 1), &
        p(nc, nz), lnp(nc, nz), t(nc, nz), phi(nc, nz), t0(nz), psi(nc, nz), fth(ne, nz), &
        dvu(nc, nz), dpi(nc), dth(nc, nz)
    integer(i8) :: c, e, a, b
    integer :: k, j, m
    real(dp) :: asum, s, x, tl, w1, gpsi, glnp, tm, r, ff, total, dp_, part, tt, pn, tn

    asum = 0.0_dp
    do c = 1, nc
      asum = asum + area(c)
    end do
    do j = 1, nsub
      ! --- PGF from the current pi, theta ---
      !$omp parallel do collapse(2) private(k, c, x) schedule(static)
      do k = 1, nz
        do c = 1, nc
          x = p_top + sigma(k) * pi(c)
          p(c, k) = x
          lnp(c, k) = log(x)
          t(c, k) = th(c, k) * (x / p0) ** kappa
        end do
      end do
      !$omp end parallel do
      !$omp parallel do private(c, k, tl) schedule(static)
      do c = 1, nc
        phi(c, nz) = phi_s(c) + rd * t(c, nz) * log((p_top + pi(c)) / p(c, nz))
        do k = nz - 1, 1, -1
          tl = 0.5_dp * (t(c, k) + t(c, k + 1))
          phi(c, k) = phi(c, k + 1) + rd * tl * log(p(c, k + 1) / p(c, k))
        end do
      end do
      !$omp end parallel do
      !$omp parallel do private(k, c, s) schedule(static)
      do k = 1, nz
        s = 0.0_dp
        do c = 1, nc
          s = s + t(c, k) * area(c)
        end do
        t0(k) = s / asum
      end do
      !$omp end parallel do
      ! psi and, in the same pass as the C, div u for the damping
      !$omp parallel do collapse(2) private(k, c, m, e, s, x) schedule(static)
      do k = 1, nz
        do c = 1, nc
          psi(c, k) = phi(c, k) + rd * t0(k) * lnp(c, k)
          if (has_nu /= 0) then
            s = 0.0_dp
            do m = 1, maxe
              e = eoc(m, c)
              x = 0.0_dp
              if (e > 0) x = u(e, k)
              s = s + x * div_w(m, c)
            end do
            dvu(c, k) = s
          end if
        end do
      end do
      !$omp end parallel do
      ! --- u forward ---
      w1 = real(j, dp) / real(nsub, dp)
      !$omp parallel do collapse(2) private(k, e, a, b, gpsi, glnp, tm, r) schedule(static)
      do k = 1, nz
        do e = 1, ne
          a = c0(e); b = c1(e)
          gpsi = (psi(b, k) - psi(a, k)) / dc(e)
          glnp = (lnp(b, k) - lnp(a, k)) / dc(e)
          tm = 0.5_dp * ((t(a, k) - t0(k)) + (t(b, k) - t0(k)))
          r = 0.0_dp - (gpsi + (rd * tm) * glnp)
          if (has_nu /= 0) r = r + nu_small(e) * ((dvu(b, k) - dvu(a, k)) / dc(e))
          ! the specified zone is reset after the mass step, as in NumPy
          f(e, k) = u(e, k) + dts * (su(e, k) + r)
        end do
      end do
      !$omp end parallel do
      !$omp parallel do collapse(2) private(k, e) schedule(static)
      do k = 1, nz
        do e = 1, ne
          u(e, k) = f(e, k)
        end do
      end do
      !$omp end parallel do
      ! --- MASS with the new u, old pi and theta ---
      !$omp parallel do private(e) schedule(static)
      do e = 1, ne
        pe(e) = 0.5_dp * (pi(c0(e)) + pi(c1(e)))
      end do
      !$omp end parallel do
      !$omp parallel do collapse(2) private(k, e, ff) schedule(static)
      do k = 1, nz
        do e = 1, ne
          ff = pe(e) * u(e, k)
          f(e, k) = ff
          fth(e, k) = ff * (0.5_dp * (th(c0(e), k) + th(c1(e), k)))
        end do
      end do
      !$omp end parallel do
      ! div F and div(F theta) in one pass, as the C
      !$omp parallel do collapse(2) private(k, c, m, e, s, x, ff, tt) schedule(static)
      do k = 1, nz
        do c = 1, nc
          s = 0.0_dp
          tt = 0.0_dp
          do m = 1, maxe
            e = eoc(m, c)
            x = 0.0_dp
            ff = 0.0_dp
            if (e > 0) then
              x = f(e, k)
              ff = fth(e, k)
            end if
            s = s + x * div_w(m, c)
            tt = tt + ff * div_w(m, c)
          end do
          divf(c, k) = s
          dth(c, k) = tt                                       ! div(F theta) for now
        end do
      end do
      !$omp end parallel do
      !$omp parallel do private(c, k, total, dp_, part) schedule(static)
      do c = 1, nc
        total = 0.0_dp
        do k = 1, nz
          total = total + divf(c, k) * ds(k)
        end do
        dp_ = -total
        dpi(c) = dp_
        part = 0.0_dp
        sdot(c, 1) = (-0.0_dp - sigma_half(1) * dp_) / pi(c)
        do k = 1, nz
          part = part + divf(c, k) * ds(k)
          sdot(c, k + 1) = (-part - sigma_half(k + 1) * dp_) / pi(c)
        end do
      end do
      !$omp end parallel do
      !$omp parallel do collapse(2) private(k, c, tt) schedule(static)
      do k = 1, nz
        do c = 1, nc
          tt = 0.0_dp + ((-(dth(c, k) - th(c, k) * divf(c, k)) / pi(c)) &
                         - vadv(nc, nz, th, sdot, ds, k, c))
          psi(c, k) = th(c, k) + dts * (st(c, k) + tt)        ! new theta
        end do
      end do
      !$omp end parallel do
      !$omp parallel do private(c, pn) schedule(static)
      do c = 1, nc
        pn = pi(c) + dts * (sp(c) + dpi(c))
        if (spec_c(c) /= 0) pn = pb0(c) + w1 * (pb1(c) - pb0(c))
        dpi(c) = pn                                            ! new pi, held
      end do
      !$omp end parallel do
      !$omp parallel do collapse(2) private(k, c, tn) schedule(static)
      do k = 1, nz
        do c = 1, nc
          tn = psi(c, k)
          if (spec_c(c) /= 0) tn = tb0(c, k) + w1 * (tb1(c, k) - tb0(c, k))
          th(c, k) = tn
        end do
      end do
      !$omp end parallel do
      !$omp parallel do private(c) schedule(static)
      do c = 1, nc
        pi(c) = dpi(c)
      end do
      !$omp end parallel do
      !$omp parallel do collapse(2) private(k, e) schedule(static)
      do k = 1, nz
        do e = 1, ne
          if (spec_e(e) /= 0) u(e, k) = ub0(e, k) + w1 * (ub1(e, k) - ub0(e, k))
        end do
      end do
      !$omp end parallel do
    end do
  end subroutine vkf_sigma_small

end module vk_small
