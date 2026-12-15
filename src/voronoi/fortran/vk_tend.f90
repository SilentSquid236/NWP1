! Stage V4i: the adiabatic tendency of the Voronoi sigma core
! (sigma_core.VoronoiSigma.tendencies), translated loop for loop from
! vk_sigma_tend in voronoi_kernels.c, same order of operations, so it can
! match the C to the last bit. NumPy (nz, n) arrays are a(n, nz) here.
! Index tables are 1-based; 0 marks padding (eoc: a missing edge of a cell;
! v0, v1: a missing vertex), where the C tests "index >= n".
! mode bits: 1 PGF, 2 MASS, 4 SLOW (7 = the whole tendency).
! The entry point is bind(C) itself (called by fsigma.FSigmaTendency).
module vk_tend
  use, intrinsic :: iso_c_binding
  use vk_kinds
  implicit none
contains

  ! sigma.vertical_advection at level k of column i (the C vadv_point).
  pure real(dp) function vadv(n, nz, a, sd, ds, k, i)
    integer(i8), intent(in) :: n, i
    integer, intent(in) :: nz, k
    real(dp), intent(in) :: a(n, nz), sd(n, nz + 1), ds(nz)
    real(dp) :: ah_lo, ah_hi, f_lo, f_hi, dflux, dsd
    if (k == 1) then
      ah_lo = a(i, 1)
    else
      ah_lo = 0.5_dp * (a(i, k - 1) + a(i, k))
    end if
    if (k == nz) then
      ah_hi = a(i, k)
    else
      ah_hi = 0.5_dp * (a(i, k) + a(i, k + 1))
    end if
    f_lo = sd(i, k) * ah_lo
    f_hi = sd(i, k + 1) * ah_hi
    dflux = (f_hi - f_lo) / ds(k)
    dsd = (sd(i, k + 1) - sd(i, k)) / ds(k)
    vadv = dflux - a(i, k) * dsd
  end function vadv

  ! dst(c, k) = sum_j src(eoc(j, c), k) div_w(j, c)  (cell divergence)
  subroutine cell_div(nz, nc, ne, maxe, eoc, div_w, src, dst)
    integer, intent(in) :: nz, maxe
    integer(i8), intent(in) :: nc, ne
    integer(i8), intent(in) :: eoc(maxe, nc)
    real(dp), intent(in) :: div_w(maxe, nc), src(ne, nz)
    real(dp), intent(out) :: dst(nc, nz)
    integer(i8) :: c, e
    integer :: k, j
    real(dp) :: s, x
    !$omp parallel do collapse(2) private(k, c, j, e, s, x) schedule(static)
    do k = 1, nz
      do c = 1, nc
        s = 0.0_dp
        do j = 1, maxe
          e = eoc(j, c)
          if (e > 0) then
            x = src(e, k)
          else
            x = 0.0_dp
          end if
          s = s + x * div_w(j, c)
        end do
        dst(c, k) = s
      end do
    end do
    !$omp end parallel do
  end subroutine cell_div

  subroutine vkf_sigma_tend(nz, nc, ne, nv, maxe, maxn, &
      c0, c1, v0, v1, vmissing, eoc, div_w, ke_w, eov, curl_w, cov, c2v_w, eoe, w, &
      dc, dv, area, fv, phi_s, nu_e, nu_c, sigma, sigma_half, ds, p_top, hyper, &
      mode_theta, mode, u, theta, pi, du, dth, dpi, &
      pe, f, divf, sdot, p, lnp, t, phi, t0, lnpbar, piv, q, qe, kin, sdot_e, fth, &
      wc1, wc2, we1, we2, wv1) bind(C, name="vkf_sigma_tend")
    integer(c_int), value :: nz, maxe, maxn, hyper, mode_theta, mode
    integer(c_int64_t), value :: nc, ne, nv
    real(c_double), value :: p_top
    integer(c_int64_t), intent(in) :: c0(ne), c1(ne), v0(ne), v1(ne), eoc(maxe, nc), &
        eov(3, nv), cov(3, nv), eoe(maxn, ne)
    integer(c_int8_t), intent(in) :: vmissing(ne)
    real(c_double), intent(in) :: div_w(maxe, nc), ke_w(maxe, nc), curl_w(3, nv), &
        c2v_w(3, nv), w(maxn, ne), dc(ne), dv(ne), area(nc), fv(nv), phi_s(nc), &
        nu_e(ne), nu_c(nc), sigma(nz), sigma_half(nz + 1), ds(nz)
    real(c_double), intent(in) :: u(ne, nz), theta(nc, nz), pi(nc)
    real(c_double), intent(out) :: du(ne, nz), dth(nc, nz), dpi(nc)
    real(c_double), intent(inout) :: pe(ne), f(ne, nz), divf(nc, nz), sdot(nc, nz + 1), &
        p(nc, nz), lnp(nc, nz), t(nc, nz), phi(nc, nz), t0(nz), lnpbar(nz), piv(nv), &
        q(nv, nz), qe(ne, nz), kin(nc, nz), sdot_e(ne, nz + 1), fth(ne, nz), &
        wc1(nc, nz), wc2(nc, nz), we1(ne, nz), we2(ne, nz), wv1(nv, nz)
    logical :: pgf, mass, slow
    integer(i8) :: c, e, v, a, b, m
    integer :: k, j, lo, hi, mid, pass
    real(dp) :: asum, s, kk, x, ue, total, dp_, part, tl, gpsi, glnp, tm, r, qk, gk, &
                aa, bb, cu, tr, slope, th, mbar, ff

    pgf = iand(mode, 1) /= 0
    mass = iand(mode, 2) /= 0
    slow = iand(mode, 4) /= 0
    asum = 0.0_dp
    do c = 1, nc
      asum = asum + area(c)
    end do

    ! 1. pi at edges; mass flux F = pi_e u
    !$omp parallel do private(e) schedule(static)
    do e = 1, ne
      pe(e) = 0.5_dp * (pi(c0(e)) + pi(c1(e)))
    end do
    !$omp end parallel do
    !$omp parallel do collapse(2) private(k, e) schedule(static)
    do k = 1, nz
      do e = 1, ne
        f(e, k) = pe(e) * u(e, k)
      end do
    end do
    !$omp end parallel do

    ! 2. divF; kinetic energy; pressure, ln p, T
    !$omp parallel do collapse(2) private(k, c, j, e, s, kk, ff, ue, x) schedule(static)
    do k = 1, nz
      do c = 1, nc
        s = 0.0_dp
        kk = 0.0_dp
        do j = 1, maxe
          e = eoc(j, c)
          if (e > 0) then
            ff = f(e, k); ue = u(e, k)
          else
            ff = 0.0_dp; ue = 0.0_dp
          end if
          s = s + ff * div_w(j, c)
          kk = kk + (ue * ue) * ke_w(j, c)
        end do
        divf(c, k) = s
        kin(c, k) = kk
        x = p_top + sigma(k) * pi(c)
        p(c, k) = x
        lnp(c, k) = log(x)
        t(c, k) = theta(c, k) * (x / p0) ** kappa
      end do
    end do
    !$omp end parallel do

    ! 3. columns: dpi, sigma-dot (nz + 1 half levels), geopotential
    !$omp parallel do private(c, k, total, dp_, part, tl) schedule(static)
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
      if (pgf) then
        phi(c, nz) = phi_s(c) + rd * t(c, nz) * log((p_top + pi(c)) / p(c, nz))
        do k = nz - 1, 1, -1
          tl = 0.5_dp * (t(c, k) + t(c, k + 1))
          phi(c, k) = phi(c, k + 1) + rd * tl * log(p(c, k + 1) / p(c, k))
        end do
      end if
    end do
    !$omp end parallel do

    ! 4. level means (area-weighted) of T and ln p
    !$omp parallel do private(k, c, s, x) schedule(static)
    do k = 1, nz
      s = 0.0_dp
      x = 0.0_dp
      do c = 1, nc
        s = s + t(c, k) * area(c)
        x = x + lnp(c, k) * area(c)
      end do
      t0(k) = s / asum
      lnpbar(k) = x / asum
    end do
    !$omp end parallel do

    ! 5. psi = phi + R T0 ln p into wc1; pi at vertices
    if (pgf) then
      !$omp parallel do collapse(2) private(k, c) schedule(static)
      do k = 1, nz
        do c = 1, nc
          wc1(c, k) = phi(c, k) + rd * t0(k) * lnp(c, k)
        end do
      end do
      !$omp end parallel do
    end if
    if (slow) then
      !$omp parallel do private(v) schedule(static)
      do v = 1, nv
        piv(v) = pi(cov(1, v)) * c2v_w(1, v) + pi(cov(2, v)) * c2v_w(2, v) &
                 + pi(cov(3, v)) * c2v_w(3, v)
      end do
      !$omp end parallel do
      ! 6. potential vorticity at vertices
      !$omp parallel do collapse(2) private(k, v, cu) schedule(static)
      do k = 1, nz
        do v = 1, nv
          cu = u(eov(1, v), k) * curl_w(1, v) + u(eov(2, v), k) * curl_w(2, v) &
               + u(eov(3, v), k) * curl_w(3, v)
          q(v, k) = (cu + fv(v)) / piv(v)
        end do
      end do
      !$omp end parallel do
    end if

    ! 7. edges: qe, theta flux; sigma-dot at edges
    !$omp parallel do collapse(2) private(k, e, aa, bb) schedule(static)
    do k = 1, nz
      do e = 1, ne
        if (slow) then
          aa = 0.0_dp; bb = 0.0_dp
          if (v0(e) > 0) aa = q(v0(e), k)
          if (v1(e) > 0) bb = q(v1(e), k)
          qe(e, k) = 0.5_dp * (aa + bb)
        end if
        fth(e, k) = f(e, k) * (0.5_dp * (theta(c0(e), k) + theta(c1(e), k)))
      end do
    end do
    !$omp end parallel do
    if (slow) then
      !$omp parallel do collapse(2) private(k, e) schedule(static)
      do k = 1, nz + 1
        do e = 1, ne
          sdot_e(e, k) = 0.5_dp * (sdot(c0(e), k) + sdot(c1(e), k))
        end do
      end do
      !$omp end parallel do
    end if

    ! 8. du: PV flux - grad K + PGF - vertical advection
    !$omp parallel do collapse(2) private(k, e, a, b, r, gpsi, glnp, tm, qk, s, j, m, gk) &
    !$omp   schedule(static)
    do k = 1, nz
      do e = 1, ne
        a = c0(e); b = c1(e)
        r = 0.0_dp
        if (pgf) then
          gpsi = (wc1(b, k) - wc1(a, k)) / dc(e)
          glnp = (lnp(b, k) - lnp(a, k)) / dc(e)
          tm = 0.5_dp * ((t(a, k) - t0(k)) + (t(b, k) - t0(k)))
          r = r - (gpsi + (rd * tm) * glnp)
        end if
        if (slow) then
          qk = qe(e, k)
          s = 0.0_dp
          do j = 1, maxn
            m = eoe(j, e)
            s = s + (w(j, e) * f(m, k)) * (0.5_dp * (qk + qe(m, k)))
          end do
          gk = (kin(b, k) - kin(a, k)) / dc(e)
          r = r + ((s - gk) - vadv(ne, nz, u, sdot_e, ds, k, e))
        end if
        du(e, k) = r
      end do
    end do
    !$omp end parallel do

    ! 9. dtheta: flux form horizontally, then vertical advection
    if (mass) then
      ! the theta-flux divergence summed in the same pass, as the C
      !$omp parallel do collapse(2) private(k, c, j, e, s, x) schedule(static)
      do k = 1, nz
        do c = 1, nc
          s = 0.0_dp
          do j = 1, maxe
            e = eoc(j, c)
            x = 0.0_dp
            if (e > 0) x = fth(e, k)
            s = s + x * div_w(j, c)
          end do
          dth(c, k) = 0.0_dp + ((-(s - theta(c, k) * divf(c, k)) / pi(c)) &
                                - vadv(nc, nz, theta, sdot, ds, k, c))
        end do
      end do
      !$omp end parallel do
    else
      dth = 0.0_dp
      dpi = 0.0_dp
    end if

    if (hyper /= 0 .and. slow) then
      ! 10. del^4 on u: L = grad(div u) + rot(curl u), twice
      do pass = 1, 2
        if (pass == 1) then
          call edge_laplacian(u, we1)
        else
          call edge_laplacian(we1, we2)
        end if
      end do
      !$omp parallel do collapse(2) private(k, e) schedule(static)
      do k = 1, nz
        do e = 1, ne
          du(e, k) = du(e, k) - nu_e(e) * we2(e, k)
        end do
      end do
      !$omp end parallel do
      ! 11. del^4 on theta minus its reference
      !$omp parallel do collapse(2) private(k, c, th, x, tr, lo, hi, mid, slope) &
      !$omp   schedule(static)
      do k = 1, nz
        do c = 1, nc
          th = theta(c, k)
          if (mode_theta == 1) then
            wc1(c, k) = th
          else
            x = lnp(c, k)
            if (x <= lnpbar(1)) then
              tr = t0(1)
            else if (x >= lnpbar(nz)) then
              tr = t0(nz)
            else
              lo = 1; hi = nz
              do while (hi - lo > 1)
                mid = ((lo - 1) + (hi - 1)) / 2 + 1     ! the C's mid, 0-based
                if (lnpbar(mid) <= x) then
                  lo = mid
                else
                  hi = mid
                end if
              end do
              slope = (t0(hi) - t0(lo)) / (lnpbar(hi) - lnpbar(lo))
              tr = slope * (x - lnpbar(lo)) + t0(lo)
            end if
            wc1(c, k) = th - tr * (p0 / p(c, k)) ** kappa
          end if
        end do
      end do
      !$omp end parallel do
      if (mode_theta == 1) then
        !$omp parallel do private(k, c, s, mbar) schedule(static)
        do k = 1, nz
          s = 0.0_dp
          do c = 1, nc
            s = s + wc1(c, k)
          end do
          mbar = s / real(nc, dp)
          do c = 1, nc
            wc1(c, k) = wc1(c, k) - mbar
          end do
        end do
        !$omp end parallel do
      end if
      call cell_laplacian(wc1, wc2)
      call cell_laplacian(wc2, wc1)
      !$omp parallel do collapse(2) private(k, c) schedule(static)
      do k = 1, nz
        do c = 1, nc
          dth(c, k) = dth(c, k) - nu_c(c) * wc1(c, k)
        end do
      end do
      !$omp end parallel do
    end if

  contains

    ! dst = grad(div src) + rot(curl src) on edges (one pass of step 10).
    ! Arrays are explicit arguments; host-associated ones (wc2, wv1 and the
    ! tables) are shared work, never private, so OpenMP sees them correctly.
    subroutine edge_laplacian(src, dst)
      real(dp), intent(in) :: src(ne, nz)
      real(dp), intent(out) :: dst(ne, nz)
      integer(i8) :: ee, vv
      integer :: kk_
      real(dp) :: g, rr, a_, b_
      call cell_div(int(nz), nc, ne, int(maxe), eoc, div_w, src, wc2)
      !$omp parallel do collapse(2) private(kk_, vv) schedule(static)
      do kk_ = 1, nz
        do vv = 1, nv
          wv1(vv, kk_) = src(eov(1, vv), kk_) * curl_w(1, vv) &
                         + src(eov(2, vv), kk_) * curl_w(2, vv) &
                         + src(eov(3, vv), kk_) * curl_w(3, vv)
        end do
      end do
      !$omp end parallel do
      !$omp parallel do collapse(2) private(kk_, ee, g, rr, a_, b_) schedule(static)
      do kk_ = 1, nz
        do ee = 1, ne
          g = (wc2(c1(ee), kk_) - wc2(c0(ee), kk_)) / dc(ee)
          rr = 0.0_dp
          if (vmissing(ee) == 0) then
            a_ = 0.0_dp; b_ = 0.0_dp
            if (v0(ee) > 0) a_ = wv1(v0(ee), kk_)
            if (v1(ee) > 0) b_ = wv1(v1(ee), kk_)
            rr = -(b_ - a_) / dv(ee)
          end if
          dst(ee, kk_) = g + rr
        end do
      end do
      !$omp end parallel do
    end subroutine edge_laplacian

    ! dst = div(grad src) on cells (one pass of step 11), via we1.
    subroutine cell_laplacian(src, dst)
      real(dp), intent(in) :: src(nc, nz)
      real(dp), intent(out) :: dst(nc, nz)
      integer(i8) :: ee
      integer :: kk_
      !$omp parallel do collapse(2) private(kk_, ee) schedule(static)
      do kk_ = 1, nz
        do ee = 1, ne
          we1(ee, kk_) = (src(c1(ee), kk_) - src(c0(ee), kk_)) / dc(ee)
        end do
      end do
      !$omp end parallel do
      call cell_div(int(nz), nc, ne, int(maxe), eoc, div_w, we1, dst)
    end subroutine cell_laplacian

  end subroutine vkf_sigma_tend

end module vk_tend
