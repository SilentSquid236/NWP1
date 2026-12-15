! Production column physics on Voronoi cell columns (stage V4h), followed
! operation for operation from src/dynamics:
!   vk_drag    surface.surface_drag (+ neutral_drag_coefficient,
!              bulk_richardson, stability_function, land_surface.louis_momentum)
!   vk_mixing  turbulence.vertical_mixing (+ richardson, eddy_diffusivity)
! Arrays: NumPy (nz, nc) is a(nc, nz); level 1 is the lid, nz the ground.
! Column pressure: p = p_top + sigma pi, half levels sigma_half (nz + 1).
module vk_physics
  use vk_kinds
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf
  implicit none
  real(dp), parameter :: von_karman = 0.4_dp
  real(dp) :: louis_b = -1.0_dp, louis_d = -1.0_dp, &
              louis_cm = -1.0_dp, louis_ch = -1.0_dp
  integer, parameter :: stab_none = 0, stab_cutoff = 1, stab_louis = 2
contains

  ! T at full levels and the half-level pressures of one column.
  pure subroutine column_tp(nz, sigma, sigma_half, p_top, pi, theta, p, ph, t)
    integer, intent(in) :: nz
    real(dp), intent(in) :: sigma(nz), sigma_half(nz + 1), p_top, pi, theta(nz)
    real(dp), intent(out) :: p(nz), ph(nz + 1), t(nz)
    integer :: k
    do k = 1, nz
      p(k) = p_top + sigma(k) * pi
      t(k) = theta(k) * (p(k) / p0) ** kappa
    end do
    do k = 1, nz + 1
      ph(k) = p_top + sigma_half(k) * pi
    end do
  end subroutine column_tp

  ! surface_drag: tendencies on the lowest level only (others untouched,
  ! callers zero them). theta_s used when has_ts /= 0.
  subroutine vk_drag(nz, nc, sigma, sigma_half, p_top, stability, has_ts, &
                     z0, theta_s, ri_crit, ue, vn, theta, pi, due, dvn)
    integer, intent(in) :: nz, stability, has_ts
    integer(i8), intent(in) :: nc
    real(dp), intent(in) :: sigma(nz), sigma_half(nz + 1), p_top, ri_crit
    real(dp), intent(in) :: z0(nc), theta_s(nc), pi(nc)
    real(dp), intent(in) :: ue(nc, nz), vn(nc, nz), theta(nc, nz)
    real(dp), intent(inout) :: due(nc, nz), dvn(nc, nz)
    integer(i8) :: c
    integer :: k
    real(dp) :: p(nz), ph(nz + 1), t(nz), th(nz)
    real(dp) :: z1, dz1, u1, v1, speed, z1m, cd_n, ri_b, f, cd, speed2, pos, neg
    !$omp parallel do private(c, k, p, ph, t, th, z1, dz1, u1, v1, speed, z1m, &
    !$omp   cd_n, ri_b, f, cd, speed2, pos, neg) schedule(static)
    do c = 1, nc
      do k = 1, nz
        th(k) = theta(c, k)
      end do
      call column_tp(nz, sigma, sigma_half, p_top, pi(c), th, p, ph, t)
      z1 = rd * t(nz) / grav * log(ph(nz + 1) / p(nz))
      dz1 = rd * t(nz) / grav * log(ph(nz + 1) / ph(nz))
      u1 = ue(c, nz); v1 = vn(c, nz)
      speed = sqrt(u1 ** 2 + v1 ** 2)
      z1m = max(z1, 2.0_dp * z0(c))
      cd_n = (von_karman / log(z1m / z0(c))) ** 2
      f = 1.0_dp
      if (has_ts /= 0) then
        speed2 = max(u1 ** 2 + v1 ** 2, 0.01_dp)
        ri_b = (grav * z1 * (th(nz) - theta_s(c))) / (th(nz) * speed2)
        if (stability == stab_louis) then
          pos = max(ri_b, 0.0_dp)
          neg = min(ri_b, 0.0_dp)
          if (ri_b >= 0.0_dp) then
            f = 1.0_dp / (1.0_dp + 2.0_dp * louis_b * pos / sqrt(1.0_dp + louis_d * pos))
          else
            f = 1.0_dp - 2.0_dp * louis_b * neg / (1.0_dp + 3.0_dp * louis_b * louis_cm &
                                                   * cd_n * sqrt(-neg * (z1m / z0(c))))
          end if
        else
          if (ri_b < 0.0_dp) then
            f = min(1.0_dp + 10.0_dp * abs(ri_b), 4.0_dp)
          else if (ri_b < ri_crit) then
            f = (1.0_dp - ri_b / ri_crit) ** 2
          else
            f = 0.0_dp
          end if
        end if
      end if
      cd = cd_n * f
      due(c, nz) = due(c, nz) + (-cd * speed * u1 / dz1)
      dvn(c, nz) = dvn(c, nz) + (-cd * speed * v1 / dz1)
    end do
    !$omp end parallel do
  end subroutine vk_drag

  ! vertical_mixing: tendencies of u, v and theta added to due, dvn, dth.
  subroutine vk_mixing(nz, nc, sigma, sigma_half, p_top, ri_crit, k_max, mlen, &
                       ue, vn, theta, pi, due, dvn, dth)
    integer, intent(in) :: nz
    integer(i8), intent(in) :: nc
    real(dp), intent(in) :: sigma(nz), sigma_half(nz + 1), p_top, ri_crit, k_max, mlen
    real(dp), intent(in) :: pi(nc), ue(nc, nz), vn(nc, nz), theta(nc, nz)
    real(dp), intent(inout) :: due(nc, nz), dvn(nc, nz), dth(nc, nz)
    integer(i8) :: c
    integer :: k
    real(dp) :: p(nz), ph(nz + 1), t(nz), th(nz), u(nz), v(nz)
    real(dp) :: dz(nz - 1), kk(nz - 1), th_half, n2, du, dv, s2, ri, f, s, inf
    inf = ieee_value(1.0_dp, ieee_positive_inf)
    !$omp parallel do private(c, k, p, ph, t, th, u, v, dz, kk, th_half, n2, du, &
    !$omp   dv, s2, ri, f, s) schedule(static)
    do c = 1, nc
      do k = 1, nz
        th(k) = theta(c, k); u(k) = ue(c, k); v(k) = vn(c, k)
      end do
      call column_tp(nz, sigma, sigma_half, p_top, pi(c), th, p, ph, t)
      do k = 1, nz - 1
        dz(k) = rd * (0.5_dp * (t(k) + t(k + 1))) / grav * log(p(k + 1) / p(k))
        dz(k) = max(abs(dz(k)), 1.0_dp)
        th_half = 0.5_dp * (th(k) + th(k + 1))
        n2 = -(grav / th_half) * (th(k + 1) - th(k)) / dz(k)
        du = (u(k + 1) - u(k)) / dz(k)
        dv = (v(k + 1) - v(k)) / dz(k)
        s2 = du ** 2 + dv ** 2
        if (s2 > 1.0e-12_dp) then
          ri = n2 / s2
        else
          ri = inf
        end if
        s = sqrt(max(s2, 0.0_dp))
        if (ri <= 0.0_dp) then
          f = 1.0_dp
        else if (ri < ri_crit) then
          f = (1.0_dp - ri / ri_crit) ** 2
        else
          f = 0.0_dp
        end if
        kk(k) = min(max(mlen ** 2 * s * f, 0.0_dp), k_max)
      end do
      call mix_column(nz, nc, c, kk, dz, u, due)
      call mix_column(nz, nc, c, kk, dz, v, dvn)
      call mix_column(nz, nc, c, kk, dz, th, dth)
    end do
    !$omp end parallel do
  end subroutine vk_mixing

  ! The flux divergence of one column, added to out(cc, :) (vertical_mixing's
  ! mix(): zero flux through lid and ground). Arguments explicit, never by
  ! host association, so OpenMP-private arrays are the ones read.
  pure subroutine mix_column(nz, nc, cc, kk, dz, a, out)
    integer, intent(in) :: nz
    integer(i8), intent(in) :: nc, cc
    real(dp), intent(in) :: kk(nz - 1), dz(nz - 1), a(nz)
    real(dp), intent(inout) :: out(nc, nz)
    real(dp) :: flux(nz - 1)
    integer :: j
    do j = 1, nz - 1
      flux(j) = kk(j) * (a(j + 1) - a(j)) / dz(j)
    end do
    out(cc, 1) = out(cc, 1) + flux(1) / dz(1)
    do j = 2, nz - 1
      out(cc, j) = out(cc, j) + (flux(j) - flux(j - 1)) / (0.5_dp * (dz(j) + dz(j - 1)))
    end do
    out(cc, nz) = out(cc, nz) + (-flux(nz - 1) / dz(nz - 1))
  end subroutine mix_column

end module vk_physics
