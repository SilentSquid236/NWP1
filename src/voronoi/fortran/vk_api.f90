! C entry points of the Voronoi Fortran core (bind(C), called by ctypes).
! Every array argument is a C-contiguous NumPy array: NumPy (nz, n) is
! a(n, nz) here. Index tables arrive 1-based, 0 = padding (fkernels.idx1).
module vk_api
  use, intrinsic :: iso_c_binding
  use vk_kinds
  use vk_winds
  use vk_physics
  !$ use omp_lib
  implicit none
contains

  integer(c_int) function vkf_version() bind(C, name="vkf_version")
    vkf_version = 1
  end function vkf_version

  ! n > 0 sets the OpenMP thread count; returns the count in effect.
  integer(c_int) function vkf_set_threads(n) bind(C, name="vkf_set_threads")
    integer(c_int), value :: n
    vkf_set_threads = 1
    !$ if (n > 0) call omp_set_num_threads(int(n))
    !$ vkf_set_threads = int(omp_get_max_threads(), c_int)
  end function vkf_set_threads

  subroutine vkf_constants(rd_, p0_, kappa_, g_, cp_) bind(C, name="vkf_constants")
    real(c_double), value :: rd_, p0_, kappa_, g_, cp_
    rd = rd_; p0 = p0_; kappa = kappa_; grav = g_; cp = cp_
  end subroutine vkf_constants

  subroutine vkf_reconstruct(nz, nc, ne, me, eoc, w_e, w_n, u, ue, vn) &
      bind(C, name="vkf_reconstruct")
    integer(c_int), value :: nz, me
    integer(c_int64_t), value :: nc, ne
    integer(c_int64_t), intent(in) :: eoc(me, nc)
    real(c_double), intent(in) :: w_e(me, nc), w_n(me, nc), u(ne, nz)
    real(c_double), intent(out) :: ue(nc, nz), vn(nc, nz)
    call vk_reconstruct(int(nz), nc, ne, int(me), eoc, w_e, w_n, u, ue, vn)
  end subroutine vkf_reconstruct

  subroutine vkf_project(nz, nc, ne, c0, c1, pe0, pn0, pe1, pn1, ve, vn, u) &
      bind(C, name="vkf_project")
    integer(c_int), value :: nz
    integer(c_int64_t), value :: nc, ne
    integer(c_int64_t), intent(in) :: c0(ne), c1(ne)
    real(c_double), intent(in) :: pe0(ne), pn0(ne), pe1(ne), pn1(ne)
    real(c_double), intent(in) :: ve(nc, nz), vn(nc, nz)
    real(c_double), intent(out) :: u(ne, nz)
    call vk_project(int(nz), nc, ne, c0, c1, pe0, pn0, pe1, pn1, ve, vn, u)
  end subroutine vkf_project

  subroutine vkf_louis_constants(b, d, cm, ch) bind(C, name="vkf_louis_constants")
    real(c_double), value :: b, d, cm, ch
    louis_b = b; louis_d = d; louis_cm = cm; louis_ch = ch
  end subroutine vkf_louis_constants

  subroutine vkf_drag(nz, nc, sigma, sigma_half, p_top, stability, has_ts, z0, &
                      theta_s, ri_crit, ue, vn, theta, pi, due, dvn) bind(C, name="vkf_drag")
    integer(c_int), value :: nz, stability, has_ts
    integer(c_int64_t), value :: nc
    real(c_double), value :: p_top, ri_crit
    real(c_double), intent(in) :: sigma(nz), sigma_half(nz + 1), z0(nc), theta_s(nc), pi(nc)
    real(c_double), intent(in) :: ue(nc, nz), vn(nc, nz), theta(nc, nz)
    real(c_double), intent(inout) :: due(nc, nz), dvn(nc, nz)
    call vk_drag(int(nz), nc, sigma, sigma_half, p_top, int(stability), int(has_ts), &
                 z0, theta_s, ri_crit, ue, vn, theta, pi, due, dvn)
  end subroutine vkf_drag

  subroutine vkf_mixing(nz, nc, sigma, sigma_half, p_top, ri_crit, k_max, mlen, &
                        ue, vn, theta, pi, due, dvn, dth) bind(C, name="vkf_mixing")
    integer(c_int), value :: nz
    integer(c_int64_t), value :: nc
    real(c_double), value :: p_top, ri_crit, k_max, mlen
    real(c_double), intent(in) :: sigma(nz), sigma_half(nz + 1), pi(nc)
    real(c_double), intent(in) :: ue(nc, nz), vn(nc, nz), theta(nc, nz)
    real(c_double), intent(inout) :: due(nc, nz), dvn(nc, nz), dth(nc, nz)
    call vk_mixing(int(nz), nc, sigma, sigma_half, p_top, ri_crit, k_max, mlen, &
                   ue, vn, theta, pi, due, dvn, dth)
  end subroutine vkf_mixing

  subroutine vkf_land_constants(sigma_sb_, eps_g_, u_min_) bind(C, name="vkf_land_constants")
    real(c_double), value :: sigma_sb_, eps_g_, u_min_
    sigma_sb = sigma_sb_; eps_g = eps_g_; u_min = u_min_
  end subroutine vkf_land_constants

  subroutine vkf_land_surface(nz, nc, sigma, sigma_half, dsigma, p_top, land, z0, c_g, &
      albedo, ef, eps_a, long_tail, omega, sw, u1, v1, pi, dt, theta, tg, t2, theta_g) &
      bind(C, name="vkf_land_surface")
    integer(c_int), value :: nz, long_tail
    integer(c_int64_t), value :: nc
    real(c_double), value :: p_top, c_g, albedo, ef, eps_a, omega, dt
    real(c_double), intent(in) :: sigma(nz), sigma_half(nz + 1), dsigma(nz)
    integer(c_int8_t), intent(in) :: land(nc)
    real(c_double), intent(in) :: z0(nc), sw(nc), u1(nc), v1(nc), pi(nc), t2(nc)
    real(c_double), intent(inout) :: theta(nc, nz), tg(nc)
    real(c_double), intent(out) :: theta_g(nc)
    call vk_land_surface(int(nz), nc, sigma, sigma_half, dsigma, p_top, land, z0, c_g, &
        albedo, ef, eps_a, int(long_tail), omega, sw, u1, v1, pi, dt, theta, tg, t2, theta_g)
  end subroutine vkf_land_surface

  subroutine vkf_pav(nz, nc, dsigma, tol, pi, theta, u, v) bind(C, name="vkf_pav")
    integer(c_int), value :: nz
    integer(c_int64_t), value :: nc
    real(c_double), value :: tol
    real(c_double), intent(in) :: dsigma(nz), pi(nc)
    real(c_double), intent(inout) :: theta(nc, nz), u(nc, nz), v(nc, nz)
    call vk_pav(int(nz), nc, dsigma, tol, pi, theta, u, v)
  end subroutine vkf_pav

  subroutine vkf_relax(n, nz, rate, w, a, x, xb, out) bind(C, name="vkf_relax")
    integer(c_int64_t), value :: n
    integer(c_int), value :: nz
    real(c_double), value :: rate
    real(c_double), intent(in) :: w(n), a(n, nz), x(n, nz), xb(n, nz)
    real(c_double), intent(out) :: out(n, nz)
    call vk_relax(n, int(nz), rate, w, a, x, xb, out)
  end subroutine vkf_relax

  subroutine vkf_spec(n, nz, mask, x, xb, out) bind(C, name="vkf_spec")
    integer(c_int64_t), value :: n
    integer(c_int), value :: nz
    integer(c_int8_t), intent(in) :: mask(n)
    real(c_double), intent(in) :: x(n, nz), xb(n, nz)
    real(c_double), intent(out) :: out(n, nz)
    call vk_spec(n, int(nz), mask, x, xb, out)
  end subroutine vkf_spec

  subroutine vkf_sponge(n, nz, s, a, x, xref, out) bind(C, name="vkf_sponge")
    integer(c_int64_t), value :: n
    integer(c_int), value :: nz
    real(c_double), intent(in) :: s(nz), a(n, nz), x(n, nz), xref(n, nz)
    real(c_double), intent(out) :: out(n, nz)
    call vk_sponge(n, int(nz), s, a, x, xref, out)
  end subroutine vkf_sponge

end module vk_api
