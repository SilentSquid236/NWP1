! C entry points of the Voronoi Fortran core (bind(C), called by ctypes).
! Every array argument is a C-contiguous NumPy array: NumPy (nz, n) is
! a(n, nz) here. Index tables arrive 1-based, 0 = padding (fkernels.idx1).
module vk_api
  use, intrinsic :: iso_c_binding
  use vk_kinds
  use vk_winds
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

end module vk_api
