! C entry points of the Voronoi Fortran core (bind(C), called by ctypes).
! Every array argument is a C-contiguous NumPy array: NumPy (nz, n) is
! a(n, nz) here. Index tables arrive 1-based, 0 = padding (fkernels.idx1).
module vk_api
  use, intrinsic :: iso_c_binding
  use vk_kinds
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

end module vk_api
