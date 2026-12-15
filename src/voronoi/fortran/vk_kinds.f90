! Kinds and physical constants for the Voronoi Fortran core.
! Constants are set at run time from src/dynamics/constants.py
! (fkernels.set_constants -> vkf_constants), never typed here, so the
! Fortran cannot drift from the Python.
module vk_kinds
  use, intrinsic :: iso_c_binding, only: c_double, c_int64_t, c_int, c_int8_t
  implicit none
  integer, parameter :: dp = c_double
  integer, parameter :: i8 = c_int64_t
  real(dp) :: rd = -1.0_dp, p0 = -1.0_dp, kappa = -1.0_dp, &
              grav = -1.0_dp, cp = -1.0_dp
end module vk_kinds
