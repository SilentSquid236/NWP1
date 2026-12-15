! Cell winds from edge normal winds (least squares), and cell vectors back
! to edges: sigma_regional.CellWinds in Fortran (stage V4h).
! NumPy (nz, n) arrays are a(n, nz) here; eoc is 1-based, 0 = padding.
module vk_winds
  use vk_kinds
  implicit none
contains

  ! ue(c,k) = sum_m w_e(m,c) u(eoc(m,c),k); vn the same with w_n.
  subroutine vk_reconstruct(nz, nc, ne, me, eoc, w_e, w_n, u, ue, vn)
    integer, intent(in) :: nz, me
    integer(i8), intent(in) :: nc, ne
    integer(i8), intent(in) :: eoc(me, nc)
    real(dp), intent(in) :: w_e(me, nc), w_n(me, nc), u(ne, nz)
    real(dp), intent(out) :: ue(nc, nz), vn(nc, nz)
    integer(i8) :: c, e
    integer :: k, m
    real(dp) :: se, sn
    !$omp parallel do private(c, e, k, m, se, sn) schedule(static)
    do c = 1, nc
      do k = 1, nz
        se = 0.0_dp; sn = 0.0_dp
        do m = 1, me
          e = eoc(m, c)
          if (e > 0) then
            se = se + u(e, k) * w_e(m, c)
            sn = sn + u(e, k) * w_n(m, c)
          end if
        end do
        ue(c, k) = se; vn(c, k) = sn
      end do
    end do
    !$omp end parallel do
  end subroutine vk_reconstruct

  ! u(e,k) = 0.5 (ve(c0) pe0 + vn(c0) pn0 + ve(c1) pe1 + vn(c1) pn1),
  ! summed left to right as NumPy does.
  subroutine vk_project(nz, nc, ne, c0, c1, pe0, pn0, pe1, pn1, ve, vn, u)
    integer, intent(in) :: nz
    integer(i8), intent(in) :: nc, ne
    integer(i8), intent(in) :: c0(ne), c1(ne)
    real(dp), intent(in) :: pe0(ne), pn0(ne), pe1(ne), pn1(ne)
    real(dp), intent(in) :: ve(nc, nz), vn(nc, nz)
    real(dp), intent(out) :: u(ne, nz)
    integer(i8) :: e
    integer :: k
    !$omp parallel do private(e, k) schedule(static)
    do k = 1, nz
      do e = 1, ne
        u(e, k) = 0.5_dp * (ve(c0(e), k) * pe0(e) + vn(c0(e), k) * pn0(e) &
                            + ve(c1(e), k) * pe1(e) + vn(c1(e), k) * pn1(e))
      end do
    end do
    !$omp end parallel do
  end subroutine vk_project

end module vk_winds
