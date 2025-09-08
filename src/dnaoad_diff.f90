module dnaoad_diff
  use types, only: dp
  use dualzn_real
  implicit none
  private

  public :: eval, gradient, hessian, valgradhess

  abstract interface
     function fun_d(x) result(y)
       import dualzn
       type(dualzn), intent(in), dimension(:) :: x
       type(dualzn) :: y
     end function fun_d
  end interface

contains
  subroutine eval(proc, x, n, val)
    procedure(fun_d) :: proc
    integer, intent(in) :: n
    real(dp), intent(in) :: x(:)
    real(dp), intent(out) :: val

    type(dualzn) :: x_d(n)
    integer :: i

    call init(x_d, 0)
    x_d = x
    val = get_val(proc(x_d), 0)
  end subroutine eval

  subroutine gradient(proc, x, n, grad)
    procedure(fun_d) :: proc
    integer, intent(in) :: n
    real(dp), intent(in) :: x(:)
    real(dp), dimension(n) :: grad

    real(dp), dimension(n) :: ei
    integer :: i

    do i = 1, n
      ei = 0
      ei(i) = 1
      call d1fscalar(proc, ei, x, grad(i))
    end do
  end subroutine gradient

  subroutine hessian(proc, x, n, hmat)
    procedure(fun_d) :: proc
    integer, intent(in) :: n
    real(dp), intent(in) :: x(:)
    real(dp), intent(out) :: hmat(:, :)

    real(dp), dimension(n) :: ei, ej
    integer :: i, j

    hmat = 0.0_dp

    do i = 1, n
      ei = 0
      ei(i) = 1
      call d2fscalar_vv(proc, ei, x, hmat(i, i))
    end do

    do i = 1, n
      ei = 0
      ei(i) = 1
      do j= i + 1, n
        ej = 0
        ej(j) = 1
        call d2fscalar_vv(proc, ei + ej, x, hmat(i, j))
        hmat(i, j) = 0.5_dp * (hmat(i, j) - hmat(i, i) - hmat(j, j))
        hmat(j,i) = hmat(i,j)
      end do
    end do
  end subroutine hessian

  subroutine valgradhess(proc, x, n, val, grad, hmat)
    procedure(fun_d) :: proc
    integer, intent(in) :: n
    real(dp), intent(in) :: x(:)
    real(dp), intent(out) :: val, grad(:), hmat(:, :)

    real(dp), dimension(0:3) :: buffer
    real(dp), dimension(n) :: ei, ej
    integer :: i, j

    hmat = 0.0_dp

    do i = 1, n
      ei = 0
      ei(i) = 1
      call dnfscalar_vv(proc, ei, x, 2, buffer)
      val = buffer(0)
      grad(i) = buffer(1)
      hmat(i, i) = buffer(2)
    end do

    do i = 1, n
      ei = 0
      ei(i) = 1
      do j= i + 1, n
        ej = 0
        ej(j) = 1
        call d2fscalar_vv(proc, ei + ej, x, hmat(i, j))
        hmat(i, j) = 0.5_dp * (hmat(i, j) - hmat(i, i) - hmat(j, j))
        hmat(j,i) = hmat(i,j)
      end do
    end do

  end subroutine valgradhess

  !First-order directional derivative of a scalar function along vector
  !v, evaluated at point q
  subroutine d1fscalar(proc, v, x, y)
    procedure(fun_d) :: proc
    real(dp), intent(in), dimension(:) :: v, x
    real(dp), intent(out) :: y
    type(dualzn) :: e

    call init(e, 1)
    e%f(1) = 1.0_dp
    y = get_val(proc(x + e * v), 1)
  end subroutine d1fscalar

  ! Second-order directional derivative of a scalar function along vector
  ! v, evaluated at point x
  subroutine d2fscalar_vv(proc, v, x, y)
    procedure(fun_d) :: proc
    real(dp), intent(in) :: v(:), x(:)
    real(dp), intent(out) :: y
    type(dualzn) :: e

    call init(e, 2)
    e%f(1) = 1.0_dp

    y = get_val(proc(x + e * v), 2)
  end subroutine d2fscalar_vv

  ! n-th directional derivative of a scalar function along vector
  ! v, evaluated at point x
  subroutine dnfscalar_vv(proc, v, x, order, y)
    procedure(fun_d) :: proc
    integer, intent(in) :: order
    real(dp), intent(in) :: v(:), x(:)
    real(dp), intent(out) :: y(0:)
    type(dualzn) :: e
    integer :: k

    call init(e, order)
    e%f(1) = 1.0_dp
    e = proc(x + e * v)

    do k = 0, order
      y(k) = e%f(k)
    end do
  end subroutine dnfscalar_vv

end module dnaoad_diff
