module test_dnaoad_diff
  use testdrive, only: error_type, unittest_type, new_unittest, check
  use types, only: dp
  use dnaoad_diff
  use dualzn_real
  implicit none
  private

  public :: collect_dnaoad_diff

contains
  subroutine collect_dnaoad_diff(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("valgradhess", test_valgradhess)]
  end subroutine collect_dnaoad_diff

  subroutine test_valgradhess(error)
    type(error_type), allocatable, intent(out) :: error
    integer, parameter :: n = 2
    real(dp) :: x(n), val, grad(n), hmat(n, n)
    integer :: i
    real(dp) :: y

    x = [1.0_dp, 2.0_dp]

    call eval(fun, x, n, val)
    call check(error, val, 1.0_dp)

    call gradient(fun, x, n, grad)
    call check(error, grad(1), -2.0_dp)
    call check(error, grad(2), 2.0_dp)

    call hessian(fun, x, n, hmat)
    call check(error, hmat(1, 1), 2.0_dp)
    call check(error, hmat(1, 2), -2.0_dp)
    call check(error, hmat(2, 1), -2.0_dp)
    call check(error, hmat(2, 2), 2.0_dp)

    val = 0.0_dp
    grad = 0.0_dp
    hmat = 0.0_dp
    call valgradhess(fun, x, n, val, grad, hmat)
    call check(error, val, 1.0_dp)
    call check(error, grad(1), -2.0_dp)
    call check(error, grad(2), 2.0_dp)
    call check(error, hmat(1, 1), 2.0_dp)
    call check(error, hmat(1, 2), -2.0_dp)
    call check(error, hmat(2, 1), -2.0_dp)
    call check(error, hmat(2, 2), 2.0_dp)
  end subroutine test_valgradhess

  ! ====================================================================
  ! dummy function
  function fun(x) result(y)
    type(dualzn), intent(in), dimension(:) :: x
    type(dualzn) :: y
    integer :: k
    call init(y, x(1)%order)
    y = x(1) * x(1) - 2.0_dp * x(1) * x(2) + x(2) * x(2)
  end function fun
end module test_dnaoad_diff
