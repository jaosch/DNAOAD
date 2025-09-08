module test_dualzn_real
    use testdrive, only: error_type, unittest_type, new_unittest, check
    use dualzn_real
    implicit none
    private

    public :: collect_dualzn_real

contains
    subroutine collect_dualzn_real(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)
        testsuite = [new_unittest("add", test_add), &
                     new_unittest("minus", test_minus), &
                     new_unittest("times", test_minus), &
                     new_unittest("exp", test_exp), &
                     new_unittest("matvecmul", test_matvecmul), &
                     new_unittest("dualzn", test_dualzn)]
    end subroutine collect_dualzn_real

    subroutine test_add(error)
        use iso_fortran_env, only: real64
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: order = 2
        type(dualzn) :: x, y, z
        real(real64) :: r = 2.0_real64

        call init(x, order)
        x%f(0) = 2.0_real64
        x%f(1) = 1.0_real64

        call init(y, order)
        y = x + x
        call check(error, y%f(0), 4.0_real64)
        call check(error, y%f(1), 2.0_real64)
        call check(error, y%f(2), 0.0_real64)

        call reinit(y, order)
        y = x + r
        call check(error, y%f(0), 4.0_real64)
        call check(error, y%f(1), 1.0_real64)
        call check(error, y%f(2), 0.0_real64)

        call reinit(y, order)
        y = r + x
        call check(error, y%f(0), 4.0_real64)
        call check(error, y%f(1), 1.0_real64)
        call check(error, y%f(2), 0.0_real64)
    end subroutine test_add

    subroutine test_minus(error)
        use iso_fortran_env, only: real64
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: order = 2
        type(dualzn) :: x, y, z
        real(real64) :: r = 2.0_real64

        call init(x, order)
        x%f(0) = 1.0_real64
        x%f(1) = 1.0_real64

        call init(y, order)
        y = x - x
        call check(error, y%f(0), 0.0_real64)
        call check(error, y%f(1), 0.0_real64)
        call check(error, y%f(2), 0.0_real64)

        call reinit(y, order)
        y = x - r
        call check(error, y%f(0), -1.0_real64)
        call check(error, y%f(1),  1.0_real64)
        call check(error, y%f(2),  0.0_real64)

        call reinit(y, order)
        y = r - x
        call check(error, y%f(0), 1.0_real64)
        call check(error, y%f(1), -1.0_real64)
        call check(error, y%f(2), 0.0_real64)
    end subroutine test_minus

    subroutine test_times(error)
        use iso_fortran_env, only: real64
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: order = 1
        type(dualzn) :: x, y, z
        real(real64) :: r = 2.0_real64

        call init(x, order)
        x%f(0) = 3.0_real64
        x%f(1) = 1.0_real64

        call init(y, order)
        y = x * x
        call check(error, y%f(0), 9.0_real64)
        call check(error, y%f(1), 6.0_real64)

        call reinit(y, order)
        y = x * r
        call check(error, y%f(0), 6.0_real64)
        call check(error, y%f(1), 2.0_real64)

        call reinit(y, order)
        y = r * x
        call check(error, y%f(0), 6.0_real64)
        call check(error, y%f(1), 2.0_real64)
    end subroutine test_times

    subroutine test_exp(error)
        use iso_fortran_env, only: real64
        type(error_type), allocatable, intent(out) :: error
        integer, parameter :: order = 2
        type(dualzn) :: x, y

        call init(x, order)
        call init(y, order)

        x%f(0) = 2.0_real64
        x%f(2) = 1.0_real64

        y = exp(x)

        print *, 'DEBUG', y%f(0), y%f(1), y%f(2)
        call check(error, y%f(0), exp(2.0_real64))
        call check(error, y%f(1), 0.0_real64)
        call check(error, y%f(2), exp(2.0_real64))
    end subroutine test_exp

    subroutine test_matvecmul(error)
        use iso_fortran_env, only: real64
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: order = 1, size = 2
        type(dualzn), allocatable :: x(:), y(:)
        real(real64), allocatable :: w(:,:)
        integer :: i

        allocate(x(size), y(size), w(size, size))

        do i = 1, size
            call init(x(i), order)
        end do

        w = reshape([1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64], [2, 2])
        x(1)%f(0) = 1.0_real64
        x(1)%f(1) = 1.0_real64
        x(2)%f(0) = 1.0_real64

        do i = 1, size
            call init(y(i), order)
        end do
        call matvecmul(w, x, y, size, size)
        call check(error, y(1)%f(0), 4.0_real64)
        call check(error, y(1)%f(1), 1.0_real64)
        call check(error, y(2)%f(0), 6.0_real64)
        call check(error, y(2)%f(1), 2.0_real64)

    end subroutine test_matvecmul

    subroutine test_dualzn(error)
        use types, only: dp
        implicit none
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: order = 2, size=300
        type(dualzn) :: x, y

        integer :: k
        real(dp) :: r, start, end
        type(dualzn), allocatable :: x_arr(:), y_arr(:)
        real(dp), allocatable :: w_arr(:,:)

        call init(x, order); call init(y, order)

        r = 2.0_dp
        x%f(0) = 2.0_dp
        x%f(2) = 1.0_dp

        call cpu_time(start)
        do k = 1, 1000000
            y = x * x
        end do
        call cpu_time(end)
        print *, 'New version SR took: ', end - start, 's'

        call cpu_time(start)
        do k = 1, 1000000
            y = r * x
        end do
        call cpu_time(end)
        print *, 'New version SR took: ', end - start, 's'


        allocate(x_arr(size), y_arr(size), w_arr(size, size))
        w_arr = 1.0_dp
        do k = 1, size
            call init(x_arr(k), 2)
            call init(y_arr(k), 2)
        end do

        call cpu_time(start)
        do k = 1, 1
            call matvecmul(w_arr, x_arr, y_arr, size, size)
        end do
        call cpu_time(end)
        print *, 'Time for matrix-vector product', end - start, 's'

    end subroutine test_dualzn

end module test_dualzn_real
