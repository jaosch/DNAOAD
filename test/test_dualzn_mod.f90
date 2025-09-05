module test_dualzn_mod
    use testdrive, only: error_type, unittest_type, new_unittest, check
    use dualzn_mod
    use types, only: dp
    implicit none
    private

    public :: collect_dualzn_mod

contains
    subroutine collect_dualzn_mod(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)
        testsuite = [new_unittest("dualzn", test_dualzn)]
    end subroutine collect_dualzn_mod

    subroutine test_dualzn(error)
        implicit none
        type(error_type), allocatable, intent(out) :: error

        integer, parameter :: ord = 2
        type(dualzn) :: x, y
        integer :: k
        real(dp) :: r, start, end

        call set_order(ord)
        allocate(x%f(0:ord), y%f(0:ord))

        r = 2.0_dp
        x%f(0) = 2.0_dp
        x%f(2) = 1.0_dp

        print *, 'DEBUG', y%f(0), y%f(1), y%f(2)

        ! Test dualzn + dualzn
        call cpu_time(start)
        do k = 1, 1000000
            y = x * x
        end do
        call cpu_time(end)
        print *, 'old version took: ', end - start, 's'

        ! Test dualzn + dualzn
        call cpu_time(start)
        do k = 1, 1000000
            y = r * x
        end do
        call cpu_time(end)
        print *, 'old version took: ', end - start, 's'
        call cpu_time(start)
        do k = 1, 1000000
            y = x * x
        end do
        call cpu_time(end)
        print *, 'New version SR took: ', end - start, 's'
    end subroutine test_dualzn
end module test_dualzn_mod
