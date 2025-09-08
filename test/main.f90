program tester
    use, intrinsic :: iso_fortran_env, only: error_unit
    use testdrive, only: run_testsuite
    use test_dualzn_real, only: collect_dualzn_real
    use test_dualzn_mod, only: collect_dualzn_mod
    use test_dualzn_r, only: collect_dnaoad_r
    use test_dnaoad_diff, only: collect_dnaoad_diff
    implicit none
    integer :: stat

    stat = 0
    call run_testsuite(collect_dualzn_real, error_unit, stat)
    call run_testsuite(collect_dualzn_mod, error_unit, stat)
    call run_testsuite(collect_dnaoad_r, error_unit, stat)
    call run_testsuite(collect_dnaoad_diff, error_unit, stat)
    if (stat > 0) then
        write(error_unit, '(i0, 1x, a)') stat, "test(s) failed!"
    end if

end program tester
