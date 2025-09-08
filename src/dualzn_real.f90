module dualzn_real
    use types, only: dp
    use diff_mod, only:
    use dualzn_mod, only:
    implicit none
    private

    ! public :: binomial, belly, dnd
    public :: get_val, init, reinit
    public :: assignment(=)
    public :: operator(+), operator(-), operator(*)
    public :: exp
    public :: matvecmul

    type, public :: dualzn
        integer :: order
        real(dp), allocatable :: f(:)
    end type dualzn

    interface assignment(=)
      module procedure assign_dr
    end interface

    interface operator(+)
        module procedure add_d
        module procedure add_dd
        module procedure add_rd
        module procedure add_dr
    end interface operator(+)

    interface operator(-)
        module procedure minus_d
        module procedure minus_dd
        module procedure minus_dr
        module procedure minus_rd
    end interface operator(-)

    interface operator(*)
        module procedure times_dd
        module procedure times_rd
        module procedure times_dr
    end interface operator(*)

    interface exp
        module procedure exp_d ! exp(dualzn)
    end interface exp

    interface matvecmul
        ! module procedure matvecmul_dd
        module procedure matvecmul_rd
        ! module procedure matvecmul_dr
    end interface matvecmul

    ! interface init
    !     module procedure init
    ! end interface

    !> f: x --> dual
    abstract interface
        ! TODO make adaptable to different kinds
        pure subroutine proc_if(x, y)
            import dualzn
            import dp
            real(dp), intent(in) :: x
            type(dualzn), intent(out) :: y
        end subroutine proc_if
    end interface

contains
    ! ========================================================================
    ! utility
    elemental function get_val(x, order) result(val)
        type(dualzn), intent(in) :: x
        integer, intent(in) :: order
        real(dp) :: val
        val = x%f(order)
    end function get_val

    ! ========================================================================
    ! init
    elemental subroutine init(x, order)
        integer, intent(in) :: order
        class(dualzn), intent(inout) :: x
        x%order = order
        allocate(x%f(0:order))
        x%f = 0.0_dp
    end subroutine init

    ! reinit
    elemental subroutine reinit(x, order)
        integer, intent(in) :: order
        class(dualzn), intent(inout) :: x
        x%order = order
        if (allocated(x%f)) deallocate(x%f)
        allocate(x%f(0:order))
        x%f = 0.0_dp
    end subroutine reinit

    ! ========================================================================
    ! assign
    elemental subroutine assign_dr(x, y)
      type(dualzn), intent(inout) :: x
      real(dp), intent(in) :: y
      x%f = 0.0_dp
      x%f(0) = y
    end subroutine assign_dr

    ! ========================================================================
    ! add
    elemental function add_d(x) result(y)
        type(dualzn), intent(in) :: x
        type(dualzn) :: y
        y = x
    end function add_d

    elemental function add_dd(x, y) result(z)
        type(dualzn), intent(in) :: x, y
        type(dualzn) :: z
        integer :: k
        call init(z, x%order)
        do k = 0, x%order
            z%f(k) = x%f(k) + y%f(k)
        end do
    end function add_dd

    elemental function add_dr(x, y) result(z)
        type(dualzn), intent(in) :: x
        real(dp), intent(in) :: y
        type(dualzn) :: z
        call init(z, x%order)
        z = x
        z%f(0) = x%f(0) + y
    end function add_dr

    elemental function add_rd(x, y) result(z)
        real(dp), intent(in) :: x
        type(dualzn), intent(in) :: y
        type(dualzn) :: z
        call init(z, y%order)
        z = y
        z%f(0) = x + y%f(0)
    end function add_rd

    ! ========================================================================
    ! minus
    elemental function minus_d(x) result(y)
      type(dualzn), intent(in) :: x
      type(dualzn) :: y
      integer :: k
      call init(y, x%order)
      do k = 0, x%order
        y%f(k) = -x%f(k)
      end do
    end function minus_d

    elemental function minus_dd(x, y) result(z)
      type(dualzn), intent(in) :: x, y
      type(dualzn) :: z
      integer :: k
      call init(z, x%order)
      do k = 0, x%order
          z%f(k) = x%f(k) - y%f(k)
      end do
    end function minus_dd

    elemental function minus_dr(x, y) result(z)
        type(dualzn), intent(in) :: x
        real(dp), intent(in) :: y
        type(dualzn) :: z
        call init(z, x%order)
        z = x
        z%f(0) = x%f(0) - y
    end function minus_dr

    elemental function minus_rd(x, y) result(z)
        real(dp), intent(in) :: x
        type(dualzn), intent(in) :: y
        type(dualzn) :: z
        call init(z, y%order)
        z = -y
        z%f(0) = x - y%f(0)
    end function minus_rd


    ! ========================================================================
    ! times
    elemental function times_dd(x, y) result(z)
        type(dualzn), intent(in) :: x, y
        type(dualzn) :: z

        integer :: k, l

        call init(z, x%order)
        do k = 0, x%order
            do l = 0, k
                z%f(k) = z%f(k) + binomial(k, l) * x%f(l) * y%f(k - l)
            end do
        end do
    end function times_dd

    elemental function times_dr(x, y) result(z)
        type(dualzn), intent(in) :: x
        real(dp), intent(in) :: y
        type(dualzn) :: z

        integer :: k

        call init(z, x%order)
        do k = 0, x%order
            z%f(k) = x%f(k) * y
        end do
    end function times_dr

    elemental function times_rd(x, y) result(z)
        real(dp), intent(in) :: x
        type(dualzn), intent(in) :: y
        type(dualzn) :: z

        integer :: k

        call init(z, y%order)
        do k = 0, y%order
            z%f(k) = x * y%f(k)
        end do
    end function times_rd

    ! ========================================================================
    ! exp
    elemental function exp_d(x) result(y)
        type(dualzn), intent(in) :: x
        type(dualzn) :: y

        integer :: k, l
        type(dualzn) :: xw

        call init(y, x%order)
        call init(xw, x%order)

        xw%f = x%f
        y%f(0) = exp(x%f(0))

        do k = 1, x%order
            ! dnd loop
            do l = 1, k
                y%f(k) = y%f(k) + y%f(0) * bellpoly(k, l, xw%f(1:k-l+1))
            end do
        end do
    end function

    ! ========================================================================
    ! matvecmul
    pure subroutine matvecmul_rd(w, x, y, nin, nout)
        integer, intent(in) :: nin, nout
        real(dp), intent(in) :: w(:,:)
        type(dualzn), intent(in) :: x(:)
        type(dualzn), intent(inout) :: y(:)

        integer :: i, j, k

        do i = 1, nout
            y(i)%f = 0.0_dp
        end do

        do j = 1, nin
            do i = 1, nout
                ! Doing the loop is several times faster than doing using
                ! the overloaded operators
                do k = 0, x(1)%order
                    y(i)%f(k) = y(i)%f(k) + w(i, j) * x(j)%f(k)
                end do
            end do
        end do
    end subroutine matvecmul_rd

    ! pure subroutine expdn(x, y)
    !     real(dp), intent(in) :: x
    !     type(dualzn), intent(out) :: y
    !     integer :: k
    !     do k = 0, y%order
    !         y%f(k) = exp(x)
    !     end do
    ! end subroutine

    ! ========================================================================
    ! core
    ! TODO: Make interface for different kinds
    ! recursive pure subroutine dnd(proc, x, n, y)
    !     procedure(proc_if) :: proc

    !     integer, intent(in) :: n
    !     type(dualzn), intent(in) :: x
    !     real(dp), intent(out) :: y

    !     type(dualzn) :: y0
    !     ! real(dp), allocatable :: xw(:)
    !     integer :: k, j
    !     real(dp) :: tmp

    !     ! allocate(xw(n))

    !     call proc(x%f(0), y0)
    !     if (n == 0) then
    !         y = y0%f(0)
    !     else
    !         y = 0.0_dp
    !         do k = 1, n
    !             ! do j = 1, n-k+1
    !             !     xw(j) = x%f(j)
    !             ! end do
    !             ! call belly(n, k, xw(1:n-k+1), tmp)
    !             call belly(n, k, x%f(1:n-k+1), tmp)
    !             y = y + y0%f(k) * tmp
    !         end do
    !     end if
    ! end subroutine dnd


    ! TODO: Make interface for different kinds
    pure function bellpoly(n, k, x) result(bnk)
        !
        ! nn/kk
        !       0,0
        !       1,0 1,1
        !       2,0 2,1 2,2
        !       3,0 3,1 3,2
        !
        ! B0,0: 1.0
        !
        ! B1,1:
        !   + i = 0, binom(0, 0), x1, B0,0 -- termination
        !
        ! B2,0: 0.0
        !
        ! B2,1:
        !   + i = 0, binom(1, 0), x1, B1,0 -- termination
        !   + i = 1, binom(1, 1), x2, B0,0 -- termination
        !
        ! B2,2
        !   + i = 0, binom(2, 0), x1, B1,1
        !
        ! B3,0: 0.0
        !
        ! B3,1:
        !   + i = 0, binom(2, 0), x1, B3,0 -- termination
        !   + i = 1, binom(2, 1), x2, B2,0 -- termination
        !   + i = 2, binom(2, 2), x3, B1,0 -- termination
        !
        ! B3,2:
        !   + i = 0, binom(2, 0), x1, B2,1
        !   + i = 1, binom(2, 1), x2  B1,1
        !
        ! B4,2
        !   + i = 0, binom(3, 0), x1, B3,1
        !   + i = 1, binom(3, 1), x2, B2,1
        !   + i = 2, binom(3, 2), x3, B1,1
        !
        ! ! Buffer for values from previous layer
        !   real(dp), dimension(n) :: buffer
        ! ! nn = 0, kk = 0
        ! b00 = 1.0
        ! buffer(nn + kk + 1) = b00
        ! ! nn = 1, kk = 0
        ! b10 = 0.0
        ! buffer(nn + kk + 1) = b00
        ! ! nn = 1, kk = 1
        ! b11 = 0
        ! !   i = 0
        !     ! b11 = b11 + binom(nn - 1, ii) * x(ii + 1) * b00
        !     b11 = b11 + binom(nn - 1, ii) * x(ii + 1) * buffer(nn - ii - 1 + kk) ! 1 - 0 - 1 + 1 - 1 + 1
        ! buffer(nn + kk + 1) = b11
        ! ! nn = 2, kk = 1
        ! b21 = binom(1, 1)
        ! b21 = 0
        ! !   i = 0
        !     ! b21 = b21 + binom(nn - 1, ii) * x(ii + 1) * b10
        !     b21 = b21 + binom(nn - 1, ii) * x(ii + 1) * buffer(nn - ii - 1 + kk)
        ! !   i = 1
        !     ! b21 = b21 + binom(nn - 1, ii) * x(ii + 1) * b00
        !     b21 = b21 + binom(nn - 1, ii) * x(ii + 1) * buffer(nn - ii - 1 + kk)
        ! buffer(nn + kk + 1) = b21
        !
        ! nn + kk + 1
        ! 1
        ! 2 3
        ! 3
        !
        ! n(n+1) / 2 + k + 1
        ! 1
        ! 2 3
        ! 4
        integer, intent(in) :: n, k ! n > k
        real(dp), intent(in), dimension(:) :: x
        real(dp) :: bnk

        integer :: ii, nn, kk!, idx
        real(dp), dimension(int((real(n) * real(n) + real(n)) / 2)) :: buffer

        ! print *, 'SIZE BUFFER:', size(buffer), 'n:', n, 'k:', k
        if (n == 0 .and. k == 0) then
            bnk = 1.0_dp
        else if (n >= 0 .and. k == 0) then
            bnk = 0.0_dp
        else if (n == k) then
            bnk = 1.0_dp ! For B0,0
            do nn = 1, n
                bnk = binomial(nn - 1, 0) * x(1) * bnk
            end do
        else if (n > k) then
            ! Pre-compute values that are known
            buffer(1) = 1.0_dp ! B0,0
            do nn = 1, n - 1 ! kk = 0
                buffer(int(real(nn) * (real(nn)+1) / 2 + 1)) = 0.0_dp
            end do

            do nn = 1, n - 1
                do kk = 1, nn
                    associate(p => buffer(int(real(nn)*(real(nn)+1)/2 + real(kk) + 1)))
                    p = 0.0_dp
                    ii = 0
                    do while (ii <= nn - kk .and. ii < n-k+1)
                        associate(pp => buffer(int(real(nn-ii-1)*(real(nn-ii-1)+1)/2 + real(kk-1) + 1)))
                        p = p + binomial(nn - 1, ii) * x(ii + 1) * pp
                        end associate
                        ii = ii + 1
                    end do
                    end associate
                    ! idx = int(real(nn)*(real(nn)+1)/2 + real(kk) + 1)
                    ! buffer(idx) = 0.0_dp
                    ! ii = 0
                    ! do while (ii <= nn - kk .and. ii < n-k+1)
                    !     associate(pp => buffer(int(real(nn-ii-1)*(real(nn-ii-1)+1)/2 + real(kk-1) + 1)))
                    !     buffer(idx) = buffer(idx) + binomial(nn - 1, ii) * x(ii + 1) * pp
                    !     end associate
                    !     ii = ii + 1
                    ! end do
                end do
            end do

            bnk = 0.0_dp
            do ii = 0, n - k
                associate(pp => buffer(int(real(n-ii-1)*(real(n-ii-1) + 1) / 2 + real(k-1) + 1)))
                bnk = bnk + binomial(n - 1, ii) * x(ii + 1) * pp
                end associate
            end do
        end if

        ! integer, intent(in) :: n, k ! n > k
        ! real(dp), intent(in), dimension(:) :: x
        ! real(dp) :: y

        ! real(dp), dimension(n + 1, k + 1) :: arr
        ! real(dp), dimension(n) :: xw
        ! real(dp) :: sum
        ! integer :: nn, kk, ii, lx, nx, nminuskplus1

        ! nminuskplus1 = n - k + 1

        ! arr = 0.0
        ! arr(1, 1) = 1.0

        ! do nn = 1, n
        !    arr(nn+1, 1) = 0.0
        ! end do

        ! do kk = 1, k
        !    arr(1, kk+1) = 0.0
        ! end do

        ! !special cases
        ! if (n == 0 .and. k == 0) then
        !    y = 1.0
        !    return
        ! elseif (size(x) == 0) then
        !    y = 0.0
        !    return
        ! end if

        ! !Main loop to compute BellY[n, k, x]
        ! do nn = 1, n
        !     do kk = 1, k
        !         ! lx = size(x)
        !         ! nx = max(nn - kk + 1, lx)
        !         if (max(nn-kk+1, nminuskplus1) > 0) then
        !             ! allocate(xw(nx))
        !             xw = 0.0
        !             xw(1:nminuskplus1) = x
        !             sum = 0.0
        !             do ii = 0, nn - kk
        !                 sum = sum + binomial(nn - 1, ii) * &
        !                       xw(ii + 1) * arr(nn - ii, kk)
        !             end do
        !             arr(nn + 1, kk + 1) = sum
        !             ! deallocate(xw)
        !         end if
        !     end do
        ! end do

    end function bellpoly

    !Combinations
    !m!/((m-n)! * n!)
    pure function binomial(m, n) result(binom)
      integer, intent(in) :: m, n
      real(dp) :: binom
      integer :: j

      if (n == 0 .or. n == m) then
         binom = 1.0
      else
         binom = 1.0
         do j = 1, n
            binom = binom * (m - j + 1) / j
         end do
      endif
    end function binomial


end module dualzn_real
