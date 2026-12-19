!*****************************************************************************************
!>
!  Tests of the Lambert solvers for some difficult cases.

    program lambert_solver_tests

    use fortran_astrodynamics_toolkit, wp => fat_wp
    use, intrinsic :: ieee_arithmetic
    use, intrinsic :: ieee_exceptions

    implicit none

    real(wp),parameter :: mu = 398600.4418_wp !! earth gravity parameter [km^3/s^2]

    call random_seed_fixed()

    call test_parabolic()
    call test_small_angles()
    call test_arorarussell_hyperbolic()
    call test_arorarussell_multirev()
    call test_invalid_inputs()

    write(*,*) 'lambert_solver_tests: passed'

    contains
!*****************************************************************************************

        subroutine random_seed_fixed()
        !! so the test is repeatable
        integer :: n,i
        call random_seed(size=n)
        call random_seed(put=[(7919*i, i=1,n)])
        end subroutine random_seed_fixed

        subroutine random_transfer(r1,r2)
        !! two random position vectors
        real(wp),dimension(3),intent(out) :: r1,r2
        real(wp),dimension(6) :: u
        call random_number(u)
        r1 = 20000.0_wp*(u(1:3)-0.5_wp)
        r2 = 40000.0_wp*(u(4:6)-0.5_wp)
        end subroutine random_transfer

        pure function parabolic_tof(r1,r2,long_way) result(tof)
        !! time of flight for a parabolic transfer (Euler's equation)
        real(wp),dimension(3),intent(in) :: r1,r2
        logical,intent(in) :: long_way
        real(wp) :: tof
        real(wp) :: s,c
        c   = norm2(r2-r1)
        s   = norm2(r1) + norm2(r2)
        tof = ((s+c)**1.5_wp + merge(one,-one,long_way)*(s-c)**1.5_wp) / (six*sqrt(mu))
        end function parabolic_tof

        subroutine test_parabolic()

        !! parabolic and nearly parabolic transfers.

        integer,parameter :: n = 2000 !! number of transfers
        integer :: i,j
        real(wp),dimension(3) :: r1,r2
        real(wp),dimension(:,:),allocatable :: v1,v2,v1_g,v2_g
        real(wp) :: tof
        logical :: long_way,status_ok

        do i = 1, n
            call random_transfer(r1,r2)
            long_way = mod(i,2)==0
            do j = -16, 0  ! relative difference from a parabola: 0, 1.0e-15, ..., 0.1
                tof = parabolic_tof(r1,r2,long_way)
                if (j>-16) tof = tof*(one + merge(one,-one,mod(i,4)<2)*10.0_wp**(j-1))
                call solve_lambert_izzo(r1,r2,tof,mu,long_way,0,v1,v2,status_ok)
                call check(status_ok, 'izzo status_ok (parabolic)')
                call solve_lambert_gooding(r1,r2,tof,mu,long_way,0,v1_g,v2_g,status_ok)
                call check(status_ok, 'gooding status_ok (parabolic)')
                call compare('izzo vs gooding (parabolic)',[v1(:,1),v2(:,1)],[v1_g(:,1),v2_g(:,1)],1.0e-9_wp)
            end do
        end do

        write(*,*) 'parabolic transfers: passed'

        end subroutine test_parabolic

        subroutine test_small_angles()

        !! transfer angles near 0 and 360 deg, including multiple revs.

        integer,parameter :: multi_revs = 2
        real(wp),dimension(2),parameter :: ratios = [one, 1.7_wp] !! ratio of radii
        integer :: i,j,k,m
        real(wp),dimension(3) :: r1,r2
        real(wp),dimension(:,:),allocatable :: v1,v2,v1_g,v2_g
        real(wp) :: tof,angle,tol
        logical :: long_way,status_ok

        tof = 60000.0_wp
        r1  = 7000.0_wp*[2.0_wp, -1.0_wp, 2.0_wp]/three

        do i = 1, 11
            angle = 10.0_wp**(-i)
            tol   = 1.0e-13_wp/angle ! the solution is very sensitive to the positions
            do j = 1, size(ratios)
                call axis_angle_rotation(ratios(j)*r1,cross(r1,[one,two,three]),angle,r2)
                do k = 1, 2
                    long_way = k==2
                    call solve_lambert_izzo(r1,r2,tof,mu,long_way,multi_revs,v1,v2,status_ok)
                    call check(status_ok, 'izzo status_ok (small angle)')
                    call solve_lambert_gooding(r1,r2,tof,mu,long_way,multi_revs,v1_g,v2_g,status_ok)
                    call check(status_ok, 'gooding status_ok (small angle)')
                    call check(size(v1,2)==2*multi_revs+1 .and. size(v1_g,2)==2*multi_revs+1, 'number of solutions')
                    do m = 1, size(v1,2)
                        call compare('izzo vs gooding (small angle)',[v1(:,m),v2(:,m)],[v1_g(:,m),v2_g(:,m)],tol)
                    end do
                end do
            end do
        end do

        write(*,*) 'small transfer angles: passed'

        end subroutine test_small_angles

        subroutine test_arorarussell_hyperbolic()

        !! [[solve_lambert_arorarussell]] for hyperbolic transfers. It must get
        !! the right answer without any invalid floating point operations.

        integer,parameter :: n = 2000 !! number of transfers
        integer :: i
        real(wp),dimension(3) :: r1,r2,v1,v2
        real(wp),dimension(:,:),allocatable :: v1_g,v2_g
        real(wp) :: tof,u
        logical :: long_way,status_ok,invalid

        do i = 1, n
            call random_transfer(r1,r2)
            call random_number(u)
            long_way = mod(i,2)==0
            tof = parabolic_tof(r1,r2,long_way) * (0.2_wp + 0.75_wp*u)
            call solve_lambert_gooding(r1,r2,tof,mu,long_way,0,v1_g,v2_g,status_ok)
            call ieee_set_flag(ieee_invalid,.false.)
            call solve_lambert_arorarussell(r1,r2,tof,mu,10000.0_wp,0,long_way,.true.,1.0e-12_wp,100,v1,v2)
            call ieee_get_flag(ieee_invalid,invalid)
            call check(.not. invalid, 'invalid operation in arora/russell')
            call compare('arora/russell vs gooding',[v1,v2],[v1_g(:,1),v2_g(:,1)],1.0e-6_wp)
        end do

        write(*,*) 'arora/russell hyperbolic transfers: passed'

        end subroutine test_arorarussell_hyperbolic

        subroutine test_arorarussell_multirev()

        !! [[solve_lambert_arorarussell]] for multiple-revolution transfers.
        !! There are two solutions for each number of revs.
        !!
        !! Note: very rarely, the solver converges to the other one.

        integer,parameter :: n = 3000 !! number of transfers
        integer,parameter :: max_revs = 4
        integer :: i,j,k,n_solutions,n_other
        real(wp),dimension(3) :: r1,r2,v1,v2
        real(wp),dimension(:,:),allocatable :: v1_g,v2_g
        real(wp),dimension(2) :: err
        real(wp) :: tof,u
        logical :: long_way,status_ok,short_period

        n_solutions = 0
        n_other = 0
        do i = 1, n
            call random_transfer(r1,r2)
            call random_number(u)
            long_way = mod(i,2)==0
            ! 0.5 to 6.5 times the period of the minimum energy transfer:
            tof = (0.5_wp+six*u)*twopi*sqrt(((norm2(r1)+norm2(r2)+norm2(r2-r1))/four)**3/mu)
            call solve_lambert_gooding(r1,r2,tof,mu,long_way,max_revs,v1_g,v2_g,status_ok)
            call check(status_ok, 'gooding status_ok (multi-rev)')
            do j = 1, (size(v1_g,2)-1)/2
                do k = 0, 1
                    short_period = k==0
                    call solve_lambert_arorarussell(r1,r2,tof,mu,10000.0_wp,j,long_way,short_period,&
                                                    1.0e-12_wp,100,v1,v2)
                    err = [relative_error([v1,v2],[v1_g(:,2*j+k),  v2_g(:,2*j+k)  ]), &
                           relative_error([v1,v2],[v1_g(:,2*j+1-k),v2_g(:,2*j+1-k)])]
                    call check(minval(err)<1.0e-6_wp, 'arora/russell vs gooding (multi-rev)')
                    n_solutions = n_solutions + 1
                    if (.not. err(1)<1.0e-6_wp) n_other = n_other + 1
                end do
            end do
        end do

        write(*,*) 'arora/russell multi-rev solutions:     ', n_solutions
        write(*,*) 'arora/russell other solution returned: ', n_other
        call check(n_solutions>n, 'number of multi-rev solutions')
        call check(n_other<n_solutions/200, 'arora/russell returned the wrong solution')

        write(*,*) 'arora/russell multi-rev transfers: passed'

        end subroutine test_arorarussell_multirev

        pure function relative_error(v,v_expected) result(err)
        real(wp),dimension(:),intent(in) :: v,v_expected
        real(wp) :: err
        err = norm2(v-v_expected)/norm2(v_expected)
        end function relative_error

        subroutine test_invalid_inputs()

        !! make sure the routines return if an input is NaN,
        !! and that `status_ok` is false if there is no valid solution.

        real(wp),dimension(6),parameter :: rv = [7000.0_wp, 100.0_wp, -300.0_wp, 0.2_wp, 7.6_wp, 0.5_wp]

        real(wp),dimension(6) :: rv0,rvf
        real(wp),dimension(:,:),allocatable :: v1,v2
        real(wp) :: nan
        integer :: i
        logical :: status_ok,halting

        ! in case the test is compiled to stop for invalid operations:
        call ieee_get_halting_mode(ieee_invalid,halting)
        call ieee_set_halting_mode(ieee_invalid,.false.)

        nan = ieee_value(one,ieee_quiet_nan)

        do i = 1, 6
            rv0 = rv
            rv0(i) = nan
            call propagate(mu,rv0,1000.0_wp,rvf)
            call check(any(ieee_is_nan(rvf)), 'propagate with a NaN')
            call solve_lambert_gooding(rv0(1:3),1000.0_wp*rv0(4:6),1000.0_wp,mu,.false.,0,v1,v2,status_ok)
            call check(.not. status_ok, 'gooding with a NaN')
            call solve_lambert_izzo(rv0(1:3),1000.0_wp*rv0(4:6),1000.0_wp,mu,.false.,0,v1,v2,status_ok)
            call check(.not. status_ok, 'izzo with a NaN')
        end do

        ! no solution in the izzo formulation if the positions are the same:
        call solve_lambert_izzo(rv(1:3),rv(1:3),1000.0_wp,mu,.false.,0,v1,v2,status_ok)
        call check(.not. status_ok, 'izzo with r1=r2')

        call ieee_set_flag(ieee_invalid,.false.)
        call ieee_set_halting_mode(ieee_invalid,halting)

        write(*,*) 'invalid inputs: passed'

        end subroutine test_invalid_inputs

        subroutine compare(name,v,v_expected,tol)
        !! stop if the vectors are not the same (also if there are any NaNs)
        character(len=*),intent(in) :: name
        real(wp),dimension(:),intent(in) :: v,v_expected
        real(wp),intent(in) :: tol !! relative tolerance
        if (.not. norm2(v-v_expected) <= tol*norm2(v_expected)) then
            write(*,*) 'error in '//name//': ', norm2(v-v_expected)/norm2(v_expected), tol
            error stop 'lambert_solver_tests failed'
        end if
        end subroutine compare

        subroutine check(passed,name)
        !! stop if a check did not pass
        logical,intent(in) :: passed
        character(len=*),intent(in) :: name
        if (.not. passed) then
            write(*,*) 'error in '//name
            error stop 'lambert_solver_tests failed'
        end if
        end subroutine check

    end program lambert_solver_tests
!*****************************************************************************************
