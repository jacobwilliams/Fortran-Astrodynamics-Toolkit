!*****************************************************************************************
!>
!  Test of the partial derivatives of the Lambert solutions ([[lambert_partials]]).

    program lambert_partials_test

    use fortran_astrodynamics_toolkit, wp => fat_wp

    implicit none

    real(wp),parameter :: mu = 398600.4418_wp !! earth gravity parameter [km^3/s^2]
    integer,parameter :: multi_revs = 3 !! max number of revs to test

    !> transfer angles [deg]
    real(wp),dimension(4),parameter :: angles = [20.0_wp, 95.0_wp, 170.0_wp, 179.9_wp]
    !> time of flight, relative to the parabolic one
    !> (hyperbolic, near-parabolic, parabolic, elliptical, and multi-rev)
    real(wp),dimension(7),parameter :: tofs = [0.01_wp, 0.5_wp, 0.999999_wp, one, 1.0001_wp, 3.0_wp, 40.0_wp]

    !> initial states of the two bodies for the moving endpoints test [km,km/s]
    real(wp),dimension(6),parameter :: body1 = [7000.0_wp, 100.0_wp, -300.0_wp, 0.2_wp, 7.6_wp, 0.5_wp]
    real(wp),dimension(6),parameter :: body2 = [-9000.0_wp, 20000.0_wp, 3000.0_wp, -3.9_wp, -1.5_wp, 0.4_wp]

    real(wp),dimension(3) :: r1,r2
    integer :: i,j,n_cases
    logical :: long_way

    n_cases = 0
    r1 = 7000.0_wp*[2.0_wp, -1.0_wp, 2.0_wp]/three
    do i = 1, size(angles)
        call axis_angle_rotation(1.7_wp*r1,cross(r1,[one,two,three]),angles(i)*deg2rad,r2)
        do j = 1, size(tofs)
            long_way = .false.
            call test_case(tofs(j))
            long_way = .true.
            call test_case(tofs(j))
        end do
    end do
    write(*,*) 'number of solutions tested: ', n_cases

    call test_moving_endpoints()
    call test_singular()

    write(*,*) 'lambert_partials_test: passed'

    contains
!*****************************************************************************************

        subroutine test_case(tof_scale)

        !! test all the solutions for the given time of flight

        real(wp),intent(in) :: tof_scale !! time of flight divided by the parabolic one

        real(wp),dimension(:,:),allocatable :: v1,v2,v1_izzo,v2_izzo
        real(wp),dimension(6,6) :: dvdr,dvdr2
        real(wp),dimension(6) :: dvdt,dvdmu,dvdt2,dvdmu2,r,v
        real(wp),dimension(6,8) :: partials,partials2
        real(wp),dimension(3) :: v1_ar,v2_ar
        real(wp) :: tof,c
        integer :: i
        logical :: status_ok

        ! Euler's equation for a parabola:
        c   = norm2(r2-r1)
        tof = tof_scale * ((norm2(r1)+norm2(r2)+c)**1.5_wp + &
                           merge(one,-one,long_way)*(norm2(r1)+norm2(r2)-c)**1.5_wp) / (six*sqrt(mu))

        call solve_lambert_gooding(r1,r2,tof,mu,long_way,multi_revs,v1,v2,status_ok)
        call check(status_ok, 'gooding')
        call solve_lambert_izzo(r1,r2,tof,mu,long_way,multi_revs,v1_izzo,v2_izzo,status_ok)
        call check(status_ok, 'izzo')

        do i = 1, size(v1,2)

            n_cases = n_cases + 1

            call lambert_partials(r1,r2,tof,mu,v1(:,i),v2(:,i),dvdr,status_ok,dvdt,dvdmu)
            call check(status_ok, 'status_ok')
            partials = scaled(dvdr,dvdt,dvdmu,tof)

            ! finite differences:
            call compare('finite difference', partials, finite_difference(i,size(v1,2),tof), 1.0e-6_wp)

            ! from the state transition matrix (not accurate for the fast hyperbolas
            ! or the transfers near 180 deg, which are very sensitive to the initial velocity):
            if (tof_scale>0.1_wp .and. norm2(cross(unit(r1),unit(r2)))>0.1_wp) then
                call partials_from_stm(r1,v1(:,i),tof,dvdr2,dvdt2,dvdmu2)
                call compare('state transition matrix', partials, scaled(dvdr2,dvdt2,dvdmu2,tof), 1.0e-7_wp)
            end if

            ! the solution can be scaled by length or time:
            r = [r1,r2]
            v = [v1(:,i),v2(:,i)]
            call check(norm2(matmul(dvdr,r) + three*mu*dvdmu - v) <= 1.0e-10_wp*norm2(dvdr)*norm2(r), 'length scaling')
            call check(norm2(tof*dvdt - two*mu*dvdmu + v) <= 1.0e-10_wp*(norm2(tof*dvdt)+norm2(v)), 'time scaling')

            ! the optional outputs don't change the result:
            call lambert_partials(r1,r2,tof,mu,v1(:,i),v2(:,i),dvdr2,status_ok)
            call check(status_ok .and. all(dvdr2==dvdr), 'optional outputs')

        end do

        ! the other methods:
        call check(size(v1,2)==size(v1_izzo,2), 'number of solutions')
        do i = size(v1,2), 1, -1
            call lambert_partials(r1,r2,tof,mu,v1(:,i),v2(:,i),dvdr,status_ok,dvdt,dvdmu)
            partials = scaled(dvdr,dvdt,dvdmu,tof)
            call lambert_partials(r1,r2,tof,mu,v1_izzo(:,i),v2_izzo(:,i),dvdr,status_ok,dvdt,dvdmu)
            partials2 = scaled(dvdr,dvdt,dvdmu,tof)
            call check(status_ok, 'izzo status_ok')
            call compare('izzo', partials2, partials, 1.0e-7_wp)
        end do
        ! (`partials` is now for the 0 rev solution)
        call solve_lambert_arorarussell(r1,r2,tof,mu,10000.0_wp,0,long_way,.true.,1.0e-12_wp,100,v1_ar,v2_ar)
        call lambert_partials(r1,r2,tof,mu,v1_ar,v2_ar,dvdr,status_ok,dvdt,dvdmu)
        partials2 = scaled(dvdr,dvdt,dvdmu,tof)
        call check(status_ok, 'arora/russell status_ok')
        call compare('arora/russell', partials2, partials, 1.0e-6_wp)

        end subroutine test_case

        pure function scaled(dvdr,dvdt,dvdmu,tof) result(partials)

        !! combine the partials, and scale so the elements are comparable.

        real(wp),dimension(6,6),intent(in) :: dvdr
        real(wp),dimension(6),intent(in) :: dvdt,dvdmu
        real(wp),intent(in) :: tof
        real(wp),dimension(6,8) :: partials

        partials(:,1:6) = dvdr*norm2(r1)
        partials(:,7)   = dvdt*tof
        partials(:,8)   = dvdmu*mu

        end function scaled

        function finite_difference(isol,n_solutions,tof) result(partials)

        !! sixth-order central differences of [[solve_lambert_gooding]]
        !! (scaled the same way as [[scaled]])

        integer,intent(in) :: isol !! solution number
        integer,intent(in) :: n_solutions !! total number of solutions
        real(wp),intent(in) :: tof
        real(wp),dimension(6,8) :: partials

        real(wp),dimension(:,:),allocatable :: v1,v2
        real(wp),dimension(6,-3:3) :: f
        real(wp),dimension(8) :: x
        real(wp) :: h
        integer :: k,l
        logical :: status_ok

        ! use a smaller step near 180 deg:
        h = 1.0e-3_wp * min(0.1_wp, norm2(cross(unit(r1),unit(r2))))

        do k = 1, 8
            do l = -3, 3
                x    = [r1/norm2(r1),r2/norm2(r1),one,one]
                x(k) = x(k) + l*h
                call solve_lambert_gooding(x(1:3)*norm2(r1),x(4:6)*norm2(r1),x(7)*tof,x(8)*mu,&
                                           long_way,multi_revs,v1,v2,status_ok)
                call check(status_ok .and. size(v1,2)==n_solutions, 'finite difference solution')
                f(:,l) = [v1(:,isol),v2(:,isol)]
            end do
            partials(:,k) = central_difference(f,h)
        end do

        end function finite_difference

        pure function central_difference(f,h) result(df)
        !! sixth-order central difference
        real(wp),dimension(6,-3:3),intent(in) :: f
        real(wp),intent(in) :: h
        real(wp),dimension(6) :: df
        df = (45.0_wp*(f(:,1)-f(:,-1)) - 9.0_wp*(f(:,2)-f(:,-2)) + (f(:,3)-f(:,-3))) / (60.0_wp*h)
        end function central_difference

        subroutine partials_from_stm(r1,v1,tof,dvdr,dvdt,dvdmu)

        !! an independent method to compute the partials, by solving the
        !! linearized equations from [[kepler_goodyear_stienon_klumpp]] for the velocities.

        real(wp),dimension(3),intent(in) :: r1,v1
        real(wp),intent(in) :: tof
        real(wp),dimension(6,6),intent(out) :: dvdr
        real(wp),dimension(6),intent(out) :: dvdt,dvdmu

        real(wp),dimension(6,6) :: stm
        real(wp),dimension(3,3) :: binv
        real(wp),dimension(6) :: rv2,p,f

        call kepler_goodyear_stienon_klumpp([r1,v1],tof,mu,1.0e-15_wp,rv2,stm,p)

        binv(1,:) = cross(stm(1:3,5),stm(1:3,6))
        binv(2,:) = cross(stm(1:3,6),stm(1:3,4))
        binv(3,:) = cross(stm(1:3,4),stm(1:3,5))
        binv = binv/dot_product(binv(1,:),stm(1:3,4))
        f = [rv2(4:6), -mu*rv2(1:3)/norm2(rv2(1:3))**3] ! derivative of the final state

        dvdr(1:3,1:3) = -matmul(binv,stm(1:3,1:3))
        dvdr(1:3,4:6) =  binv
        dvdr(4:6,1:3) =  stm(4:6,1:3) + matmul(stm(4:6,4:6),dvdr(1:3,1:3))
        dvdr(4:6,4:6) =  matmul(stm(4:6,4:6),binv)
        dvdt(1:3)     = -matmul(binv,f(1:3))
        dvdt(4:6)     =  f(4:6) + matmul(stm(4:6,4:6),dvdt(1:3))
        dvdmu(1:3)    = -matmul(binv,p(1:3))
        dvdmu(4:6)    =  p(4:6) + matmul(stm(4:6,4:6),dvdmu(1:3))

        end subroutine partials_from_stm

        subroutine test_moving_endpoints()

        !! total derivatives with respect to the departure and arrival times
        !! for a transfer between two orbits (see the [[lambert_partials]] documentation)

        real(wp),parameter :: tof = 6000.0_wp
        real(wp),parameter :: h = 1.0_wp !! finite difference step [sec]

        real(wp),dimension(6) :: rv1,rv2,v,dvdt
        real(wp),dimension(6,6) :: dvdr
        real(wp),dimension(6,2) :: dvdt12,fd
        real(wp),dimension(6,-3:3) :: f1,f2
        integer :: l
        logical :: status_ok

        do l = -3, 3
            f1(:,l) = transfer_velocities(l*h,tof)
            f2(:,l) = transfer_velocities(zero,tof+l*h)
        end do
        fd(:,1) = central_difference(f1,h)
        fd(:,2) = central_difference(f2,h)

        v   = transfer_velocities(zero,tof)
        rv1 = body1
        call propagate(mu,body2,tof,rv2)
        call lambert_partials(rv1(1:3),rv2(1:3),tof,mu,v(1:3),v(4:6),dvdr,status_ok,dvdt)
        call check(status_ok, 'moving endpoints status_ok')
        dvdt12(:,1) = matmul(dvdr(:,1:3),rv1(4:6)) - dvdt
        dvdt12(:,2) = matmul(dvdr(:,4:6),rv2(4:6)) + dvdt
        call compare('moving endpoints', dvdt12, fd, 1.0e-8_wp)

        end subroutine test_moving_endpoints

        function transfer_velocities(t1,t2) result(v)

        !! velocities for the transfer in [[test_moving_endpoints]]

        real(wp),intent(in) :: t1 !! departure time
        real(wp),intent(in) :: t2 !! arrival time
        real(wp),dimension(6) :: v

        real(wp),dimension(:,:),allocatable :: v1,v2
        real(wp),dimension(6) :: rv1,rv2
        logical :: status_ok

        call propagate(mu,body1,t1,rv1)
        call propagate(mu,body2,t2,rv2)
        call solve_lambert_gooding(rv1(1:3),rv2(1:3),t2-t1,mu,.false.,0,v1,v2,status_ok)
        call check(status_ok, 'moving endpoints solution')
        v = [v1(:,1),v2(:,1)]

        end function transfer_velocities

        subroutine test_singular()

        !! cases where the partials do not exist, or the inputs are not valid

        real(wp),dimension(3),parameter :: r = [7000.0_wp, 1000.0_wp, 2000.0_wp]
        real(wp),dimension(3),parameter :: v = [1.0_wp, 7.0_wp, 0.5_wp]

        call check_singular(r,-1.5_wp*r,3000.0_wp,mu)   ! 180 deg
        call check_singular(r, 1.5_wp*r,3000.0_wp,mu)   ! 0 or 360 deg
        call check_singular(r,r,3000.0_wp,mu)
        call check_singular(r,[zero,zero,zero],3000.0_wp,mu)
        call check_singular([zero,zero,zero],r,3000.0_wp,mu)
        call check_singular(r,v*1000.0_wp,zero,mu)
        call check_singular(r,v*1000.0_wp,3000.0_wp,zero)

        end subroutine test_singular

        subroutine check_singular(r1,r2,tof,mu)

        real(wp),dimension(3),intent(in) :: r1,r2
        real(wp),intent(in) :: tof,mu

        real(wp),dimension(3),parameter :: v = [1.0_wp, 7.0_wp, 0.5_wp]
        real(wp),dimension(6,6) :: dvdr
        real(wp),dimension(6) :: dvdt,dvdmu
        logical :: status_ok

        call lambert_partials(r1,r2,tof,mu,v,v,dvdr,status_ok,dvdt,dvdmu)
        call check(.not. status_ok, 'singular case status_ok')
        call check(all(dvdr==zero) .and. all(dvdt==zero) .and. all(dvdmu==zero), 'singular case outputs')

        end subroutine check_singular

        subroutine compare(name,actual,expected,tol)
        !! stop if the matrices are not the same (also if there are any NaNs)
        character(len=*),intent(in) :: name
        real(wp),dimension(:,:),intent(in) :: actual,expected
        real(wp),intent(in) :: tol !! tolerance, relative to the largest expected value in each column
        integer :: i
        do i = 1, size(expected,2)
            if (.not. all(abs(actual(:,i)-expected(:,i)) <= tol*maxval(abs(expected(:,i))))) then
                write(*,*) 'error in '//name//', column ', i, ': ', &
                            maxval(abs(actual(:,i)-expected(:,i)))/maxval(abs(expected(:,i)))
                error stop 'lambert_partials_test failed: partial derivatives'
            end if
        end do
        end subroutine compare

        subroutine check(passed,name)
        !! stop if a check did not pass
        logical,intent(in) :: passed
        character(len=*),intent(in) :: name
        if (.not. passed) then
            write(*,*) 'error in '//name
            error stop 'lambert_partials_test failed'
        end if
        end subroutine check

    end program lambert_partials_test
!*****************************************************************************************
