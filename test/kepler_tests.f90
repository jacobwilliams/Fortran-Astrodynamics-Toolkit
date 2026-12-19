!*****************************************************************************************
!> author: Jacob Williams
!
!  Propagate a state using the various kepler methods and compare.

    program kepler_tests

    use kind_module,    only: wp
    use gooding_module
    use kepler_module
    use conversion_module
    use random_module
    use numbers_module

    implicit none

    real(wp),parameter :: dt1 = 0.74060940549140621E+06_wp !! time step (sec)
    real(wp),dimension(6),parameter :: rv1 = [  0.14624621707935020E+06_wp,&
                                                -0.20413097635909508E+04_wp,&
                                                -0.13806223844513239E+06_wp,&
                                                0.82912050920300651E+00_wp,&
                                                0.10284105194164532E+01_wp,&
                                                -0.19717889495193228E+01_wp ] !! initial state [km,km/s]

    logical,parameter :: run_all = .true.  !! run the full set of tests
    real(wp),parameter :: mu = 398600.0_wp !! Earth grav param.
    integer,parameter :: n_cases = 10000   !! number of cases to run
    integer,parameter :: n_methods = 4 !! number of kepler methods to test
    character(len=*),dimension(n_methods),parameter :: methods = ['gooding  ',&
                                                                  'shepperd ',&
                                                                  'goodyear ',&
                                                                  'classical'] !! method names

    integer :: i  !! counter
    real(wp) :: alpha,rp,inc,raan,w,tau,sma,per,dt
    real(wp),dimension(6) :: rv  !! cartesian state
    real(wp),dimension(6) :: e   !! universal elements
    real(wp),dimension(6) :: err !! state error estimate
    real(wp),dimension(n_methods,n_cases) :: pos_err,vel_err
    integer,dimension(n_methods,n_cases) :: istats
    integer :: imethod,istat

    pos_err = zero
    vel_err = zero
    istats  = 0

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' kepler_tests'
    write(*,*) '---------------'
    write(*,*) ''

    write(*,*) ''
    write(*,*) ' Unusual case ...'
    write(*,*) ''
    do imethod = 1,n_methods
        call prop_error(rv1,dt1,imethod,err,istat)
        write(*,'(A,1X,6(E30.17,1X),I5)') trim(methods(imethod))//' err:  ', err, istat
    end do
    write(*,*) ''

    call test_partials()
    call test_small_time_steps()
    call test_difficult_cases()

    if (run_all) then

        write(*,*) ''
        write(*,*) ' All cases ...'
        write(*,*) ''

        do i = 1, n_cases

            ! get random elements:
            rp = get_random_number(7000.0_wp,100000.0_wp)
            if (get_random_number(0.0_wp,1.0_wp)>0.5_wp) then
                ! ellipse
                sma = get_random_number(rp, 1000000.0_wp)
                per = twopi*sqrt(sma**3/mu)
                tau = get_random_number(0.0_wp,per)
                dt = get_random_number(0.0_wp,per)
            else
                ! hyperbola
                sma = get_random_number(-1000000.0_wp,-rp)
                tau = get_random_number(0.0_wp,10.0_wp) * day2sec
                dt = get_random_number(0.0_wp,10.0_wp) * day2sec
            end if
            alpha = mu / sma
            ! add a specific test for a parabola (a=0)
            if (i==n_cases) then  ! the last one
                alpha = zero
            end if
            inc   = get_random_number(0.0_wp, pi)
            raan  = get_random_number(0.0_wp, twopi)
            w     = get_random_number(0.0_wp, twopi)

            e = [alpha,rp,inc,raan,w,tau]

            call els3pv (mu, e, rv)

            do imethod = 1,n_methods
                call prop_error(rv,dt,imethod,err,istats(imethod,i))
                pos_err(imethod,i) = norm2(err(1:3))
                vel_err(imethod,i) = norm2(err(4:6))

                if (istats(imethod,i) /= 0 .or. pos_err(imethod,i)>one .or. vel_err(imethod,i)>one) then
                    write(*,*) ''
                    write(*,*) 'error for method: '//trim(methods(imethod))
                    write(*,*) 'i: ', i
                    write(*,'(A,1X,I6)')           'istat   =', istats(imethod,i)
                    write(*,'(A,1X,*(E30.16,1X))') 'e       =',e
                    write(*,'(A,1X,*(E30.16,1X))') 'pos err =',err(1:3)
                    write(*,'(A,1X,*(E30.16,1X))') 'vel err =',err(4:6)
                    write(*,*) ''
                    write(*,'(A,1X,*(E30.17,1X))') 'rv   (km,km/s) = ',rv
                    write(*,'(A,1X,*(E30.17))')    'dt (sec)       = ', dt
                    if (e(1)/=zero) write(*,'(A,1X,*(E30.17))')    'sma  (km)      = ', mu / e(1)
                    write(*,'(A,1X,*(E30.17))')    'rp   (km)      = ', e(2)
                    write(*,'(A,1X,*(E30.17))')    'inc  (deg)     = ', e(3) * rad2deg
                    write(*,'(A,1X,*(E30.17))')    'raan (deg)     = ', e(4) * rad2deg
                    write(*,'(A,1X,*(E30.17))')    'w    (deg)     = ', e(5) * rad2deg
                    write(*,'(A,1X,*(E30.17))')    'tau  (days)    = ', e(6) * sec2day
                    write(*,*) ''
                    !stop
                end if

            end do

        end do

        ! results:
        write(*,*) ''
        write(*,*) '-------------------'
        do imethod = 1,n_methods
            do i = 1, n_cases
                if (istats(imethod,i)/=0) &
                    write(*,'(A,E30.16,1X,I5)') trim(methods(imethod))//' pos error: ', pos_err(imethod,i), istats(imethod,i)
            end do
            write(*,*) ''
        end do
        do imethod = 1,n_methods
            do i = 1, n_cases
                if (istats(imethod,i)/=0) &
                    write(*,'(A,E30.16,1X,I5)') trim(methods(imethod))//' vel error: ', vel_err(imethod,i), istats(imethod,i)
            end do
            write(*,*) ''
        end do
        write(*,*) '-------------------'
        write(*,*) ''

        write(*,*) ''
        write(*,*) 'summary'
        do imethod = 1,n_methods
            write(*,*) '-------------------'
            write(*,'(A,E30.16)') trim(methods(imethod))//' max pos error: ', maxval(abs(pos_err(imethod,:)))
            write(*,'(A,E30.16)') trim(methods(imethod))//' max vel error: ', maxval(abs(vel_err(imethod,:)))
            write(*,*) '-------------------'
        end do
        write(*,*) ''

    end if

    contains

        subroutine prop_error(x0,dt,imethod,xerr,istat)

        !! propagate the state forward the backwards, and return
        !! the error vector.

        implicit none

        real(wp),dimension(6),intent(in)  :: x0
        real(wp),intent(in)               :: dt
        integer,intent(in)                :: imethod
        real(wp),dimension(6),intent(out) :: xerr
        integer,intent(out)               :: istat

        real(wp),dimension(6) :: rv2,rv3,rv4

        real(wp),parameter :: tol = 1.0e-15_wp !! tolerance for goodyear

        istat = 0

        select case (imethod)
        case(1)
            call propagate(mu,x0,dt,rv2)
            call propagate(mu,rv2,-dt,rv3)
        case(2)
            call kepler_shepperd(mu,x0,dt,rv2,istat)
            call kepler_shepperd(mu,rv2,-dt,rv3,istat)
        case(3)
            call kepler_goodyear_stienon_klumpp(x0,dt,mu,tol,rv2)
            call kepler_goodyear_stienon_klumpp(rv2,-dt,mu,tol,rv3)
        case(4)
            call kepler_classical(x0,dt,mu,rv2)
            call kepler_classical(rv2,-dt,mu,rv3)
        case default
            error stop 'invalid method'
        end select

        xerr = rv3 - x0

        end subroutine prop_error

        subroutine test_difficult_cases()

        !! compare [[kepler_classical]], [[kepler_shepperd]], and
        !! [[kepler_goodyear_stienon_klumpp]] to the Gooding method ([[propagate]])
        !! for cases that are difficult to converge.

        real(wp),dimension(8),parameter :: eccs = [0.1_wp, 0.9_wp, 0.999_wp, 0.99999_wp, &
                                                   1.0001_wp, 1.1_wp, 2.0_wp, 20.0_wp] !! eccentricities
        real(wp),dimension(8),parameter :: ms = [0.001_wp, 0.1_wp, 1.0_wp, 3.0_wp, &
                                                 3.3_wp, 100.0_wp, 10000.0_wp, 1.0e12_wp] !! time steps (mean anomaly) [rad]
        real(wp),dimension(5),parameter :: taus = [-3.0_wp, -0.2_wp, zero, 0.01_wp, 2.5_wp] !! initial mean anomaly [rad]
        real(wp),parameter :: rp = 10000.0_wp !! periapsis radius [km]

        !> hyperbolic orbits (state and time step) that used to fail. the first four are for
        !> [[kepler_shepperd]] (two due to the step having the wrong sign, and two due to loss of
        !> precision far from the solution). the last two are for [[kepler_goodyear_stienon_klumpp]]
        !> (near-parabolic, where the series overflowed).
        real(wp),dimension(7,6),parameter :: hyperbolic_cases = reshape([&
             1.1889266589254908E+04_wp, -1.1444293555291479E+04_wp,  1.0410328237195112E+04_wp, &
            -5.0071259106576713E+00_wp,  3.9690405774612483E+00_wp, -5.2304267919143284E+00_wp, &
             5.6963848506555965E+04_wp, &
            -2.1277824595018210E+04_wp,  2.4718734059588613E+04_wp, -2.5652159861860968E+04_wp, &
            -1.7371715248536772E+00_wp,  5.1445829420980029E+00_wp, -2.1839687333505267E+00_wp, &
            -1.6343455124039066E+05_wp, &
             4.8552550984070418E+04_wp, -2.8112614765662915E+04_wp,  4.9865427765435299E+04_wp, &
             3.2678069243416219E-01_wp,  3.0485922857376888E+00_wp,  2.3393247344779540E+00_wp, &
             1.4559289519919868E+05_wp, &
            -1.4592648696511689E+04_wp,  1.4658101804394055E+04_wp, -2.0055681061391959E+04_wp, &
             2.1605945679776100E+00_wp,  3.5666196593732369E-01_wp, -6.7899187162360652E+00_wp, &
            -5.5486654563199736E+04_wp, &
            -7.9903859053295225E+07_wp, -2.6128873545275614E+07_wp, -1.9315907460082531E+07_wp, &
             1.0091133071738781E-01_wp,  3.3316460043940010E-02_wp,  2.5249665061984925E-02_wp, &
             1.4699322751443284E+09_wp, &
             5.4861301612348035E+07_wp,  2.9479230332365304E+08_wp, -1.3686510947798392E+07_wp, &
             1.0514497363481125E-02_wp,  5.7404991025635073E-02_wp, -2.4779897546228780E-03_wp, &
            -7.0278554947310438E+09_wp],[7,6])
        real(wp),parameter :: mu2 = 398600.4418_wp !! grav param for `hyperbolic_cases`

        real(wp),dimension(6) :: x0,xf,xf2
        real(wp) :: a,n,dt
        integer :: i,j,k,l,istat

        ! this one used to fail going backwards in kepler_classical:
        x0 = [-0.12960704098366326E+06_wp, -0.33448973393604648E+06_wp, -0.64937236806761194E+06_wp, &
               0.38447272041579067E+00_wp,  0.24631520066665014E+00_wp,  0.56807850012001393E+00_wp]
        dt = 0.18778112500549315E+07_wp
        call kepler_classical(x0,dt,mu,xf)
        call kepler_classical(xf,-dt,mu,xf2)
        call compare('kepler_classical',xf2,x0)

        do i = 1, size(hyperbolic_cases,2)
            x0 = hyperbolic_cases(1:6,i)
            dt = hyperbolic_cases(7,i)
            call propagate(mu2,x0,dt,xf2)
            call kepler_goodyear_stienon_klumpp(x0,dt,mu2,1.0e-15_wp,xf)
            call compare('kepler_goodyear_stienon_klumpp',xf,xf2)
            call kepler_classical(x0,dt,mu2,xf)
            call compare('kepler_classical',xf,xf2)
            call kepler_shepperd(mu2,x0,dt,xf,istat)
            if (istat/=0) error stop 'kepler_tests failed: shepperd istat'
            call compare('kepler_shepperd',xf,xf2)
        end do

        do i = 1, size(eccs)
            a = rp/(one-eccs(i))
            n = sqrt(mu/abs(a)**3)
            do j = 1, size(taus)
                call els3pv(mu, [mu/a, rp, one, two, three, taus(j)/n], x0)
                do k = 1, size(ms)
                    ! for multiple revs of a highly eccentric orbit, the result is
                    ! too sensitive to rounding in the initial state to compare:
                    if (eccs(i)>0.99_wp .and. eccs(i)<one .and. ms(k)>10.0_wp) cycle
                    ! the last one is only for hyperbolic orbits:
                    if (eccs(i)<one .and. k==size(ms)) cycle
                    do l = -1, 1, 2
                        dt = l*ms(k)/n
                        call propagate(mu,x0,dt,xf2)
                        call kepler_goodyear_stienon_klumpp(x0,dt,mu,1.0e-15_wp,xf)
                        call compare('kepler_goodyear_stienon_klumpp',xf,xf2)
                        call kepler_classical(x0,dt,mu,xf)
                        call compare('kepler_classical',xf,xf2)
                        call kepler_shepperd(mu,x0,dt,xf,istat)
                        if (istat/=0) error stop 'kepler_tests failed: shepperd istat'
                        call compare('kepler_shepperd',xf,xf2)
                    end do
                end do
            end do
        end do

        write(*,*) 'difficult cases: passed'

        end subroutine test_difficult_cases

        subroutine compare(name,x,x_exact)
        !! stop if the states are not the same (also if there are any NaNs)
        character(len=*),intent(in) :: name
        real(wp),dimension(6),intent(in) :: x,x_exact
        real(wp),parameter :: tol = 1.0e-6_wp !! relative tolerance. near-parabolic orbits are
                                              !! sensitive to rounding in the initial state
        if (.not. (norm2(x(1:3)-x_exact(1:3)) <= tol*norm2(x_exact(1:3)) .and. &
                   norm2(x(4:6)-x_exact(4:6)) <= tol*norm2(x_exact(4:6)))) then
            write(*,*) 'actual:   ', x
            write(*,*) 'expected: ', x_exact
            error stop 'kepler_tests failed: '//name
        end if
        end subroutine compare

        subroutine test_partials()

        !! check the partial derivatives from [[kepler_shepperd]]
        !! and [[kepler_goodyear_stienon_klumpp]].

        real(wp),parameter :: tol = 1.0e-15_wp !! tolerance for goodyear
        real(wp),parameter :: r = 8000.0_wp !! [km]
        real(wp),parameter :: vc = sqrt(mu/r) !! circular velocity [km/s]
        real(wp),parameter :: h = 1.0e-3_wp !! finite difference step (relative)

        !> velocity magnitude (relative to the circular velocity):
        !> circular, elliptical, near-parabolic, parabolic, and hyperbolic
        real(wp),dimension(6),parameter :: vels = [one, 1.1_wp, 1.35_wp, 1.4142_wp, sqrt(two), 2.0_wp]
        !> time steps [sec] (the last one is multiple revs for the first two orbits)
        real(wp),dimension(5),parameter :: dts = [100.0_wp, 3000.0_wp, -3000.0_wp, -20000.0_wp, 40000.0_wp]

        real(wp),dimension(6) :: x0,xf,xf2,scale,dmu,dmu_fd
        real(wp),dimension(6,6) :: stm,stm2,stm_fd,jac
        real(wp),dimension(6,-3:3) :: f
        integer :: i,j,k,l,istat

        ! symplectic matrix:
        jac = zero
        jac(1:3,4:6) =  identity_3x3
        jac(4:6,1:3) = -identity_3x3

        do i = 1, size(vels)

            ! (not at periapsis, and not in a coordinate plane)
            x0(1:3) = r*[2.0_wp, -1.0_wp, 2.0_wp]/3.0_wp
            x0(4:6) = vels(i)*vc*[0.48_wp, 0.8_wp, 0.36_wp]
            scale   = [r,r,r,vc,vc,vc] ! so that all the elements are comparable

            do j = 1, size(dts)

                call kepler_shepperd(mu,x0,dts(j),xf,istat)
                if (istat/=0) error stop 'kepler_tests failed: shepperd istat'
                call kepler_shepperd(mu,x0,dts(j),xf2,istat,stm)
                if (istat/=0 .or. any(xf2/=xf)) error stop 'kepler_tests failed: shepperd state'

                call kepler_goodyear_stienon_klumpp(x0,dts(j),mu,tol,xf)
                call kepler_goodyear_stienon_klumpp(x0,dts(j),mu,tol,xf2,stm2,dmu)
                if (any(xf2/=xf)) error stop 'kepler_tests failed: goodyear state'

                ! finite differences:
                do k = 1, 6
                    do l = -3, 3
                        xf = x0
                        xf(k) = xf(k) + l*h*fd_scale(j)*scale(k)
                        call kepler_goodyear_stienon_klumpp(xf,dts(j),mu,tol,f(:,l))
                    end do
                    stm_fd(:,k) = central_difference(f,h*fd_scale(j))
                end do
                do l = -3, 3
                    call kepler_goodyear_stienon_klumpp(x0,dts(j),mu*(one+l*h*fd_scale(j)),tol,f(:,l))
                end do
                dmu_fd = central_difference(f,h*fd_scale(j)) / scale
                dmu    = dmu * mu / scale

                do k = 1, 6
                    stm(:,k)    = stm(:,k)  * scale(k) / scale
                    stm2(:,k)   = stm2(:,k) * scale(k) / scale
                    stm_fd(:,k) = stm_fd(:,k) / scale
                end do

                call check_partials('shepperd vs goodyear stm', stm, stm2, 1.0e-10_wp)
                call check_partials('shepperd stm', stm, stm_fd, 1.0e-6_wp)
                call check_partials('goodyear stm', stm2, stm_fd, 1.0e-6_wp)
                call check_partials('goodyear drvf_dmu', reshape(dmu,[6,1]), reshape(dmu_fd,[6,1]), 1.0e-6_wp)

                ! the stm is symplectic:
                if (.not. maxval(abs(matmul(transpose(stm),matmul(jac,stm))-jac)) <= &
                          1.0e-12_wp*maxval(abs(stm))**2) error stop 'kepler_tests failed: stm is not symplectic'

            end do

        end do

        write(*,*) 'partial derivatives: passed'

        end subroutine test_partials

        pure function fd_scale(j) result(s)
        !! smaller finite difference steps for the longer time steps
        integer,intent(in) :: j
        real(wp) :: s
        s = merge(one, 0.1_wp, j<=3)
        end function fd_scale

        pure function central_difference(f,h) result(df)
        !! sixth-order central difference
        real(wp),dimension(6,-3:3),intent(in) :: f
        real(wp),intent(in) :: h
        real(wp),dimension(6) :: df
        df = (45.0_wp*(f(:,1)-f(:,-1)) - 9.0_wp*(f(:,2)-f(:,-2)) + (f(:,3)-f(:,-3))) / (60.0_wp*h)
        end function central_difference

        subroutine check_partials(name,actual,expected,tol)
        !! stop if the matrices are not the same (also if there are any NaNs)
        character(len=*),intent(in) :: name
        real(wp),dimension(:,:),intent(in) :: actual,expected
        real(wp),intent(in) :: tol !! tolerance, relative to the largest expected value
        real(wp) :: err
        err = maxval(abs(actual-expected)) / maxval(abs(expected))
        if (.not. all(abs(actual-expected) <= tol*maxval(abs(expected)))) then
            write(*,*) 'error in '//name//': ', err
            error stop 'kepler_tests failed: partial derivatives'
        end if
        end subroutine check_partials

        subroutine test_small_time_steps()

        !! for very small time steps, the state and stm are linear in `dt`

        real(wp),dimension(5),parameter :: dts = [zero, 1.0e-12_wp, 1.0e-9_wp, -1.0e-8_wp, 1.0e-7_wp] !! [sec]

        real(wp),dimension(6) :: x0,xf,x_exact
        real(wp),dimension(6,6) :: stm,stm_exact
        integer :: i,istat

        x0 = [7000.0_wp, 100.0_wp, -50.0_wp, 0.1_wp, 7.5_wp, 1.0_wp]

        do i = 1, size(dts)
            x_exact = x0 + dts(i)*[x0(4:6), -mu*x0(1:3)/norm2(x0(1:3))**3]
            stm_exact = identity_6x6
            stm_exact(1:3,4:6) = dts(i)*identity_3x3

            call kepler_shepperd(mu,x0,dts(i),xf,istat,stm)
            if (istat/=0) error stop 'kepler_tests failed: shepperd small time step istat'
            call check_small('shepperd',xf,x_exact,stm,stm_exact)
            call kepler_goodyear_stienon_klumpp(x0,dts(i),mu,1.0e-15_wp,xf,stm)
            call check_small('goodyear',xf,x_exact,stm,stm_exact)
        end do

        write(*,*) 'small time steps: passed'

        end subroutine test_small_time_steps

        subroutine check_small(name,xf,x_exact,stm,stm_exact)
        character(len=*),intent(in) :: name
        real(wp),dimension(6),intent(in) :: xf,x_exact
        real(wp),dimension(6,6),intent(in) :: stm,stm_exact
        if (.not. (norm2(xf(1:3)-x_exact(1:3)) <= 1.0e-11_wp .and. &
                   norm2(xf(4:6)-x_exact(4:6)) <= 1.0e-14_wp .and. &
                   maxval(abs(stm-stm_exact)) <= 1.0e-12_wp)) then
            write(*,*) xf-x_exact
            write(*,*) maxval(abs(stm-stm_exact))
            error stop 'kepler_tests failed: small time step: '//name
        end if
        end subroutine check_small

    end program kepler_tests
!*****************************************************************************************
