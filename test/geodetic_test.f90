!*****************************************************************************************
!>
!  Unit test for the [[geodesy_module]] geodetic routines.

program geodetic_test

    use kind_module,    only: wp
    use random_module,  only: get_random_number
    use math_module,    only: wrap_angle
    use geodesy_module
    use numbers_module
    use conversion_module
    use vector_module
    use ieee_arithmetic, only: ieee_is_nan

    implicit none

    integer,parameter :: n_repeat = 1000  !! number of times to repeat speed test
    real(wp) :: ax  = 6378137.0_wp    !! Ellipsoid : WGS84 Equatorial radius
    real(wp) :: ay  = 6378137.0_wp    !! Ellipsoid : WGS84 Equatorial radius (same)
    real(wp) :: b   = 6356752.3142_wp !! Ellipsoid : WGS84 Polar radius
    real(wp),parameter :: tol = 1.0e-15_wp !! tolerance
    real(wp),parameter :: test_tol = 1.0e-6_wp !! tolerance for a failed test
    real(wp),parameter :: recon_tol = 1.0e-4_wp !! tolerance for cartesian reconstruction (m)
    real(wp),dimension(*),parameter :: h_equator = [4.0e5_wp, 0.0_wp, -1.0e6_wp, -3.0e6_wp, &
                                                    -5.0e6_wp, -6.3e6_wp, -6.35e6_wp] !! altitudes for the equatorial plane tests (m)

    real(wp) :: h, tmp, phi, lambda, phi_, lambda_, h_
    real(wp) :: phi_error, lambda_error, h_error
    integer :: i !! counter
    real(wp),dimension(3) :: err !! error vector
    real(wp),dimension(3) :: r !! cartesian position vector
    real(wp),dimension(3) :: r2 !! cartesian position vector from the computed geodetic coordinates
    real(wp) :: h_min !! lower bound on altitude for the round-trip tests
    integer :: ih, ilat, ilon, iz !! counters
    integer :: isize !! size if `iseed`
    integer,dimension(:),allocatable :: iseed !! for random number generator
    integer :: icase, imethod
    character(len=:),allocatable :: method

    real(wp) :: tstart, tstop

    call random_seed(size=isize)
    allocate(iseed(isize)); iseed = 42

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' geodetic_test'
    write(*,*) '---------------'
    write(*,*) ''

    write(*,*) ''
    write(*,*) ' 0. Test case 1 : Triaxial'
    write(*,*) ''

    ax = 6378137.0_wp  ! earth
    ay = 6378102.0_wp
    b  = 6356752.0_wp

   do icase = 1, 16

        select case (icase)
        case(1); r  = [-5734871.6046899008_wp, -2808462.3459780114_wp, 2937.9300139431466_wp]
        case(2); call geodetic_to_cartesian_triaxial(ax, ay, b, 30.0_wp*deg2rad, 30.0_wp*deg2rad, 1.0_wp, r)
        case(3)
            ! europa test case 1
            ax = 1562.6_wp
            ay = 1560.3_wp
            b  = 1559.5_wp
            r = [0.0_wp,0.0_wp,-1659.5_wp]  ! -90, 0, 100
        case(4)
            ! europa test case 2
            r = [535.0431623013602_wp, 1465.9544864619536_wp, 567.2596924930767_wp] ! 20, 70, 100
        case(5);  r = [2000.0_wp, 2000.0_wp, 2000.0_wp]
        case(6);  r = [2000.0_wp, 0.0_wp,    0.0_wp   ]
        case(7);  r = [0.0_wp,    2000.0_wp, 0.0_wp   ]
        case(8);  r = [0.0_wp,    0.0_wp,    2000.0_wp]
        case(9);  r = [2000.0_wp, 0.0_wp,    2000.0_wp]
        case(10); r = [0.0_wp,    0.0_wp,    0.0_wp   ]

        case(11); r = [-2000.0_wp, 0.0_wp,    0.0_wp   ]
        case(12); r = [0.0_wp,    -2000.0_wp, 0.0_wp   ]
        case(13); r = [0.0_wp,    0.0_wp,    -2000.0_wp]

        case(14); r = [2000.0_wp, 2000.0_wp, 0.0_wp   ]
        case(15); r = [0.0_wp,    2000.0_wp, 2000.0_wp]
        case(16)
            ax = 6378137.0_wp ! earth
            ay = 6378102.0_wp
            b  = 6356752.0_wp
            r = [1.0_wp,    2.0_wp,    3.0_wp   ] ! inside the body

        end select

        write(*,'(1p,A26,1X,*(A26,1X))') 'Method', 'Lat (deg)', 'Long (deg)', 'Alt (m)'
        do imethod = 1, 4
            select case (imethod)
                case(1); method = 'Panou'
                case(2); method = 'Bektas'
                case(3); method = 'CartesianIntoGeodeticI'
                case(4); method = 'CartesianIntoGeodeticII'
            end select
            select case (imethod)
                case(1); call cartesian_to_geodetic_triaxial(  ax, ay, b, r, tol, phi_, lambda_, h_)
                case(2); call cartesian_to_geodetic_triaxial_2(ax, ay, b, r, tol, phi_, lambda_, h_)
                case(3); call CartesianIntoGeodeticI(          ax, ay, b, r, phi_, lambda_, h_, tol)
                case(4); call CartesianIntoGeodeticII(         ax, ay, b, r, phi_, lambda_, h_, tol)
            end select
            write(*,'(1p,A26,1X,*(E26.16,1X))') method, phi_*rad2deg, lambda_*rad2deg, h_
            call geodetic_to_cartesian_triaxial(ax, ay, b, phi_, lambda_, h_, r2)
            if (.not. (norm2(r2 - r) <= recon_tol)) then ! also fails for NaNs
                write(*,*) 'r      = ', r
                write(*,*) 'r2     = ', r2
                error stop 'FAILURE'
            end if
        end do
        write(*,*) ''

    end do

   ! From C++ code:
   !  Latitude (rad) = 0.000463181
   !  Longitude (rad) = -2.686201153
   !  Altitude = 7495.954101011

    write(*,*) ''
    write(*,*) ' 1. Triaxial'
    write(*,*) ''

    ax  = 6378137.0_wp    ! make it a triaxial ellipsoid
    ay  = 6378102.0_wp    ! see: https://link.springer.com/article/10.1007/s10291-020-01033-7/tables/1
    b   = 6356752.0_wp

    ! The geodetic coordinates of a point are only unique if it is no deeper than the
    ! minimum radius of curvature of the ellipsoid (b**2/ax).
    ! Deeper than that, multiple (phi,lambda,h) can give the same cartesian point,
    ! so the original coordinates can't necessarily be recovered (those points are
    ! tested separately below). The 0.95 is to stay away from the limit, where the
    ! problem is ill-conditioned.
    h_min = -0.95_wp * b**2 / ax

    write(*,'(A40,1X,A30,1X,A17)') 'Test', 'Max error', 'cases/sec'
    do icase = 1,4

        select case (icase)
        case(1); method = 'Panou'
        case(2); method = 'Bektas'
        case(3); method = 'CartesianIntoGeodeticI'
        case(4); method = 'CartesianIntoGeodeticII'
        end select

        call random_seed(put=iseed)
        tmp = zero
        call cpu_time(tstart)
        do i = 1, n_repeat

            ! points inside and outside the body:
            h      = get_random_number(h_min, 6356752.0_wp)
            lambda = get_random_number(-180.0_wp, 180.0_wp) * deg2rad
            phi    = get_random_number(-90.0_wp, 90.0_wp) * deg2rad
            call geodetic_to_cartesian_triaxial(ax, ay, b, phi, lambda, h, r)

            select case (icase)
            case(1); call cartesian_to_geodetic_triaxial(  ax, ay, b, r, tol, phi_, lambda_, h_)
            case(2); call cartesian_to_geodetic_triaxial_2(ax, ay, b, r, tol, phi_, lambda_, h_)
            case(3); call CartesianIntoGeodeticI(          ax, ay, b, r, phi_, lambda_, h_, tol)
            case(4); call CartesianIntoGeodeticII(         ax, ay, b, r, phi_, lambda_, h_, tol)
            end select
            phi_error    = rel_error(phi_ ,    phi,    .true.)
            lambda_error = rel_error(lambda_ , lambda, .true.)
            h_error      = rel_error(h_ ,      h,      .false.)
            err = [phi_error,lambda_error,h_error]

            if (any(abs(err) > test_tol) .or. any(ieee_is_nan(err))) then
                write(*,*) ''
                write(*,*) 'error for '//method, ', case', i
                write(*,*) 'r      = ', r
                write(*,*) 'h      = ', h,      h_,      h-h_
                write(*,*) 'lambda = ', lambda, lambda_, lambda-lambda_
                write(*,*) 'phi    = ', phi,    phi_,    phi-phi_
                write(*,*) 'err    = ', err
                error stop 'FAILURE'
            end if
            tmp = max(tmp , maxval(abs(err))) !compute something so loop isn't optimized away

        end do
        call cpu_time(tstop)
        write(*,'(A40,1X,E30.16,1X,F17.1,1X,A)') method//' : Consistency', tmp, n_repeat/(tstop-tstart), 'cases/sec'

    end do

    ! Deep interior points, where the geodetic coordinates are not unique.
    do icase = 1, 4
        select case (icase)
        case(1); method = 'Panou'
        case(2); method = 'Bektas'
        case(3); method = 'CartesianIntoGeodeticI'
        case(4); method = 'CartesianIntoGeodeticII'
        end select
        tmp = zero
        call check_reconstruction(icase, [19525.515788707926_wp, 9363.124803847831_wp, 3393.8605193824314_wp], &
                                  -6356751.751340983_wp, tmp)
        do ih = 1, 3
            select case (ih)
            case(1); h = -6356751.0_wp
            case(2); h = -6350000.0_wp
            case(3); h = -6340000.0_wp
            end select
            do ilat = -80, 80, 20
                do ilon = -170, 170, 20
                    call geodetic_to_cartesian_triaxial(ax, ay, b, ilat*deg2rad, ilon*deg2rad, h, r)
                    call check_reconstruction(icase, r, h, tmp)
                end do
            end do
        end do
        write(*,'(A40,1X,E30.16,1X,A)') method//' : Deep interior', tmp, 'm (max reconstruction error)'
    end do

    ! Points on the equatorial plane (z=0), and just off of it, inside and outside the body.
    ! (the points on the x and y axes are special cases, and are tested above)
    do icase = 1, 4
        select case (icase)
        case(1); method = 'Panou'
        case(2); method = 'Bektas'
        case(3); method = 'CartesianIntoGeodeticI'
        case(4); method = 'CartesianIntoGeodeticII'
        end select
        tmp = zero
        do ih = 1, size(h_equator)
            do ilon = -170, 170, 20
                do iz = -1, 1
                    call geodetic_to_cartesian_triaxial(ax, ay, b, zero, ilon*deg2rad, h_equator(ih), r)
                    r(3) = iz * 1.0e-9_wp
                    call check_reconstruction(icase, r, h_equator(ih), tmp)
                end do
            end do
        end do
        write(*,'(A40,1X,E30.16,1X,A)') method//' : Equator', tmp, 'm (max reconstruction error)'
    end do

    write(*,*) ''

    write(*,'(A40,1X,A30,1X,A17)') 'Test', 'Max error', 'cases/sec'
    do icase = 1,4

        select case (icase)
        case(1); method = 'Panou'
        case(2); method = 'Bektas'
        case(3); method = 'CartesianIntoGeodeticI'
        case(4); method = 'CartesianIntoGeodeticII'
        end select

        call random_seed(put=iseed)
        tmp = zero
        call cpu_time(tstart)
        do i = 1, n_repeat

            ! outside the body only:
            h      = get_random_number(1.0_wp, 10000.0_wp)
            lambda = get_random_number(-180.0_wp, 180.0_wp) * deg2rad
            phi    = get_random_number(-90.0_wp, 90.0_wp) * deg2rad
            call geodetic_to_cartesian_triaxial(ax, ay, b, phi, lambda, h, r)

            select case (icase)
            case(1); call cartesian_to_geodetic_triaxial(  ax, ay, b, r, tol, phi_, lambda_, h_)
            case(2); call cartesian_to_geodetic_triaxial_2(ax, ay, b, r, tol, phi_, lambda_, h_)
            case(3); call CartesianIntoGeodeticI(          ax, ay, b, r, phi_, lambda_, h_, tol)
            case(4); call CartesianIntoGeodeticII(         ax, ay, b, r, phi_, lambda_, h_, tol)
            end select
            phi_error    = rel_error(phi_ ,    phi,    .true.)
            lambda_error = rel_error(lambda_ , lambda, .true.)
            h_error      = rel_error(h_ ,      h,      .false.)
            err = [phi_error,lambda_error,h_error]

            if (any(abs(err) > test_tol) .or. any(ieee_is_nan(err))) then
                write(*,*) ''
                write(*,*) 'error for '//method, ', case', i
                write(*,*) 'r      = ', r
                write(*,*) 'h      = ', h,      h_,      h-h_
                write(*,*) 'lambda = ', lambda, lambda_, lambda-lambda_
                write(*,*) 'phi    = ', phi,    phi_,    phi-phi_
                write(*,*) 'err    = ', err
                error stop 'FAILURE'
            end if
            tmp = max(tmp , maxval(abs(err))) !compute something so loop isn't optimized away

        end do
        call cpu_time(tstop)
        write(*,'(A40,1X,E30.16,1X,F17.1,1X,A)') method//' : Consistency', tmp, n_repeat/(tstop-tstart), 'cases/sec'

    end do

    write(*,*) ''

    ! call random_seed(put=iseed)
    ! tmp = zero
    ! call cpu_time(tstart)
    ! do i = 1, n_repeat

    !     h      = get_random_number(1.0_wp, 10000.0_wp)
    !     lambda = get_random_number(0.0_wp, 360.0_wp) * deg2rad
    !     phi    = get_random_number(-90.0_wp, 90.0_wp) * deg2rad

    !     call geodetic_to_cartesian_triaxial(ax, ay, b, phi, lambda, h, r)
    !     call cartesian_to_geodetic_triaxial(ax, ay, b, r, tol, phi_, lambda_, h_)

    !     phi_error    = rel_error(phi_ ,    phi,    .true.)
    !     lambda_error = rel_error(lambda_ , lambda, .true.)
    !     h_error      = rel_error(h_ ,      h,      .false.)
    !     err = [phi_error,lambda_error,h_error]

    !     if (any(abs(err) > test_tol) .or. any(ieee_is_nan(err))) then
    !         write(*,*) ''
    !         write(*,*) 'r      = ', r
    !         write(*,*) 'h      = ', h,      h_,      h-h_
    !         write(*,*) 'lambda = ', lambda, lambda_, lambda-lambda_
    !         write(*,*) 'phi    = ', phi,    phi_,    phi-phi_
    !         write(*,*) 'err    = ', err
    !         error stop 'FAILURE'
    !     end if
    !     tmp = tmp + norm2(err) !compute something so loop isn't optimized away

    ! end do
    ! call cpu_time(tstop)
    ! write(*,'(A40,1X,E30.16,1X,F17.1,1X,A)') 'Panou Consistency', tmp, n_repeat/(tstop-tstart), 'cases/sec'



    !----------------
    call random_seed(put=iseed)
    tmp = zero
    call cpu_time(tstart)
    do i = 1, n_repeat

        h      = get_random_number(1.0_wp, 10000.0_wp)
        lambda = get_random_number(0.0_wp, 360.0_wp) * deg2rad
        phi    = get_random_number(-90.0_wp, 90.0_wp) * deg2rad

        call geodetic_to_cartesian_triaxial(ax, ay, b, phi, lambda, h, r)
        tmp = tmp + sum(r) !compute something so loop isn't optimized away

    end do
    call cpu_time(tstop)
    write(*,'(A40,1X,E30.16,1X,F17.1,1X,A)') 'geodetic_to_cartesian_triaxial : Speed', tmp, n_repeat/(tstop-tstart), 'cases/sec'

    !----------------
    call random_seed(put=iseed)
    tmp = zero
    call cpu_time(tstart)
    do i = 1, n_repeat

        h      = get_random_number(1.0_wp, 10000.0_wp)
        lambda = get_random_number(0.0_wp, 360.0_wp) * deg2rad
        phi    = get_random_number(-90.0_wp, 90.0_wp) * deg2rad

        call geodetic_to_cartesian_triaxial_2(ax, ay, b, phi, lambda, h, r)
        tmp = tmp + sum(r) !compute something so loop isn't optimized away

    end do
    call cpu_time(tstop)
    write(*,'(A40,1X,E30.16,1X,F17.1,1X,A)') 'geodetic_to_cartesian_triaxial_2 : Speed', tmp, n_repeat/(tstop-tstart), 'cases/sec'

    write(*,*) ''

    !..... triaxial speed tests ......
    do icase = 1, 4

        select case (icase)
        case(1); method = 'Panou'
        case(2); method = 'Bektas'
        case(3); method = 'CartesianIntoGeodeticI'
        case(4); method = 'CartesianIntoGeodeticII'
        end select

        call random_seed(put=iseed)
        tmp = zero
        call cpu_time(tstart)
        do i = 1, n_repeat

            ! point on or outside the body:
            r = get_random_number(6378137.0_wp, 7378137.0_wp) * &
                    unit([get_random_number(-10000.0_wp, 10000.0_wp),&
                        get_random_number(-10000.0_wp, 10000.0_wp),&
                        get_random_number(-10000.0_wp, 10000.0_wp) ])

            select case (icase)
            case(1); call cartesian_to_geodetic_triaxial(  ax, ay, b, r, tol, phi_, lambda_, h_)
            case(2); call cartesian_to_geodetic_triaxial_2(ax, ay, b, r, tol, phi_, lambda_, h_)
            case(3); call CartesianIntoGeodeticI(          ax, ay, b, r, phi_, lambda_, h_, tol)
            case(4); call CartesianIntoGeodeticII(         ax, ay, b, r, phi_, lambda_, h_, tol)
            end select
            tmp = sin(tmp) + phi_ + lambda_ + h_ ! compute something so loop isn't optimized away

        end do
        call cpu_time(tstop)
        write(*,'(A40,1X,E30.16,1X,F17.1,1X,A)') method//' : Speed', tmp, n_repeat/(tstop-tstart), 'cases/sec'

    end do

    write(*,*) ''
    write(*,*) ' 1. Oblate Spheroid'
    write(*,*) ''

    ay  = ax ! make it an Oblate Spheroid

    !----------------
    tmp = zero
    call cpu_time(tstart)
    do i = 1, n_repeat

        h      = get_random_number(1.0_wp, 10000.0_wp)
        lambda = get_random_number(0.0_wp, 360.0_wp) * deg2rad
        phi    = get_random_number(-90.0_wp, 90.0_wp) * deg2rad

        call geodetic_to_cartesian(ax,b,phi,lambda,h,r)
        tmp = tmp + sum(r) !compute something so loop isn't optimized away

    end do
    call cpu_time(tstop)
    write(*,'(A30,1X,E30.16,1X,F17.1,1X,A)') 'geodetic_to_cartesian : Speed', tmp, n_repeat/(tstop-tstart), 'cases/sec'

    !----------------
    tmp = zero
    call cpu_time(tstart)
    do i = 1, n_repeat

        ! point on or outside the body:
        r = get_random_number(6378137.0_wp, 7378137.0_wp) * &
            unit([get_random_number(-10000.0_wp, 10000.0_wp),&
                    get_random_number(-10000.0_wp, 10000.0_wp),&
                    get_random_number(-10000.0_wp, 10000.0_wp) ])

        call heikkinen(r, ax, b, h_, lambda_, phi_)
        tmp = tmp + phi_ + lambda_ + h_ !compute something so loop isn't optimized away

    end do
    call cpu_time(tstop)
    write(*,'(A30,1X,E30.16,1X,F17.1,1X,A)') 'heikkinen : Speed', tmp, n_repeat/(tstop-tstart), 'cases/sec'

    write(*,*) ''
    write(*,*) ' 3. Comparison: heikkinen vs. Panou'
    write(*,*) ''

    tmp = zero
    call cpu_time(tstart)
    do i = 1, n_repeat

        h      = get_random_number(1.0_wp, 10000.0_wp)
        lambda = get_random_number(0.0_wp, 360.0_wp) * deg2rad
        phi    = get_random_number(-90.0_wp, 90.0_wp) * deg2rad

        call geodetic_to_cartesian_triaxial(ax, ay, b, phi, lambda, h, r)
        call cartesian_to_geodetic_triaxial(ax, ay, b, r, tol, phi_, lambda_, h_)
        call heikkinen(r, ax, b, h, lambda, phi)

        phi_error    = rel_error(phi_ ,    phi,    .true.)
        lambda_error = rel_error(lambda_ , lambda, .true.)
        h_error      = rel_error(h_ ,      h,      .false.)
        err = [phi_error,lambda_error,h_error]

        if (any(err > test_tol)) then
            write(*,*) phi_error, lambda_error, h_error
            error stop 'FAILURE'
        end if
        !write(*,*) 'err: ', err
        tmp = tmp + norm2(err) !compute something so loop isn't optimized away

    end do
    call cpu_time(tstop)
    write(*,'(A30,1X,E30.16,1X,F17.1,1X,A)') 'Comparison', tmp, n_repeat/(tstop-tstart), 'cases/sec'

    !----------------------------------------
    ay  = 6378127.0_wp  ! make it a triaxial ellipsoid

    write(*,*) ''
    write(*,*) ' 4. Comparison: Panou vs. CartesianIntoGeodeticI'
    write(*,*) ''

    tmp = zero
    call cpu_time(tstart)
    do i = 1, n_repeat

        !  what is meant by "octant" for the CartesianIntoGeodeticI inputs?
        !  the lat and long values returned are not correct for general inputs
        !  do we have to do some transformation of the inputs ???
        !  for now, just generate points from 0 -> 90 deg

        h      = get_random_number(1.0_wp, 10000.0_wp)
        lambda = get_random_number(0.0_wp, 360.0_wp) * deg2rad
        phi    = get_random_number(-90.0_wp, 90.0_wp) * deg2rad

        call geodetic_to_cartesian_triaxial(ax, ay, b, phi, lambda, h, r)
        call cartesian_to_geodetic_triaxial(ax, ay, b, r, tol, phi_, lambda_, h_)
        call CartesianIntoGeodeticI(ax, ay, b, r, phi_, lambda_, h_, tol)

        phi_error    = rel_error(phi_ ,    phi,    .true.)
        lambda_error = rel_error(lambda_ , lambda, .true.)
        h_error      = rel_error(h_ ,      h,      .false.)
        err = [phi_error,lambda_error,h_error]

        if (any(err > test_tol)) then
            write(*,*) 'x,y,z:', r
            write(*,*) 'var   ', 'CartesianIntoGeodeticI      ', 'Panou             '
            write(*,*) 'lat:  ', phi_*rad2deg,     phi*rad2deg
            write(*,*) 'lon:  ', lambda_*rad2deg , lambda*rad2deg
            write(*,*) 'alt:  ', h_ ,      h
            write(*,*) 'errors: ', phi_error, lambda_error, h_error
            error stop 'FAILURE'
        end if
        tmp = tmp + norm2(err) !compute something so loop isn't optimized away

    end do
    call cpu_time(tstop)
    write(*,'(A30,1X,E30.16,1X,F17.1,1X,A)') 'Comparison', tmp, n_repeat/(tstop-tstart), 'cases/sec'

    write(*,*) ''
    write(*,*) ' 5. Comparison: Panou vs. CartesianIntoGeodeticII'
    write(*,*) ''

    tmp = zero
    call cpu_time(tstart)
    do i = 1, n_repeat

        !  what is meant by "octant" for the CartesianIntoGeodeticI inputs?
        !  the lat and long values returned are not correct for general inputs
        !  do we have to do some transformation of the inputs ???
        !  for now, just generate points from 0 -> 90 deg

        h      = get_random_number(1.0_wp, 10000.0_wp)
        lambda = get_random_number(0.0_wp, 360.0_wp) * deg2rad
        phi    = get_random_number(-90.0_wp, 90.0_wp) * deg2rad

        call geodetic_to_cartesian_triaxial(ax, ay, b, phi, lambda, h, r)
        call cartesian_to_geodetic_triaxial(ax, ay, b, r, tol, phi_, lambda_, h_)
        call CartesianIntoGeodeticII(ax, ay, b, r, phi_, lambda_, h_, tol)

        phi_error    = rel_error(phi_ ,    phi,    .true.)
        lambda_error = rel_error(lambda_ , lambda, .true.)
        h_error      = rel_error(h_ ,      h,      .false.)
        err = [phi_error,lambda_error,h_error]

        if (any(err > test_tol)) then
            write(*,*) 'x,y,z:', r
            write(*,*) 'var   ', 'CartesianIntoGeodeticII     ', 'Panou        '
            write(*,*) 'lat:  ', phi_*rad2deg,     phi*rad2deg
            write(*,*) 'lon:  ', lambda_*rad2deg , lambda*rad2deg
            write(*,*) 'alt:  ', h_ ,      h
            write(*,*) 'errors: ', phi_error, lambda_error, h_error
            error stop 'FAILURE'
        end if
        tmp = tmp + norm2(err) !compute something so loop isn't optimized away

    end do
    call cpu_time(tstop)
    write(*,'(A30,1X,E30.16,1X,F17.1,1X,A)') 'Comparison', tmp, n_repeat/(tstop-tstart), 'cases/sec'


    !.....................
    write(*,*) ''
    write(*,*) ' 6. Comparison: Panou vs. Bektas'
    write(*,*) ''

    tmp = zero
    call cpu_time(tstart)
    do i = 1, n_repeat

        h      = get_random_number(1.0_wp, 10000.0_wp)
        lambda = get_random_number(-180.0_wp, 180.0_wp) * deg2rad
        phi    = get_random_number(-90.0_wp, 90.0_wp) * deg2rad

        call geodetic_to_cartesian_triaxial(ax, ay, b, phi, lambda, h, r)
        call cartesian_to_geodetic_triaxial(ax, ay, b, r, tol, phi_, lambda_, h_)
        call cartesian_to_geodetic_triaxial_2(ax, ay, b, r, tol,phi_, lambda_, h_)

        phi_error    = rel_error(phi_ ,    phi,    .true.)
        lambda_error = rel_error(lambda_ , lambda, .true.)
        h_error      = rel_error(h_ ,      h,      .false.)
        err = [phi_error,lambda_error,h_error]

        if (any(err > test_tol)) then
            write(*,*) 'x,y,z:', r
            write(*,*) 'var   ', 'Bektas           ', 'Panou          '
            write(*,*) 'lat:  ', phi_*rad2deg,     phi*rad2deg
            write(*,*) 'lon:  ', lambda_*rad2deg , lambda*rad2deg
            write(*,*) 'alt:  ', h_ ,      h
            write(*,*) 'errors: ', phi_error, lambda_error, h_error
            error stop 'FAILURE'
        end if
        tmp = tmp + norm2(err) !compute something so loop isn't optimized away

    end do
    call cpu_time(tstop)
    write(*,'(A30,1X,E30.16,1X,F17.1,1X,A)') 'Comparison', tmp, n_repeat/(tstop-tstart), 'cases/sec'

    contains

    subroutine check_reconstruction(icase, r, h, max_err)
        !! Check a point where the geodetic coordinates may not be unique.
        !! The result must reproduce the cartesian point. It must also be at least as
        !! close to the surface as the known solution, since the routines return the
        !! nearest point on the ellipsoid (except for Bektas, which does not always do this).
        integer,intent(in) :: icase !! 1=Panou, 2=Bektas, 3=CartesianIntoGeodeticI, 4=CartesianIntoGeodeticII
        real(wp),dimension(3),intent(in) :: r !! cartesian position vector (m)
        real(wp),intent(in) :: h !! altitude of a known solution for `r` (m)
        real(wp),intent(inout) :: max_err !! max reconstruction error so far (m)

        real(wp),dimension(3) :: r_
        real(wp) :: phi_, lambda_, h_, e
        logical :: ok

        select case (icase)
        case(1); call cartesian_to_geodetic_triaxial(  ax, ay, b, r, tol, phi_, lambda_, h_)
        case(2); call cartesian_to_geodetic_triaxial_2(ax, ay, b, r, tol, phi_, lambda_, h_)
        case(3); call CartesianIntoGeodeticI(          ax, ay, b, r, phi_, lambda_, h_, tol)
        case(4); call CartesianIntoGeodeticII(         ax, ay, b, r, phi_, lambda_, h_, tol)
        end select
        call geodetic_to_cartesian_triaxial(ax, ay, b, phi_, lambda_, h_, r_)
        e = norm2(r_ - r)

        ! written so that NaNs will also fail:
        ok = e <= recon_tol
        if (icase/=2) ok = ok .and. abs(h_) <= abs(h) + recon_tol
        if (.not. ok) then
            write(*,*) ''
            write(*,*) 'error for '//method//', cartesian reconstruction'
            write(*,*) 'r      = ', r
            write(*,*) 'r_     = ', r_
            write(*,*) 'h      = ', h, h_
            write(*,*) 'lambda = ', lambda_
            write(*,*) 'phi    = ', phi_
            write(*,*) 'err    = ', e
            error stop 'FAILURE'
        end if
        max_err = max(max_err, e)

    end subroutine check_reconstruction

    pure real(wp) function rel_error(r1,r2,angle) result(e)
        !! compute the relative error
        real(wp),intent(in) :: r1, r2
        logical,intent(in) :: angle

        real(wp) :: diff, denom

        denom = one
        if (angle) then
            diff = wrap_angle(r2 - r1)
            if (r1 /= zero) denom = wrap_angle(r1)
        else
            diff = r2 - r1
            if (r1 /= zero) denom = r1
        end if

        e = abs(diff / denom)

        !e = abs(diff) ! abs error - test

    end function rel_error

end program geodetic_test
!*****************************************************************************************