!*****************************************************************************************
!>
!  Orbital elements conversion tests.
!
!  This tests three types of orbital elements:
!
!  * classical
!  * modified equinoctial
!  * gooding
!
!  For each one, the test fails if the elements do not convert back to the
!  original cartesian state.

    program elements_test

    use fortran_astrodynamics_toolkit, wp => fat_wp

    implicit none

    real(wp),dimension(3) :: r,v,r2,v2
    real(wp),dimension(6) :: rv,rv2,rv3,evec,gvec
    real(wp) :: mu
    real(wp) :: a,p,ecc,inc,raan,aop,tru
    real(wp) :: a2,p2,ecc2,inc2,raan2,aop2,tru2
    integer  :: i  !! counter
    real(wp) :: u  !! argument of latitude

    real(wp),parameter :: r_tol = 1.0e-6_wp  !! position tolerance [km]
    real(wp),parameter :: v_tol = 1.0e-9_wp  !! velocity tolerance [km/s]

    mu = 3.9860043543609593E+05_wp ! for earth

    do i = 1, 15

        write(*,*) ''
        write(*,*) '---------------------------'

        select case (i)
        case (1)
            write(*,*) 'general elliptical:'
            a    = 8000.0_wp ! km
            ecc  = 0.1_wp
            inc  = 45.0_wp * deg2rad
            raan = 45.0_wp * deg2rad
            aop  = 45.0_wp * deg2rad
            tru  = 45.0_wp * deg2rad
            p = a * (one - ecc**2)
        case (2)
            write(*,*) 'circular:'
            a    = 8000.0_wp ! km
            ecc  = 0.00001_wp
            inc  = 45.0_wp * deg2rad
            raan = 45.0_wp * deg2rad
            aop  = 45.0_wp * deg2rad
            tru  = 45.0_wp * deg2rad
            p = a * (one - ecc**2)
        case (3)
            write(*,*) 'equatorial elliptical:'
            a    = 8000.0_wp ! km
            ecc  = 0.1_wp
            inc  = 0.00001_wp * deg2rad
            raan = 45.0_wp * deg2rad
            aop  = 45.0_wp * deg2rad
            tru  = 45.0_wp * deg2rad
            p = a * (one - ecc**2)
        case (4)
            write(*,*) 'circular and equatorial:'
            a    = 8000.0_wp ! km
            ecc  = 0.00001_wp
            inc  = 0.00001_wp * deg2rad
            raan = 45.0_wp * deg2rad
            aop  = 45.0_wp * deg2rad
            tru  = 45.0_wp * deg2rad
            p = a * (one - ecc**2)
        case (5)
            write(*,*) 'general hyperbolic:'
            a    = -80000.0_wp ! km
            ecc  = 1.1_wp
            inc  = 45.0_wp * deg2rad
            raan = 45.0_wp * deg2rad
            aop  = 45.0_wp * deg2rad
            tru  = 45.0_wp * deg2rad
            p = a * (one - ecc**2)
        case (6)
            write(*,*) 'equatorial hyperbolic:'
            a    = -80000.0_wp ! km
            ecc  = 1.1_wp
            inc  = 0.00001_wp * deg2rad
            raan = 45.0_wp * deg2rad
            aop  = 45.0_wp * deg2rad
            tru  = 45.0_wp * deg2rad
            p = a * (one - ecc**2)
        case (7)
            write(*,*) 'general parabolic:'
            p    = 80000.0_wp
            ecc  = 1.0_wp
            inc  = 45.0_wp * deg2rad
            raan = 45.0_wp * deg2rad
            aop  = 45.0_wp * deg2rad
            tru  = 45.0_wp * deg2rad
        case (8)
            write(*,*) 'equatorial parabolic:'
            p    = 80000.0_wp
            ecc  = 1.0_wp
            inc  = 0.00001_wp * deg2rad
            raan = 45.0_wp * deg2rad
            aop  = 45.0_wp * deg2rad
            tru  = 45.0_wp * deg2rad
        case (9:15)
            ! singular and almost singular cases:
            a    = 8000.0_wp ! km
            ecc  = 0.1_wp
            inc  = 45.0_wp * deg2rad
            raan = 45.0_wp * deg2rad
            aop  = 30.0_wp * deg2rad
            tru  = 70.0_wp * deg2rad
            select case (i)
            case (9)
                write(*,*) 'exactly circular:'
                ecc = zero
            case (10)
                write(*,*) 'exactly equatorial:'
                inc = zero
            case (11)
                write(*,*) 'exactly circular and equatorial:'
                ecc = zero
                inc = zero
            case (12)
                write(*,*) 'equatorial retrograde:'
                inc = pi
            case (13)
                write(*,*) 'circular and equatorial retrograde:'
                ecc = zero
                inc = pi
            case (14)
                write(*,*) 'almost equatorial:'
                inc = 1.0e-5_wp
            case (15)
                write(*,*) 'almost equatorial retrograde:'
                inc = pi - 1.0e-5_wp
            end select
            p = a * (one - ecc**2)
        case default
            error stop 'invalid case number'
        end select

        write(*,*) '---------------------------'

        call orbital_elements_to_rv(mu, p, ecc, inc, raan, aop, tru, r, v)
        rv = [r,v]

        ! check the position using the argument of latitude:
        u  = aop + tru
        r2 = p / (one + ecc*cos(tru)) * [cos(raan)*cos(u) - sin(raan)*sin(u)*cos(inc), &
                                         sin(raan)*cos(u) + cos(raan)*sin(u)*cos(inc), &
                                         sin(u)*sin(inc)]
        call check('orbital_elements_to_rv', [r2,v])

        ! classical orbital elements:
        call rv_to_orbital_elements(mu, r, v, p2, ecc2, inc2, raan2, aop2, tru2)
        call orbital_elements_to_rv(mu, p2, ecc2, inc2, raan2, aop2, tru2, r2, v2)

        ! gooding elements:
        call pv3els(mu, rv, gvec)
        call els3pv(mu, gvec, rv2)

        ! modified equinoctial elements:
        call cartesian_to_equinoctial(mu, rv, evec)
        call equinoctial_to_cartesian(mu, evec, rv3)

        write(*,*) ''
        write(*,'(A22,*(E26.16,1X))') 'cartesian:', rv
        write(*,'(A22,*(E26.16,1X))') 'classical elements:', p, ecc, inc, raan, aop, tru
        write(*,'(A22,*(E26.16,1X))') 'gooding elements:', gvec
        write(*,'(A22,*(E26.16,1X))') 'equinoctial elements:', evec

        write(*,*) ''
        write(*,'(A22,*(E26.16,1X))') 'elements r diff:', r2 - r
        write(*,'(A22,*(E26.16,1X))') 'elements v diff:', v2 - v
        write(*,*) ''
        write(*,'(A22,*(E26.16,1X))') 'gooding r diff:', rv2(1:3) - rv(1:3)
        write(*,'(A22,*(E26.16,1X))') 'gooding v diff:', rv2(4:6) - rv(4:6)
        write(*,*) ''
        write(*,'(A22,*(E26.16,1X))') 'equinoctial r diff:', rv3(1:3) - rv(1:3)
        write(*,'(A22,*(E26.16,1X))') 'equinoctial v diff:', rv3(4:6) - rv(4:6)

        call check('classical elements', [r2,v2])
        call check('gooding elements', rv2)
        if (abs(inc-pi) > 1.0e-10_wp) call check('equinoctial elements', rv3) ! singular at 180 deg

    end do

    write(*,*) ''

    contains

    subroutine check(name, rv_test)
        !! stop if the state doesn't match `rv`
        character(len=*),intent(in) :: name !! what is being tested
        real(wp),dimension(6),intent(in) :: rv_test !! state to compare to `rv`
        ! written so that NaNs will also fail:
        if (.not. (norm2(rv_test(1:3)-rv(1:3)) <= r_tol .and. &
                   norm2(rv_test(4:6)-rv(4:6)) <= v_tol)) then
            write(*,*) 'expected: ', rv
            write(*,*) 'actual:   ', rv_test
            error stop 'elements_test failed: '//name
        end if
    end subroutine check

!*****************************************************************************************
    end program elements_test
!*****************************************************************************************
