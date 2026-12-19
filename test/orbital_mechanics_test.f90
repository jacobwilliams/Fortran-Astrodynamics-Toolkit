!*****************************************************************************************
!>
!  Unit tests for the [[orbital_mechanics_module]].
!  (see also [[elements_test]] for the orbital elements conversions).

    program orbital_mechanics_test

    use fortran_astrodynamics_toolkit, wp => fat_wp

    implicit none

    real(wp),parameter :: mu_earth = 398600.4418_wp !! [km^3/s^2]
    real(wp),parameter :: mu_moon  = 4902.800066_wp !! [km^3/s^2]
    real(wp),parameter :: r_em     = 384400.0_wp    !! earth-moon distance [km]

    real(wp) :: a,e,rp,ra,vp,va,energy,r_soi,r_exact
    real(wp),dimension(3) :: u !! unit vector from the moon to the spacecraft
    integer :: i !! counter

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' orbital_mechanics_test'
    write(*,*) '---------------'
    write(*,*) ''

    ! geosynchronous orbit period is one sidereal day:
    call check('orbit_period', orbit_period(mu_earth,42164.17_wp), 86164.1_wp, 1.0e-5_wp)

    ! elliptical orbit: vis-viva and conservation of angular momentum
    a = 8000.0_wp
    e = 0.1_wp
    energy = -mu_earth/(two*a)
    call periapsis_apoapsis(mu_earth,a,e,rp,ra,vp,va)
    call check('rp', rp, 7200.0_wp, 1.0e-12_wp)
    call check('ra', ra, 8800.0_wp, 1.0e-12_wp)
    call check('energy at periapsis', orbit_energy(mu_earth,[rp,zero,zero,zero,vp,zero]), energy, 1.0e-12_wp)
    call check('energy at apoapsis',  orbit_energy(mu_earth,[ra,zero,zero,zero,va,zero]), energy, 1.0e-12_wp)
    call check('angular momentum', rp*vp, ra*va, 1.0e-12_wp)

    ! hyperbolic orbit: only periapsis is defined
    a = -80000.0_wp
    e = 1.1_wp
    call periapsis_apoapsis(mu_earth,a,e,rp,ra,vp,va)
    call check('hyperbolic rp', rp, 8000.0_wp, 1.0e-12_wp)
    call check('hyperbolic energy', orbit_energy(mu_earth,[rp,zero,zero,zero,vp,zero]), -mu_earth/(two*a), 1.0e-11_wp)

    ! moon sphere of influence. the approximate formulas should be close to the exact definition:
    do i = 0, 180, 15
        u = [cos(i*deg2rad), sin(i*deg2rad), zero]
        r_exact = exact_soi(u)
        r_soi   = sphere_of_influence_earth_moon(mu_earth,mu_moon,r_exact*u,[r_em,zero,zero])
        write(*,'(A,I4,A,2F12.1)') ' moon soi [km] at angle ', i, ' deg (approximate, exact): ', r_soi, r_exact
        call check('sphere_of_influence_earth_moon', r_soi, r_exact, 0.02_wp)
        ! at 90 deg, the two formulas are the same:
        if (i==90) call check('sphere_of_influence', sphere_of_influence(mu_earth,mu_moon,r_em), r_soi, 1.0e-12_wp)
    end do

    write(*,*) ''
    write(*,*) 'all tests passed'

    contains

    subroutine check(name, actual, expected, rel_tol)
        !! stop if the relative error is too large
        character(len=*),intent(in) :: name
        real(wp),intent(in) :: actual, expected, rel_tol
        if (.not. (abs(actual-expected) <= rel_tol*abs(expected))) then ! also fails for NaNs
            write(*,*) name//': actual = ', actual, ' expected = ', expected
            error stop 'orbital_mechanics_test failed: '//name
        end if
    end subroutine check

    function exact_soi(u) result(r)
        !! solve for the moon sphere of influence radius using the definition
        !! (see [[accel_ratio]]), using bisection.
        real(wp),dimension(3),intent(in) :: u !! unit vector from the moon to the spacecraft
        real(wp) :: r !! [km]
        real(wp) :: r1, r2
        integer :: j !! counter
        r1 = 1000.0_wp
        r2 = 150000.0_wp
        do j = 1, 100
            r = (r1 + r2) / two
            if (accel_ratio(r*u) < one) then
                r1 = r
            else
                r2 = r
            end if
        end do
    end function exact_soi

    function accel_ratio(r) result(ratio)
        !! ratio of (disturbing/central) acceleration for motion relative to the moon
        !! to the same ratio for motion relative to the earth. It is 1 at the
        !! sphere of influence.
        real(wp),dimension(3),intent(in) :: r !! moon to spacecraft [km]
        real(wp) :: ratio
        real(wp),dimension(3) :: r_me !! moon to earth
        real(wp),dimension(3) :: r_es !! earth to spacecraft
        real(wp) :: ratio_moon, ratio_earth
        r_me = [r_em,zero,zero]
        r_es = r - r_me
        ratio_moon  = mu_earth*norm2(r_es/norm2(r_es)**3 + r_me/r_em**3) / (mu_moon/norm2(r)**2)
        ratio_earth = mu_moon*norm2(r/norm2(r)**3 + r_me/r_em**3) / (mu_earth/norm2(r_es)**2)
        ratio = ratio_moon / ratio_earth
    end function accel_ratio

!*****************************************************************************************
    end program orbital_mechanics_test
!*****************************************************************************************
