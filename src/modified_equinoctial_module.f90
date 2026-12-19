!*****************************************************************************************
!> author: Jacob Williams
!  date: 11/27/2015
!
!  Modified equinoctial elements routines.
!
!  The modified equinoctial elements are applicable to all orbits
!  and have non-singular equations of motion (except for a singularity
!  at \( i = \pi \) ). They are defined as:
!
!  $$ \begin{array}{rcl}
!      p & = & a (1 - e^2) \\
!      f & = & e \cos (\omega + \Omega) \\
!      g & = & e \sin (\omega + \Omega)  \\
!      h & = & \tan (i/2) \cos \Omega \\
!      k & = & \tan (i/2) \sin \Omega \\
!      L & = & \Omega + \omega + \nu \\
!  \end{array} $$
!
!  Where \(L\) is the true longitude, \(p\) is the semi-latus rectum,
!  and \(\nu\) is the true anomaly.
!
!### References
!  * Broucke, R. A. & Cefola, P. J., "On the Equinoctial Orbit Elements"
!    Celestial Mechanics, Volume 5, Issue 3, p 303-310. (1972)
!  * M. J. H. Walker, B. Ireland, Joyce Owens,
!    "A Set of Modified Equinoctial Orbit Elements"
!    Celestial Mechanics, Volume 36, Issue 4, p 409-419. (1985)
!  * Walker, M. J. H, "Erratum - a Set of Modified Equinoctial Orbit Elements"
!    Celestial Mechanics, Volume 38, Issue 4, p 391-392. (1986)

    module modified_equinoctial_module

    use kind_module,      only: wp
    use numbers_module
    use vector_module,    only: unit,cross

    implicit none

    private

    public :: cartesian_to_equinoctial
    public :: equinoctial_to_cartesian
    public :: modified_equinoctial_derivs

    public :: modified_equinoctial_test ! for testing

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  Convert Cartesian coordinates to modified equinoctial elements (posigrade formulation).
!
!@note This is singular when the inclination is exactly 180 deg.

    subroutine cartesian_to_equinoctial(mu,rv,evec)

    implicit none

    real(wp),intent(in)               :: mu    !! central body gravitational parameter (\(km^3/s^2\))
    real(wp),dimension(6),intent(in)  :: rv    !! Cartesian state vector
    real(wp),dimension(6),intent(out) :: evec  !! Modified equinoctial element vector

    real(wp),dimension(3) :: r,v,hvec,hhat,ecc,fhat,ghat,rhat
    real(wp) :: hmag,p,f,g,h,k,L,kk,hh,s2,tkh,d

    r = rv(1:3)
    v = rv(4:6)

    rhat     = unit(r)
    hvec     = cross(r,v)
    hmag     = norm2(hvec)
    hhat     = unit(hvec)
    p        = hmag*hmag / mu

    ! d = 1 + hhat(3)
    if (hhat(3) >= zero) then
        d = one + hhat(3)
    else
        ! equivalent, but avoids the loss of precision for inclinations near 180 deg
        d = (hhat(1)**2 + hhat(2)**2) / (one - hhat(3))
    end if

    k        = hhat(1)/d
    h        = -hhat(2)/d
    kk       = k*k
    hh       = h*h
    s2       = one+hh+kk
    tkh      = two*k*h
    ecc      = cross(v,hvec)/mu - rhat
    fhat(1)  = one-kk+hh
    fhat(2)  = tkh
    fhat(3)  = -two*k
    ghat(1)  = tkh
    ghat(2)  = one+kk-hh
    ghat(3)  = two*h
    fhat     = fhat/s2
    ghat     = ghat/s2
    f        = dot_product(ecc,fhat)
    g        = dot_product(ecc,ghat)
    L        = atan2(dot_product(rhat,ghat),dot_product(rhat,fhat))

    evec = [p,f,g,h,k,L]

    end subroutine cartesian_to_equinoctial
!*****************************************************************************************

!*****************************************************************************************
!>
!  Convert modified equinoctial elements (posigrade formulation) to Cartesian coordinates.

    subroutine equinoctial_to_cartesian(mu,evec,rv)

    implicit none

    real(wp),intent(in)               :: mu   !! central body gravitational parameter (\(km^3/s^2\))
    real(wp),dimension(6),intent(in)  :: evec !! Modified equinoctial element vector
    real(wp),dimension(6),intent(out) :: rv   !! Cartesian state vector

    real(wp) :: p,f,g,h,k,L,s2,r,w,cL,sL,smp,hh,kk,tkh
    real(wp) :: x,y,xdot,ydot
    real(wp),dimension(3) :: fhat,ghat

    p       = evec(1)
    f       = evec(2)
    g       = evec(3)
    h       = evec(4)
    k       = evec(5)
    L       = evec(6)

    kk      = k*k
    hh      = h*h
    tkh     = two*k*h
    s2      = one + hh + kk
    cL      = cos(L)
    sL      = sin(L)
    w       = one + f*cL + g*sL
    r       = p/w
    smp     = sqrt(mu/p)
    fhat(1) = one-kk+hh
    fhat(2) = tkh
    fhat(3) = -two*k
    ghat(1) = tkh
    ghat(2) = one+kk-hh
    ghat(3) = two*h
    fhat    = fhat/s2
    ghat    = ghat/s2
    x       = r*cL
    y       = r*sL
    xdot    = -smp * (g + sL)
    ydot    =  smp * (f + cL)

    rv(1:3) = x*fhat + y*ghat
    rv(4:6) = xdot*fhat + ydot*ghat

    end subroutine equinoctial_to_cartesian
!*****************************************************************************************

!*****************************************************************************************
!>
!  Modified equinoctial elements (posigrade formulation) equations of motion.

    subroutine modified_equinoctial_derivs(mu,evec,scn,evecd)

    implicit none

    real(wp),intent(in)               :: mu    !! central body gravitational parameter (\(km^3/s^2\))
    real(wp),dimension(6),intent(in)  :: evec  !! modified equinoctial element vector
    real(wp),dimension(3),intent(in)  :: scn   !! Perturbation (in the RSW frame)
    real(wp),dimension(6),intent(out) :: evecd !! derivative of `evec`

    real(wp) :: p,f,g,h,k,L,c,s,n,sqrtpm,sl,cl,s2no2w,s2,w

    p      = evec(1)
    f      = evec(2)
    g      = evec(3)
    h      = evec(4)
    k      = evec(5)
    L      = evec(6)
    s      = scn(1)
    c      = scn(2)
    n      = scn(3)
    sqrtpm = sqrt(p/mu)
    sl     = sin(L)
    cl     = cos(L)
    s2     = one + h*h + k*k
    w      = one + f*cl + g*sl
    s2no2w = s2*n / (two*w)

    evecd(1) = (two*p*c/w) * sqrtpm
    evecd(2) = sqrtpm * ( s*sl + ((w+one)*cl+f)*c/w - g*n*(h*sl-k*cl)/w )
    evecd(3) = sqrtpm * (-s*cl + ((w+one)*sl+g)*c/w + f*n*(h*sl-k*cl)/w )
    evecd(4) = sqrtpm * s2no2w * cl
    evecd(5) = sqrtpm * s2no2w * sl
    evecd(6) = sqrt(mu*p)*(w/p)**2 + sqrtpm * ((h*sl-k*cl)*n)/w

    end subroutine modified_equinoctial_derivs
!*****************************************************************************************

!*****************************************************************************************
!>
!  Unit tests for the modified_equinoctial_module.

    subroutine modified_equinoctial_test()

    use orbital_mechanics_module, only: rv_to_orbital_elements,orbital_elements_to_rv
    use math_module,              only: wrap_angle

    implicit none

    real(wp),parameter :: mu = 398600.436233_wp  !! central body grav. parameter
    real(wp),dimension(6),parameter :: x0 = [-2301.67224489839_wp, &
                                             -5371.07610250925_wp, &
                                             -3421.14671530212_wp, &
                                              6.1338624555516_wp,  &
                                              .306265184163608_wp, &
                                             -4.59713439017524_wp  ] !! state vector
    real(wp),dimension(3),parameter :: scn = [zero,zero,zero] !! perturbation

    real(wp),parameter :: a_pert = 1.0e-3_wp !! perturbation magnitude for testing the derivatives [km/s^2]

    !> distance from 180 deg for the near-retrograde tests [rad]
    real(wp),dimension(4),parameter :: dinc = [1.0e-3_wp, 1.0e-5_wp, 1.0e-7_wp, 1.0e-9_wp]

    real(wp),dimension(6) :: e,ed,x2,x
    real(wp),dimension(3) :: r,v
    real(wp) :: p,ecc,inc,raan,aop,tru
    integer :: i !! counter

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' modified_equinoctial_test'
    write(*,*) '---------------'
    write(*,*) ''

    call cartesian_to_equinoctial(mu,x0,e)
    call equinoctial_to_cartesian(mu,e,x2)
    call modified_equinoctial_derivs(mu,e,scn,ed)

    write(*,'(A,1X,*(F20.6,1X))' ) 'x:       ', x0
    write(*,'(A,1X,*(F20.6,1X))' ) 'x2:      ', x2
    write(*,'(A,1X,*(F20.6,1X))' ) 'x error: ', x2-x0
    write(*,'(A,1X,*(F20.6,1X))' ) 'e:       ', e
    write(*,'(A,1X,*(F20.6,1X))' ) 'ed:      ', ed

    ! compare to the definitions of the elements:
    call rv_to_orbital_elements(mu,x0(1:3),x0(4:6),p,ecc,inc,raan,aop,tru)
    x2 = e - [p, ecc*cos(aop+raan), ecc*sin(aop+raan), &
              tan(inc/two)*cos(raan), tan(inc/two)*sin(raan), raan+aop+tru]
    x2(1) = x2(1) / p
    x2(6) = wrap_angle(x2(6))
    if (.not. all(abs(x2) <= 1.0e-12_wp)) &
        error stop 'modified_equinoctial_test failed: definition of the elements'

    ! elliptical orbit:
    call check_orbit(x0)

    ! hyperbolic orbit:
    call orbital_elements_to_rv(mu,15000.0_wp,1.3_wp,0.5_wp,1.0_wp,2.0_wp,0.6_wp,r,v)
    call check_orbit([r,v])

    ! circular and equatorial orbit:
    call orbital_elements_to_rv(mu,8000.0_wp,zero,zero,zero,zero,0.6_wp,r,v)
    call check_orbit([r,v])

    ! orbits with inclinations near the singularity at 180 deg:
    do i = 1, size(dinc)
        call orbital_elements_to_rv(mu,8000.0_wp,0.1_wp,pi-dinc(i),0.7_wp,0.4_wp,1.1_wp,r,v)
        x = [r,v]
        call check_round_trip(x)
    end do

    contains

        subroutine check_orbit(x)
            !! check the conversions and derivatives for an orbit
            real(wp),dimension(6),intent(in) :: x !! cartesian state
            call check_round_trip(x)
            call check_derivs(x,[zero,zero,zero])
            call check_derivs(x,[a_pert,zero,zero])
            call check_derivs(x,[zero,a_pert,zero])
            call check_derivs(x,[zero,zero,a_pert])
            call check_derivs(x,[-a_pert,a_pert,-a_pert])
        end subroutine check_orbit

        subroutine check_round_trip(x)
            !! stop if the elements don't convert back to the original state
            real(wp),dimension(6),intent(in) :: x !! cartesian state
            real(wp),dimension(6) :: evec,x_
            call cartesian_to_equinoctial(mu,x,evec)
            call equinoctial_to_cartesian(mu,evec,x_)
            ! written so that NaNs will also fail:
            if (.not. (norm2(x_(1:3)-x(1:3)) <= 1.0e-8_wp .and. &
                       norm2(x_(4:6)-x(4:6)) <= 1.0e-11_wp)) then
                write(*,*) 'x       = ', x
                write(*,*) 'x error = ', x_ - x
                error stop 'modified_equinoctial_test failed: round trip'
            end if
        end subroutine check_round_trip

        subroutine check_derivs(x,pert)
            !! compare the equations of motion to the rate of change of the elements
            !! for a state moving with the same (cartesian) velocity and acceleration.
            real(wp),dimension(6),intent(in) :: x    !! cartesian state
            real(wp),dimension(3),intent(in) :: pert !! perturbation in the RSW frame [km/s^2]
            real(wp),parameter :: dt = 0.1_wp !! finite difference step [sec]
            real(wp),dimension(6) :: evec,evecd,e1,e2,xdot,err
            real(wp),dimension(3) :: rhat,shat,what
            rhat = unit(x(1:3))
            what = unit(cross(x(1:3),x(4:6)))
            shat = cross(what,rhat)
            xdot = [x(4:6), -mu*x(1:3)/norm2(x(1:3))**3 + pert(1)*rhat + pert(2)*shat + pert(3)*what]
            call cartesian_to_equinoctial(mu,x,evec)
            call modified_equinoctial_derivs(mu,evec,pert,evecd)
            call cartesian_to_equinoctial(mu,x-dt*xdot,e1)
            call cartesian_to_equinoctial(mu,x+dt*xdot,e2)
            err    = e2 - e1
            err(6) = wrap_angle(err(6))
            err    = err/(two*dt) - evecd
            err(1) = err(1) / evec(1)
            err    = err / evecd(6)  ! relative to the rate of the true longitude
            if (.not. all(abs(err) <= 1.0e-6_wp)) then ! also fails for NaNs
                write(*,*) 'x     = ', x
                write(*,*) 'pert  = ', pert
                write(*,*) 'error = ', err
                error stop 'modified_equinoctial_test failed: derivatives'
            end if
        end subroutine check_derivs

    end subroutine modified_equinoctial_test
!*****************************************************************************************

!*****************************************************************************************
    end module modified_equinoctial_module
!*****************************************************************************************
