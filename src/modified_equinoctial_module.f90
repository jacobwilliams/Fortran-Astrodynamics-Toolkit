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
    use vector_module,    only: unit,cross,cross_matrix,outer_product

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
!  The optional `jac` output is the matrix of the partial derivatives of the
!  elements with respect to the state.
!
!@note This is singular when the inclination is exactly 180 deg.
!
!### See also
!  * [[equinoctial_to_cartesian]], which also has the inverse Jacobian.

    subroutine cartesian_to_equinoctial(mu,rv,evec,jac)

    implicit none

    real(wp),intent(in)               :: mu    !! central body gravitational parameter (\(km^3/s^2\))
    real(wp),dimension(6),intent(in)  :: rv    !! Cartesian state vector
    real(wp),dimension(6),intent(out) :: evec  !! Modified equinoctial element vector
    real(wp),dimension(6,6),intent(out),optional :: jac !! partials of `evec` w.r.t. `rv`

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

    if (present(jac)) call compute_jacobian()

    contains

        subroutine compute_jacobian()
            !! the partials of the elements w.r.t. the state.

            real(wp),dimension(3,6) :: dhvec,dhhat,de,dfhat,dghat
            real(wp),dimension(6)   :: dd,dh,dk,dx,dy
            real(wp),dimension(3)   :: fhat_h,fhat_k,ghat_h,ghat_k
            real(wp) :: x,y

            dhvec(:,1:3) = -cross_matrix(v)
            dhvec(:,4:6) = cross_matrix(r)
            dhhat = matmul(identity_3x3 - outer_product(hhat,hhat),dhvec) / hmag
            de(:,1:3) = -matmul(cross_matrix(v),cross_matrix(v))/mu - &
                        (identity_3x3 - outer_product(rhat,rhat))/norm2(r)
            de(:,4:6) = (matmul(cross_matrix(v),cross_matrix(r)) - cross_matrix(hvec))/mu

            ! h and k (d = 1 + hhat(3), for either form above):
            dd = dhhat(3,:)
            dk = (dhhat(1,:) - k*dd)/d
            dh = (-dhhat(2,:) - h*dd)/d

            ! the f and g unit vectors, as functions of h and k:
            call fg_partials(h,k,fhat,ghat,fhat_h,fhat_k,ghat_h,ghat_k)
            dfhat = outer_product(fhat_h,dh) + outer_product(fhat_k,dk)
            dghat = outer_product(ghat_h,dh) + outer_product(ghat_k,dk)

            jac(1,:) = two*matmul(hvec,dhvec)/mu
            jac(2,:) = matmul(fhat,de) + matmul(ecc,dfhat)
            jac(3,:) = matmul(ghat,de) + matmul(ecc,dghat)
            jac(4,:) = dh
            jac(5,:) = dk

            ! L = atan2(r.ghat, r.fhat):
            y = dot_product(r,ghat)
            x = dot_product(r,fhat)
            dy = matmul(r,dghat)
            dx = matmul(r,dfhat)
            dy(1:3) = dy(1:3) + ghat
            dx(1:3) = dx(1:3) + fhat
            jac(6,:) = (x*dy - y*dx) / (x**2 + y**2)

        end subroutine compute_jacobian

    end subroutine cartesian_to_equinoctial
!*****************************************************************************************

!*****************************************************************************************
!>
!  Convert modified equinoctial elements (posigrade formulation) to Cartesian coordinates.
!
!  The optional `jac` output is the matrix of the partial derivatives of the
!  state with respect to the elements.

    subroutine equinoctial_to_cartesian(mu,evec,rv,jac)

    implicit none

    real(wp),intent(in)               :: mu   !! central body gravitational parameter (\(km^3/s^2\))
    real(wp),dimension(6),intent(in)  :: evec !! Modified equinoctial element vector
    real(wp),dimension(6),intent(out) :: rv   !! Cartesian state vector
    real(wp),dimension(6,6),intent(out),optional :: jac !! partials of `rv` w.r.t. `evec`

    real(wp) :: p,f,g,h,k,L,s2,r,w,cL,sL,smp,hh,kk,tkh
    real(wp) :: x,y,xdot,ydot
    real(wp),dimension(3) :: fhat,ghat
    real(wp),dimension(3) :: fhat_h,fhat_k,ghat_h,ghat_k
    real(wp),dimension(4,6) :: d !! partials of `[x,y,xdot,ydot]` w.r.t. `evec`
    real(wp) :: drdf,drdg,drdl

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

    if (present(jac)) then

        ! the in-plane partials:
        drdf = -r*cL/w
        drdg = -r*sL/w
        drdl = -r*(g*cL - f*sL)/w
        d = zero
        d(:,1) = [x/p, y/p, -xdot/(two*p), -ydot/(two*p)]
        d(:,2) = [drdf*cL, drdf*sL, zero, smp]
        d(:,3) = [drdg*cL, drdg*sL, -smp, zero]
        d(:,6) = [drdl*cL - y, drdl*sL + x, -smp*cL, -smp*sL]

        ! the f and g unit vectors depend on h and k:
        call fg_partials(h,k,fhat,ghat,fhat_h,fhat_k,ghat_h,ghat_k)

        jac(1:3,:) = outer_product(fhat,d(1,:)) + outer_product(ghat,d(2,:))
        jac(4:6,:) = outer_product(fhat,d(3,:)) + outer_product(ghat,d(4,:))
        jac(1:3,4) = x*fhat_h + y*ghat_h
        jac(1:3,5) = x*fhat_k + y*ghat_k
        jac(4:6,4) = xdot*fhat_h + ydot*ghat_h
        jac(4:6,5) = xdot*fhat_k + ydot*ghat_k

    end if

    end subroutine equinoctial_to_cartesian
!*****************************************************************************************

!*****************************************************************************************
!>
!  The partial derivatives of the `f` and `g` unit vectors of the equinoctial
!  frame with respect to the `h` and `k` elements.

    pure subroutine fg_partials(h,k,fhat,ghat,fhat_h,fhat_k,ghat_h,ghat_k)

    implicit none

    real(wp),intent(in)               :: h
    real(wp),intent(in)               :: k
    real(wp),dimension(3),intent(in)  :: fhat   !! the `f` unit vector
    real(wp),dimension(3),intent(in)  :: ghat   !! the `g` unit vector
    real(wp),dimension(3),intent(out) :: fhat_h !! partial of `fhat` w.r.t. `h`
    real(wp),dimension(3),intent(out) :: fhat_k !! partial of `fhat` w.r.t. `k`
    real(wp),dimension(3),intent(out) :: ghat_h !! partial of `ghat` w.r.t. `h`
    real(wp),dimension(3),intent(out) :: ghat_k !! partial of `ghat` w.r.t. `k`

    real(wp) :: s2 !! `1 + h^2 + k^2`

    s2 = one + h*h + k*k
    fhat_h = (two*[h, k, zero]  - two*h*fhat) / s2
    fhat_k = (two*[-k, h, -one] - two*k*fhat) / s2
    ghat_h = (two*[k, -h, one]  - two*h*ghat) / s2
    ghat_k = (two*[h, k, zero]  - two*k*ghat) / s2

    end subroutine fg_partials
!*****************************************************************************************

!*****************************************************************************************
!>
!  Modified equinoctial elements (posigrade formulation) equations of motion.
!
!  Optionally, the partial derivatives of the rates can also be computed, with respect to:
!
!  * the elements (`dfde`), for a constant perturbation in the RSW frame, and
!  * the perturbation (`dfdscn`).
!
!  If the perturbation depends on the elements (for example, a force computed from the
!  Cartesian state), the total partial w.r.t. the elements is `dfde + matmul(dfdscn,dscn_de)`,
!  where `dscn_de` is the partial of the perturbation w.r.t. the elements.
!  These can be used to integrate the state transition matrix in terms of the elements.

    subroutine modified_equinoctial_derivs(mu,evec,scn,evecd,dfde,dfdscn)

    implicit none

    real(wp),intent(in)               :: mu    !! central body gravitational parameter (\(km^3/s^2\))
    real(wp),dimension(6),intent(in)  :: evec  !! modified equinoctial element vector
    real(wp),dimension(3),intent(in)  :: scn   !! Perturbation (in the RSW frame)
    real(wp),dimension(6),intent(out) :: evecd !! derivative of `evec`
    real(wp),dimension(6,6),intent(out),optional :: dfde   !! partial of `evecd` w.r.t. `evec`
    real(wp),dimension(6,3),intent(out),optional :: dfdscn !! partial of `evecd` w.r.t. `scn`

    real(wp) :: p,f,g,h,k,L,c,s,n,sqrtpm,sl,cl,s2no2w,s2,w
    real(wp) :: z      !! `h*sin(L) - k*cos(L)`
    real(wp) :: wl     !! partial of `w` w.r.t. `L`
    real(wp) :: zl     !! partial of `z` w.r.t. `L`
    real(wp) :: kep    !! the Keplerian part of the rate of `L`
    real(wp) :: pert6  !! the perturbation part of the rate of `L`
    real(wp),dimension(6) :: da2, da3 !! partials of the terms in brackets of `evecd(2:3)`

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
    z      = h*sl - k*cl
    kep    = sqrt(mu*p)*(w/p)**2
    pert6  = sqrtpm * z*n/w

    evecd(1) = (two*p*c/w) * sqrtpm
    evecd(2) = sqrtpm * ( s*sl + ((w+one)*cl+f)*c/w - g*n*z/w )
    evecd(3) = sqrtpm * (-s*cl + ((w+one)*sl+g)*c/w + f*n*z/w )
    evecd(4) = sqrtpm * s2no2w * cl
    evecd(5) = sqrtpm * s2no2w * sl
    evecd(6) = kep + pert6

    if (present(dfde)) then

        wl = g*cl - f*sl
        zl = h*cl + k*sl

        ! the p partials (sqrt(p/mu) is the only p dependence except for evecd(1) and kep):
        dfde(:,1) = evecd / (two*p)
        dfde(1,1) = 1.5_wp * evecd(1) / p
        dfde(6,1) = -1.5_wp * kep / p + pert6 / (two*p)

        ! p:
        dfde(1,2) = -evecd(1)*cl/w
        dfde(1,3) = -evecd(1)*sl/w
        dfde(1,4) = zero
        dfde(1,5) = zero
        dfde(1,6) = -evecd(1)*wl/w

        ! f and g. the terms in brackets are written as:
        !   s*sin(L) + c*(cos(L) + (cos(L)+f)/w) - g*n*z/w
        !  -s*cos(L) + c*(sin(L) + (sin(L)+g)/w) + f*n*z/w
        da2(1) = zero
        da2(2) = c*(one/w - (cl+f)*cl/w**2) + g*n*z*cl/w**2
        da2(3) = -c*(cl+f)*sl/w**2 - n*z/w + g*n*z*sl/w**2
        da2(4) = -g*n*sl/w
        da2(5) =  g*n*cl/w
        da2(6) = s*cl + c*(-sl - sl/w - (cl+f)*wl/w**2) - g*n*(zl/w - z*wl/w**2)
        da3(1) = zero
        da3(2) = -c*(sl+g)*cl/w**2 + n*z/w - f*n*z*cl/w**2
        da3(3) = c*(one/w - (sl+g)*sl/w**2) - f*n*z*sl/w**2
        da3(4) =  f*n*sl/w
        da3(5) = -f*n*cl/w
        da3(6) = s*sl + c*(cl + cl/w - (sl+g)*wl/w**2) + f*n*(zl/w - z*wl/w**2)
        dfde(2,2:6) = sqrtpm*da2(2:6)
        dfde(3,2:6) = sqrtpm*da3(2:6)

        ! h and k:
        dfde(4,2) = -evecd(4)*cl/w
        dfde(4,3) = -evecd(4)*sl/w
        dfde(4,4) = sqrtpm*n*h*cl/w
        dfde(4,5) = sqrtpm*n*k*cl/w
        dfde(4,6) = sqrtpm*s2*n/two*(-sl/w - cl*wl/w**2)
        dfde(5,2) = -evecd(5)*cl/w
        dfde(5,3) = -evecd(5)*sl/w
        dfde(5,4) = sqrtpm*n*h*sl/w
        dfde(5,5) = sqrtpm*n*k*sl/w
        dfde(5,6) = sqrtpm*s2*n/two*(cl/w - sl*wl/w**2)

        ! L:
        dfde(6,2) = (two*kep - pert6)*cl/w
        dfde(6,3) = (two*kep - pert6)*sl/w
        dfde(6,4) =  sqrtpm*n*sl/w
        dfde(6,5) = -sqrtpm*n*cl/w
        dfde(6,6) = two*kep*wl/w + sqrtpm*n*(zl/w - z*wl/w**2)

    end if

    if (present(dfdscn)) then
        dfdscn(:,1) = sqrtpm*[zero, sl, -cl, zero, zero, zero]
        dfdscn(:,2) = sqrtpm*[two*p/w, cl + (cl+f)/w, sl + (sl+g)/w, zero, zero, zero]
        dfdscn(:,3) = sqrtpm*[zero, -g*z/w, f*z/w, s2*cl/(two*w), s2*sl/(two*w), z/w]
    end if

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
