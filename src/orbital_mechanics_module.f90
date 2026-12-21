!*****************************************************************************************
!> author: Jacob Williams
!
!  Basic orbital mechanics routines.

    module orbital_mechanics_module

    use kind_module
    use numbers_module
    use vector_module
    use math_module, only: wrap_angle
    use ieee_arithmetic, only: ieee_value,ieee_quiet_nan

    implicit none

    private

    public :: rv_to_orbital_elements
    public :: orbital_elements_to_rv
    public :: orbit_period
    public :: orbit_energy
    public :: periapsis_apoapsis
    public :: sphere_of_influence
    public :: sphere_of_influence_earth_moon

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  Convert position and velocity vectors to orbital elements.
!
!### Notes
!  * For equatorial orbits, `raan` is set to zero, and `aop` is the angle from the
!    x-axis to periapsis (in the direction of motion).
!  * For circular orbits, `aop` is set to zero, and `tru` is the angle from the
!    ascending node (or from the x-axis if the orbit is also equatorial).
!  * Rectilinear orbits (where `r` and `v` are parallel) are not supported.
!
!### Jacobian
!  The optional `jac` output is the matrix of the partial derivatives of
!  `[p,ecc,inc,raan,aop,tru]` with respect to `[r,v]`. In the special cases above, some
!  elements are not differentiable functions of the state, so their rows are set to NaN:
!
!  * equatorial: `inc`, `raan`, `aop`
!  * circular: `ecc`, `aop`, `tru`
!
!  Near these cases, the partials are large. The [[modified_equinoctial_module]]
!  elements can be used instead (see [[cartesian_to_equinoctial]]).
!
!### See also
!  * The poliastro routine `rv2coe`.
!  * [[orbital_elements_to_rv]], which also has the inverse Jacobian.

    pure subroutine rv_to_orbital_elements(mu, r, v, p, ecc, inc, raan, aop, tru, jac)

    implicit none

    real(wp),intent(in)              :: mu   !! gravitational parameter [\(km^{3}/s^{2}\)]
    real(wp),dimension(3),intent(in) :: r    !! position vector [km]
    real(wp),dimension(3),intent(in) :: v    !! velocity vector [km/s]
    real(wp),intent(out)             :: p    !! semiparameter \(a(1-e^{2})\) [km]
    real(wp),intent(out)             :: ecc  !! eccentricity [--]
    real(wp),intent(out)             :: inc  !! inclination [rad]
    real(wp),intent(out)             :: raan !! raan [rad]
    real(wp),intent(out)             :: aop  !! argument of peripsis [rad]
    real(wp),intent(out)             :: tru  !! true anomaly [rad]
    real(wp),dimension(6,6),intent(out),optional :: jac !! partials of `[p,ecc,inc,raan,aop,tru]`
                                                        !! w.r.t. `[r,v]`

    real(wp),dimension(3) :: h,n,e
    logical :: circular,equatorial
    real(wp) :: hmag,rmag,vmag
    real(wp) :: s !! for equatorial orbits: 1 if prograde, -1 if retrograde

    rmag = norm2(r)
    vmag = norm2(v)
    h    = cross(r,v)
    hmag = norm2(h)
    n    = cross([zero,zero,one],h)/hmag
    e    = ((vmag**2-mu/rmag)*r-dot_product(r,v)*v)/mu
    ecc  = norm2(e)
    p    = hmag**2/mu
    inc  = atan2(norm2(h(1:2)),h(3))

    call orbit_check(ecc,inc,circular,equatorial)
    s = sign(one,h(3))

    if (equatorial .and. .not. circular) then
        raan = zero
        aop  = wrap_angle(atan2(s*e(2),e(1))) ! Longitude of periapsis
        tru  = wrap_angle(atan2(dot_product(h,cross(e,r))/hmag,dot_product(r,e)))
    elseif ( .not. equatorial .and. circular) then
        raan = wrap_angle(atan2(n(2),n(1)))
        aop  = zero
        tru  = wrap_angle(atan2(dot_product(r,cross(h,n))/hmag,dot_product(r,n))) ! Argument of latitude
    elseif (equatorial .and. circular) then
        raan = zero
        aop  = zero
        tru  = wrap_angle(atan2(s*r(2),r(1))) ! True longitude
    else
        raan = wrap_angle(atan2(n(2),n(1)))
        aop  = wrap_angle(atan2(dot_product(e,cross(h,n))/hmag,dot_product(e,n)))
        tru  = wrap_angle(atan2(dot_product(r,cross(h,e))/hmag,dot_product(r,e)))
    endif

    if (present(jac)) call compute_jacobian(jac)

    contains

        pure subroutine compute_jacobian(jac)
            !! the partials of the elements w.r.t. the state.

            real(wp),dimension(6,6),intent(out) :: jac
            real(wp),dimension(3,6) :: dh   !! partial of `h` w.r.t. the state
            real(wp),dimension(3,6) :: de   !! partial of `e` w.r.t. the state
            real(wp),dimension(3,6) :: dnn  !! partial of `nn` w.r.t. the state
            real(wp),dimension(3,6) :: dhv  !! partial of a cross product with `h`
            real(wp),dimension(6)   :: dhmag,dx,dy
            real(wp),dimension(3)   :: nn   !! node vector (not normalized)
            real(wp),dimension(3)   :: hv   !! a cross product with `h`
            real(wp),dimension(3)   :: rhat
            real(wp) :: hxy !! magnitude of the x,y components of `h`
            real(wp) :: x,y

            rhat = r/rmag
            hxy  = norm2(h(1:2))

            dh(:,1:3) = -cross_matrix(v)
            dh(:,4:6) = cross_matrix(r)
            de(:,1:3) = -matmul(cross_matrix(v),cross_matrix(v))/mu - &
                        (identity_3x3 - outer_product(rhat,rhat))/rmag
            de(:,4:6) = (matmul(cross_matrix(v),cross_matrix(r)) - cross_matrix(h))/mu
            dhmag = matmul(h,dh)/hmag

            jac = ieee_value(one,ieee_quiet_nan)

            jac(1,:) = two*matmul(h,dh)/mu

            if (.not. circular) jac(2,:) = matmul(e,de)/ecc

            if (.not. equatorial) then
                jac(3,:) = (h(3)*(h(1)*dh(1,:)+h(2)*dh(2,:))/hxy - hxy*dh(3,:))/hmag**2
                jac(4,:) = (h(1)*dh(2,:) - h(2)*dh(1,:))/hxy**2
            end if

            if (.not. (circular .or. equatorial)) then
                ! aop = atan2(e.(h x nn), |h| e.nn), where nn = z x h:
                nn = [-h(2),h(1),zero]
                dnn(1,:) = -dh(2,:)
                dnn(2,:) = dh(1,:)
                dnn(3,:) = zero
                hv  = cross(h,nn)
                dhv = matmul(cross_matrix(h),dnn) - matmul(cross_matrix(nn),dh)
                y   = dot_product(e,hv)
                dy  = matmul(hv,de) + matmul(e,dhv)
                x   = hmag*dot_product(e,nn)
                dx  = dot_product(e,nn)*dhmag + hmag*(matmul(nn,de) + matmul(e,dnn))
                jac(5,:) = atan2_partial(y,x,dy,dx)
            end if

            if (.not. circular) then
                ! tru = atan2(r.(h x e), |h| r.e):
                hv  = cross(h,e)
                dhv = matmul(cross_matrix(h),de) - matmul(cross_matrix(e),dh)
                y   = dot_product(r,hv)
                dy  = matmul(r,dhv)
                dy(1:3) = dy(1:3) + hv
                x   = hmag*dot_product(r,e)
                dx  = dot_product(r,e)*dhmag + hmag*matmul(r,de)
                dx(1:3) = dx(1:3) + hmag*e
                jac(6,:) = atan2_partial(y,x,dy,dx)
            end if

        end subroutine compute_jacobian

    end subroutine rv_to_orbital_elements
!*****************************************************************************************

!*****************************************************************************************
!>
!  Convert orbital elements to position and velocity vectors.
!
!### Jacobian
!  The optional `jac` output is the matrix of the partial derivatives of `[r,v]` with
!  respect to `[p,ecc,inc,raan,aop,tru]`. With \( \hat{\mathbf{z}} \), the node
!  direction \( \hat{\mathbf{n}} \), and the orbit normal \( \hat{\mathbf{h}} \),
!  the angles are rotations, so for example
!  \( \partial \mathbf{r} / \partial \Omega = \hat{\mathbf{z}} \times \mathbf{r} \),
!  \( \partial \mathbf{r} / \partial i = \hat{\mathbf{n}} \times \mathbf{r} \), and
!  \( \partial \mathbf{r} / \partial \omega = \hat{\mathbf{h}} \times \mathbf{r} \).
!
!@note The Jacobian is singular for circular orbits (`aop` and `tru` have the same effect)
!      and for equatorial orbits (`raan` and `aop` have the same effect), so it can't be inverted
!      there (see [[rv_to_orbital_elements]]).

    pure subroutine orbital_elements_to_rv(mu, p, ecc, inc, raan, aop, tru, r, v, jac)

    implicit none

    real(wp),intent(in)               :: mu   !! gravitational parameter [\(km^{3}/s^{2}\)]
    real(wp),intent(in)               :: p    !! semiparameter \(a(1-e^{2})\) [km]
    real(wp),intent(in)               :: ecc  !! eccentricity [--]
    real(wp),intent(in)               :: inc  !! inclination [rad]
    real(wp),intent(in)               :: raan !! raan [rad]
    real(wp),intent(in)               :: aop  !! argument of peripsis [rad]
    real(wp),intent(in)               :: tru  !! true anomaly [rad]
    real(wp),dimension(3),intent(out) :: r    !! position vector [km]
    real(wp),dimension(3),intent(out) :: v    !! velocity vector [km/s]
    real(wp),dimension(6,6),intent(out),optional :: jac !! partials of `[r,v]` w.r.t.
                                                        !! `[p,ecc,inc,raan,aop,tru]`

    real(wp),dimension(3,2) :: rotmat
    real(wp),dimension(2)   :: r_pqw,v_pqw
    real(wp),dimension(3)   :: nhat,hhat
    real(wp)                :: ctru,stru,sr,cr,si,ci,sa,ca,w,smp

    ! perifocal position and velocity:
    ctru   = cos(tru)
    stru   = sin(tru)
    r_pqw  = [ctru, stru] * p/(one+ecc*ctru)
    v_pqw  = [-stru, (ecc+ctru)] * sqrt(mu/p)

    ! perifocal to cartesian:
    sr          = sin(raan)
    cr          = cos(raan)
    si          = sin(inc)
    ci          = cos(inc)
    sa          = sin(aop)
    ca          = cos(aop)
    rotmat(1,:) = [cr*ca-sr*sa*ci, -cr*sa-sr*ca*ci]
    rotmat(2,:) = [sr*ca+cr*sa*ci, -sr*sa+cr*ca*ci]
    rotmat(3,:) = [sa*si, ca*si]

    ! transform:
    r = matmul(rotmat,r_pqw)
    v = matmul(rotmat,v_pqw)

    if (present(jac)) then
        w    = one + ecc*ctru
        smp  = sqrt(mu/p)
        nhat = [cr, sr, zero]      ! node direction
        hhat = [sr*si, -cr*si, ci] ! orbit normal
        jac(1:3,1) = r/p
        jac(4:6,1) = -v/(two*p)
        jac(1:3,2) = matmul(rotmat,[ctru,stru]) * (-p*ctru/w**2)
        jac(4:6,2) = rotmat(:,2) * smp
        jac(1:3,3) = cross(nhat,r)
        jac(4:6,3) = cross(nhat,v)
        jac(1:3,4) = cross([zero,zero,one],r)
        jac(4:6,4) = cross([zero,zero,one],v)
        jac(1:3,5) = cross(hhat,r)
        jac(4:6,5) = cross(hhat,v)
        jac(1:3,6) = matmul(rotmat,[-stru,ecc+ctru]) * (p/w**2)
        jac(4:6,6) = matmul(rotmat,[-ctru,-stru]) * smp
    end if

    end subroutine orbital_elements_to_rv
!*****************************************************************************************

!*****************************************************************************************
!>
!  The partial derivatives of `atan2(y,x)`, given the partials of `y` and `x`.

    pure function atan2_partial(y,x,dy,dx) result(d)

    implicit none

    real(wp),intent(in)              :: y
    real(wp),intent(in)              :: x
    real(wp),dimension(:),intent(in) :: dy !! partials of `y`
    real(wp),dimension(:),intent(in) :: dx !! partials of `x`
    real(wp),dimension(size(dy))     :: d  !! partials of `atan2(y,x)`

    d = (x*dy - y*dx) / (x**2 + y**2)

    end function atan2_partial
!*****************************************************************************************

!*****************************************************************************************
!>
!  Check the orbit for singularities.

    pure subroutine orbit_check(ecc,inc,circular,equatorial)

    implicit none

    real(wp),intent(in) :: ecc        !! eccentricity
    real(wp),intent(in) :: inc        !! inclination [rad]
    logical,intent(out) :: circular   !! is the orbit circular?
    logical,intent(out) :: equatorial !! is the orbit equatorial?

    real(wp),parameter :: tol = 1.0e-10_wp !! tolerance for circular & equatorial checks

    circular   = ecc < tol
    equatorial = abs(sin(inc)) < tol  ! 0 or 180 deg

    end subroutine orbit_check
!*****************************************************************************************

!*****************************************************************************************
!>
!  Compute the two-body orbital period.
!
!@note This is only defined for elliptical orbits (`a>0`).

    pure function orbit_period(mu,a) result(period)

    implicit none

    real(wp),intent(in) :: mu !! gravitational parameter [\(km^{3}/s^{2}\)]
    real(wp),intent(in) :: a  !! semimajor axis [km]
    real(wp) :: period        !! two-body orbital period [s]

    period = twopi/sqrt(mu/a**3)

    end function orbit_period
!*****************************************************************************************

!*****************************************************************************************
!>
!  Compute the two-body orbital energy.

    pure function orbit_energy(mu,rv) result(energy)

    implicit none

    real(wp),intent(in) :: mu               !! gravitational parameter [\(km^{3}/s^{2}\)]
    real(wp),dimension(6),intent(in) :: rv  !! position and velocity vector [km,km/s]
    real(wp) :: energy                      !! two-body orbital energy [\(km^{2}/s^{2}\)]

    real(wp) :: rmag  !! position vector magnitude [km]
    real(wp) :: vmag  !! velocity vector magnitude [km/s]

    rmag = norm2(rv(1:3))
    vmag = norm2(rv(4:6))

    energy = (vmag**2 / two) - (mu / rmag)

    end function orbit_energy
!*****************************************************************************************

!*****************************************************************************************
!>
!  Compute the periapsis and apoapsis position and velocity magnitudes.
!
!@note For hyperbolic orbits (`a<0` and `e>1`), only the periapsis values are
!      meaningful. Parabolic orbits (`e=1`) are not supported.

    pure subroutine periapsis_apoapsis(mu,a,e,rp,ra,vp,va)

    implicit none

    real(wp),intent(in)  :: mu  !! gravitational parameter [\(km^{3}/s^{2}\)]
    real(wp),intent(in)  :: a   !! semimajor axis [km]
    real(wp),intent(in)  :: e   !! eccentricity [--]
    real(wp),intent(out) :: rp  !! periapsis position magnitude [km]
    real(wp),intent(out) :: ra  !! apoapsis position magnitude [km]
    real(wp),intent(out) :: vp  !! periapsis velocity magnitude [km/s]
    real(wp),intent(out) :: va  !! apoapsis velocity magnitude [km/s]

    real(wp) :: rarp   !! \(r_a + r_p \)
    real(wp) :: twomu  !! \( 2 \mu \)

    twomu = two * mu

    rp   = a*(one-e)
    ra   = a*(one+e)
    rarp = ra + rp
    vp   = sqrt(twomu*ra/(rp*rarp))
    va   = sqrt(twomu*rp/(ra*rarp))

    end subroutine periapsis_apoapsis
!*****************************************************************************************

!*****************************************************************************************
!>
!  Computes the sphere-of-influence radius of the secondary body.
!
!### See also
!  * R.H. Battin, "An Introduction to the Mathematics and
!    Methods of Astrodynamics, Revised Edition", AIAA, 1999.
!  * This is the approximate formula (8.74 from Battin).

    pure function sphere_of_influence(mu_primary, mu_secondary, r_ps) result(r_soi)

    implicit none

    real(wp),intent(in)   :: mu_primary   !! primary body gravitational parameter [km^3/s^2]
    real(wp),intent(in)   :: mu_secondary !! secondary body gravitational parameter [km^3/s^2]
    real(wp),intent(in)   :: r_ps         !! distance between the two bodies [km]
    real(wp)              :: r_soi        !! sphere of influence radius [km]

    real(wp),parameter :: two_fifths = two/five

    if (mu_primary>zero .and. mu_secondary>zero .and. r_ps>zero) then
        r_soi = r_ps * (mu_secondary/mu_primary)**two_fifths
    else
        r_soi = zero
    end if

    end function sphere_of_influence
!*****************************************************************************************

!*****************************************************************************************
!>
!  Computes the sphere-of-influence radius of the secondary body.
!
!### Notes
!  * `r` and `r_sp` should be in the same inertial frame.
!  * The mass of the spacecraft is neglected.
!
!### See also
!  * R.H. Battin, "An Introduction to the Mathematics and
!    Methods of Astrodynamics, Revised Edition", AIAA, 1999.
!  * This is the more complex formula, on p. 397 of Battin,
!    which is better for the Earth/Moon system.

    pure function sphere_of_influence_earth_moon(mu_primary, mu_secondary, r, r_sp) result(r_soi)

    implicit none

    real(wp),intent(in)              :: mu_primary   !! primary body gravitational parameter [km^3/s^2]
    real(wp),intent(in)              :: mu_secondary !! secondary body gravitational parameter [km^3/s^2]
    real(wp),dimension(3),intent(in) :: r            !! vector from the secondary body to the spacecraft [km]
    real(wp),dimension(3),intent(in) :: r_sp         !! vector from the secondary to the primary body [km]
    real(wp)                         :: r_soi        !! sphere of influence radius of the secondary body [km]

    real(wp) :: r_mag, r_sp_mag, alpha, ca, ca2, denom

    r_mag    = norm2(r)
    r_sp_mag = norm2(r_sp)

    if (mu_primary>zero .and. mu_secondary>zero .and. r_mag>zero .and. r_sp_mag>zero) then

        alpha = angle_between_vectors(r,r_sp)
        ca    = cos(alpha)
        ca2   = ca * ca

        denom = (mu_secondary**2/mu_primary**2)**(-one/five)*(one+three*ca2)**(one/ten) + &
                (two/five)*ca*((one+six*ca2)/(one+three*ca2))

        r_soi = r_sp_mag / denom

    else
        r_soi = zero
    end if

    end function sphere_of_influence_earth_moon
!*****************************************************************************************

!*****************************************************************************************
    end module orbital_mechanics_module
!*****************************************************************************************
