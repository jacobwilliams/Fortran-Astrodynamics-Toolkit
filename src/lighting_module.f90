!*****************************************************************************************
!> author: Jacob Williams
!
!  Routines for computing solar fraction, lighting, eclipses, etc.

    module lighting_module

    use kind_module,           only: wp
    use numbers_module,        only: pi, twopi, zero, one, two, c_light, fourpi, solar_luminosity
    use vector_module,         only: unit, cross, axis_angle_rotation
    use ephemeris_module,      only: ephemeris_class
    use transformation_module, only: icrf_frame
    use celestial_body_module, only: celestial_body, body_sun, body_ssb
    use conversion_module,     only: deg2rad, rad2deg, km2m
    use math_module,           only: wrap_angle

    implicit none

    private

    public :: from_j2000body_to_j2000ssb
    public :: apparent_position
    public :: get_sun_fraction   ! high-level routine
    public :: solar_fraction      ! low-level routine
    public :: solar_fraction_alt  ! low-level routine
    public :: solar_fraction_alt2 ! low-level routine
    public :: solar_fraction_multi ! low-level routine
    public :: solar_fraction_multi_wertz ! low-level routine
    public :: disk_intersection_area
    public :: cap_intersection_area
    public :: cubic_shadow_model  ! low-level routine
    public :: solar_radiation_pressure

    public :: lighting_module_test

    contains
!*****************************************************************************************

!********************************************************************************
!>
!  Compute the solar radiation pressure force vector on a spacecraft.

    function solar_radiation_pressure(area, cr, r_sc_sun, sunfrac) result (srp)

    real(wp),intent(in)              :: area      !! cross-sectional area of spacecraft [m^2]
    real(wp),intent(in)              :: cr        !! coefficient of reflectivity
    real(wp),dimension(3),intent(in) :: r_sc_sun  !! vector from spacecraft to sun [km]
    real(wp),intent(in)              :: sunfrac   !! sun fraction [0=total eclipse, 1=no eclipse]
    real(wp),dimension(3)            :: srp       !! solar radiation pressure force vector [N]

    real(wp) :: mag   !! srp magnitude
    real(wp) :: r_mag !! magnitude of `r_sc_sun`

    if (sunfrac==zero) then
        srp = zero
    else
        r_mag = norm2(r_sc_sun) * km2m ! (m)
        mag = sunfrac * cr * solar_luminosity * area / (c_light * km2m * fourpi * r_mag**2)
        srp = -mag * r_sc_sun * km2m / r_mag   ! (N)
    end if

    end function solar_radiation_pressure
!********************************************************************************

!********************************************************************************
!>
!  Compute the "sun fraction" using the selected shadow model.

    function get_sun_fraction(b, rad_body, rad_sun, eph, et, rv, model, rbubble, use_geometric, info) result (phi)

    type(celestial_body),intent(in)      :: b           !! eclipsing body
    real(wp),intent(in)                  :: rad_body    !! radius of the eclipsing body [km]
    real(wp),intent(in)                  :: rad_sun     !! radius of the Sun [km]
    class(ephemeris_class),intent(inout) :: eph         !! the ephemeris to use for sun and ssb (if necessary)
    real(wp),intent(in)                  :: et          !! observer ephemeris time (sec)
    real(wp),dimension(6),intent(in)     :: rv          !! state of the spacecraft (j2000-body frame)
    integer,intent(in)                   :: model       !! algorithm to use:
                                                        !!
                                                        !!  * 1: circular cubic shadow model
                                                        !!  * 2-4: solar fraction model
    real(wp),intent(in)                  :: rbubble     !! eclipse bubble [km]. see the reference.
                                                        !! if rbubble=0, then no bubble is used.
                                                        !! only used if model=1
    logical,intent(in),optional          :: use_geometric  !! if true, use geometric positions
                                                           !! (no light time or stellar aberration correction)
                                                           !! default = false
    character(len=:),allocatable,intent(out),optional :: info !! info string
    real(wp) :: phi !! solar fraction returned:
                    !!
                    !!  * if `model=1`, circular cubic sun frac value:
                    !!     * `>0` no eclipse
                    !!     * `<0` eclipse
                    !!     * `=0` on the eclipse line
                    !!  * if `model=2`, true solar fraction value [0=total eclipse, 1=no eclipse],
                    !!    with model of umbra/penumbra/antumbra (Wertz, 1978)
                    !!  * if `model=3`, alternate version of solar fraction (Montenbruck and Gill)
                    !!  * if `model=4`, alternate version of solar fraction (nyxspace)

    logical :: status_ok !! true if no problems
    real(wp),dimension(3) :: r_sun !! apparent state of the sun (j2000-ssb frame)
    real(wp),dimension(3) :: r_body !! apparent state of the eclipsing body (j2000-ssb frame)
    real(wp),dimension(6) :: rv_ssb !! state of the spacecraft !! (j2000-ssb frame)
    logical :: use_apparent

    if (present(use_geometric)) then
        use_apparent = .not. use_geometric
    else
        use_apparent = .true.
    end if

    if (use_apparent) then
        ! apparent position of sun and body wrt to the spacecraft
        call from_j2000body_to_j2000ssb(b, eph, et, rv, rv_ssb) ! state of spacecraft in j2000-ssb
        call apparent_position(eph, body_sun, et, rv_ssb, r_sun,  status_ok) ! apparent position of sun in j2000
        if (.not. status_ok) error stop 'error getting apparent sun position'
        call apparent_position(eph, b,        et, rv_ssb, r_body, status_ok) ! apparent position of body in j2000
        if (.not. status_ok) error stop 'error getting apparent body position'
    else
        ! use geometric positions
        r_body = -rv(1:3) ! geometric position of body wrt spacecraft in j2000
        call eph%get_r(et, body_sun, b, r_sun, status_ok) ! geometric position of sun wrt body in j2000
        if (.not. status_ok) error stop 'error getting geometric sun position'
        r_sun = r_body + r_sun ! geometric position of sun wrt spacecraft in j2000
    end if

    ! compute sun fraction value
    select case(model)
    case(1); call cubic_shadow_model( r_sun, rad_sun, r_body, rad_body, phi, rbubble)
    case(2); call solar_fraction(     r_sun, rad_sun, r_body, rad_body, phi, info)
    case(3); call solar_fraction_alt( r_sun, rad_sun, r_body, rad_body, phi, info)
    case(4); call solar_fraction_alt2(r_sun, rad_sun, r_body, rad_body, phi)
    case default
        error stop 'invalid sun fraction model'
    end select

    end function get_sun_fraction
!********************************************************************************

!*****************************************************************************************
!>
!  Compute the solar fraction visible due to an eclipse by another body.
!
!### Reference
!  * J. Wertz, "Spacecraft Attitude Determination and Control", 1978.
!    See Chapter 3 and Appendix A. Note that the implementation here corrects
!    a typo in this reference, and also protects for a division by zero.
!
!@note The area of the overlap in the penumbra is computed by [[cap_intersection_area]],
!      since the equation in the reference loses precision when the Sun is small
!      (it is the difference of angles of order \( \pi \), divided by \( 1 - \cos \rho_s \)).
!
!@note [[solar_fraction_multi_wertz]] is the same, for more than one body, and also
!      computes the gradient.

    subroutine solar_fraction(d_s, rs, d_p, rp, fraction, info)

    real(wp),dimension(3),intent(in) :: d_s !! vector from the spacecraft to the Sun
    real(wp),intent(in)              :: rs  !! radius of the Sun
    real(wp),dimension(3),intent(in) :: d_p !! vector from the spacecraft to the planet
    real(wp),intent(in)              :: rp  !! radius of the planet
    real(wp),intent(out)             :: fraction !! fraction of the Sun visible [0=total eclipse, 1=no eclipse]
    character(len=:),allocatable,intent(out),optional :: info !! info string

    real(wp) :: s !! distance from the planet to the Sun
    real(wp) :: rho_s !! angular radius of the Sun
    real(wp) :: rho_p !! angular radius of the planet
    real(wp) :: theta !! angular separation of the sun and planet as viewed by the spacecraft
    real(wp) :: ds !! distance from the spacecraft to the Sun
    real(wp) :: dp !! distance from the spacecraft to the planet
    real(wp) :: drho !! difference in angular radii of the planet and Sun
    real(wp) :: area !! area of the overlap [sr]

    if (rp<=zero) then ! no eclipse possible if the planet has no radius
        if (present(info)) info = 'no eclipse: planet radius <= 0'
        fraction = one
        return
    end if

    ds = norm2(d_s)
    dp = norm2(d_p)

    if (ds<=rs) then ! inside the Sun
        if (present(info)) info = 'inside Sun'
        fraction = one
        return
    else if (dp<=rp) then ! inside the planet
        if (present(info)) info = 'inside Planet'
        fraction = zero
        return
    end if

    s     = norm2(d_s - d_p)
    rho_s = asin(rs/ds)
    rho_p = asin(rp/dp)
    theta = atan2(norm2(cross(d_s,d_p)), dot_product(d_s,d_p))
    drho  = rho_p - rho_s

    if ( (ds>s) .and. (rho_p+rho_s>theta) .and. (theta>abs(drho)) ) then
        ! partial eclipse
        ! [the reference computes the area of the overlap as:
        !    2*(pi - crs*acos((crp-crs*cth)/(srs*sth))
        !          - crp*acos((crs-crp*cth)/(srp*sth))
        !          -     acos((cth-crs*crp)/(srs*srp)))
        !  where crs = cos(rho_s), srs = sin(rho_s), etc.]
        if (present(info)) info = 'penumbra'
        call cap_intersection_area(reshape([d_s/ds, d_p/dp],[3,2]), [rho_s, rho_p], area)
        fraction = one - area / (fourpi*sin(rho_s/two)**2) ! 2*pi*(1-cos(rho_s))
        fraction = min(one,max(zero,fraction)) ! to protect for roundoff near the edges
    else if ( (ds>s) .and. (drho>=theta) ) then
        ! total eclipse
        ! [the reference also compares `ds-s` to the length of the shadow cone,
        !  but that isn't necessary, since `drho<0` beyond the apex]
        if (present(info)) info = 'umbra'
        fraction = zero
    else if ( (ds>s) .and. (-drho>=theta) ) then   ! JW : typo in original reference
        ! annular eclipse
        if (present(info)) info = 'antumbra'
        fraction = one - (sin(rho_p/two)/sin(rho_s/two))**2 ! 1 - (1-cos(rho_p))/(1-cos(rho_s))
    else
        ! no eclipse
        if (present(info)) info = 'full sun'
        fraction = one
    end if

    end subroutine solar_fraction
!*****************************************************************************************

!********************************************************************************
!>
!  convert from a j2000-body frame to a j2000-ssb frame.

    subroutine from_j2000body_to_j2000ssb(b, eph, et, rv, rv_ssb)

    type(celestial_body),intent(in) :: b !! eclipsing body
    class(ephemeris_class),intent(inout) :: eph !! the ephemeris to use for body and ssb
    real(wp),intent(in) :: et !! ephemeris time (sec)
    real(wp),dimension(6),intent(in) :: rv !! j2000-body state (km, km/s)
    real(wp),dimension(6),intent(out) :: rv_ssb !! j2000-ssb state (km, km/s)

    type(icrf_frame) :: f1, f2
    logical :: status_ok

    f1 = icrf_frame(b=b)
    f2 = icrf_frame(b=body_ssb)
    call f1%transform(rv,f2,et,eph,rv_ssb,status_ok) ! from f1 to f2
    if (.not. status_ok) error stop 'transformation error in from_j2000body_to_j2000ssb'

    end subroutine from_j2000body_to_j2000ssb
!********************************************************************************

!********************************************************************************
!>
!  Return the position of a target body relative to an observer,
!  corrected for light time and stellar aberration.
!
!  see the SPICELIB routine `spkapo` (with 'lt+s')

    subroutine apparent_position(eph, b_target, et, rv_obs_ssb, r_target, status_ok)

    class(ephemeris_class),intent(inout) :: eph !! the ephemeris
    type(celestial_body),intent(in) :: b_target !! target body
    real(wp),dimension(6),intent(in) :: rv_obs_ssb !! state of the observer
                                                   !! (j2000 frame w.r.t. solar system barycenter)
    real(wp),intent(in) :: et !! observer ephemeris time (sec)
    real(wp),dimension(3),intent(out) :: r_target !! apparant state of the target (j2000 frame)
                                                  !! Corrected for one-way light time and stellar aberration
    logical,intent(out) :: status_ok !! true if no problems

    real(wp),dimension(3) :: r_targ_ssb !! target body r wrt. ssb
    real(wp) :: lt !! one-way light time [sec]

    ! Find the geometric position of the target body with respect to the
    ! solar system barycenter. Subtract the position of the observer
    ! to get the relative position. Use this to compute the one-way
    ! light time.
    call eph%get_r(et,b_target,body_ssb,r_targ_ssb,status_ok)
    if (.not. status_ok) return
    r_targ_ssb = r_targ_ssb - rv_obs_ssb(1:3) ! relative pos of target
    lt = norm2(r_targ_ssb) / c_light ! light time

    ! To correct for light time, find the position of the target body
    ! at the current epoch minus the one-way light time. Note that
    ! the observer remains where he is.
    call eph%get_r(et-lt,b_target,body_ssb,r_targ_ssb,status_ok)
    if (.not. status_ok) return
    r_targ_ssb = r_targ_ssb - rv_obs_ssb(1:3)

    ! At this point, r_targ_ssb contains the geometric or light-time
    ! corrected position of the target relative to the observer

    ! stellar aberration correction
    r_target = stellar_aberration(r_targ_ssb,rv_obs_ssb(4:6))

    contains

        function stellar_aberration ( pobj, vobs ) result(appobj)
            !!  Correct the apparent position of an object for stellar aberration.
            !!  see SPICELIB routine `STELAB`

            real(wp),dimension(3),intent(in) :: pobj
            real(wp),dimension(3),intent(in) :: vobs
            real(wp),dimension(3) :: appobj

            real(wp),dimension(3) :: u, vbyc,h
            real(wp) :: lensqr, sinphi, phi
            real(wp),parameter :: zero_tol = epsilon(1.0_wp) !! tolerance for zero

            u = unit(pobj)
            vbyc = vobs / c_light
            lensqr = dot_product ( vbyc, vbyc )
            if ( lensqr >= 1.0_wp) error stop 'velocity > speed of light'
            h = cross(u, vbyc)
            sinphi  = norm2 ( h )
            if ( abs(sinphi) > zero_tol ) then  ! if (sinphi /= 0)
                ! rotate the position of the object by phi
                ! radians about h to obtain the apparent position.
                phi = asin ( sinphi )
                call axis_angle_rotation ( pobj, h, phi, appobj )
            else
                ! observer is moving along the line of sight to the object,
                ! and no correction is required
                appobj = pobj
            end if

        end function stellar_aberration

    end subroutine apparent_position
!********************************************************************************

!********************************************************************************
!>
!  The "circular cubic" shadow model.
!
!### Reference
!  * J. Williams, et. al, "A new eclipse algorithm for use in
!    spacecraft trajectory optimization", 2023, AAS 23-243

    subroutine cubic_shadow_model(rsun, radsun, rplanet, radplanet, sunfrac, rbubble)

    real(wp),dimension(3),intent(in)   :: rsun      !! apparent position vector of sun wrt spacecraft [km]
    real(wp), intent(in)               :: radsun    !! radius of sun [km]
    real(wp),dimension(3), intent(in)  :: rplanet   !! apparent position vector of eclipsing body wrt spacecraft [km]
    real(wp), intent(in)               :: radplanet !! radius of the eclipsing body [km]
    real(wp), intent(out)              :: sunfrac   !! value of the function (>0 no eclipse,
                                                    !! <0 eclipse, =0 on the shadow line)
    real(wp),intent(in),optional       :: rbubble   !! eclipse bubble radius. if present, then `sunfrac` is
                                                    !! the value along an arc length of `rbubble`
                                                    !! in the direction of the max eclipse line.

    real(wp),dimension(3) :: r   !! radius vector from eclipsing body to spacecraft
    real(wp),dimension(3) :: rsb !! radius vector from the sun to the eclipsing body
    real(wp) :: tmp              !! temp value
    real(wp) :: alpha            !! [deg]
    real(wp) :: alpha0           !! [deg]
    real(wp) :: sin_alpha0       !! `sin(alpha0)`
    real(wp) :: rsbmag           !! magnitude of radius vector from the sun to the eclipsing body
    real(wp) :: rmag             !! magnitude of `r`
    logical :: compute_bubble    !! use the `rbubble` inputs to adjust `alpha`

    compute_bubble = present(rbubble)
    if (compute_bubble) compute_bubble = rbubble > zero

    r      = -rplanet
    rmag   = norm2(r)
    if (rmag<radplanet) then
        ! if inside the body, just return value from the surface
        r    = radplanet * unit(r)
        rmag = radplanet
    end if
    rsb        = rplanet - rsun
    alpha      = safe_acosd(dot_product(unit(r),unit(rsb)))
    if (compute_bubble) alpha = rad2deg*abs(wrap_angle(alpha*deg2rad-abs(rbubble)/rmag))
    rsbmag     = norm2(rsb)
    tmp        = (radsun + radplanet) / rsbmag
    sin_alpha0 = (one/rmag)*(radplanet*sqrt((one/tmp)**2-one)+sqrt(rmag**2-radplanet**2))*tmp
    alpha0     = safe_asind(sin_alpha0)
    sunfrac    = (alpha**2/(alpha0**2-alpha0**3/270.0_wp))*(one-alpha/270.0_wp)-one

    contains

        pure real(wp) function safe_asind(x)
            !! `asind` with range checking
            real(wp),intent(in) :: x
            safe_asind = asind(min(one,max(-one,x)))
        end function safe_asind

        pure real(wp) function safe_acosd(x)
            !! `acosd` with range checking
            real(wp),intent(in) :: x
            safe_acosd = acosd(min(one,max(-one,x)))
        end function safe_acosd

    end subroutine cubic_shadow_model
!*****************************************************************************************

!*****************************************************************************************
!>
!  Another eclipse model, using circular area assumptions.
!
!### References
!  * Montenbruck and Gill, "Satellite Orbits".
!  * The GMAT routine `ShadowState::FindShadowState`.
!
!@note `grad` is only nonzero in the penumbra and the antumbra. It is continuous
!      everywhere (including the edges of the penumbra), except at the apex of the
!      umbral cone, where the umbra, penumbra, and antumbra meet.

    subroutine solar_fraction_alt(d_s, rs, d_p, rp, percentsun, info, grad)

    real(wp),dimension(3),intent(in) :: d_s !! vector from the spacecraft to the Sun
    real(wp),intent(in)              :: rs  !! radius of the Sun
    real(wp),dimension(3),intent(in) :: d_p !! vector from the spacecraft to the planet
    real(wp),intent(in)              :: rp  !! radius of the planet
    real(wp),intent(out)             :: percentsun !! fraction of the Sun visible [0=total eclipse, 1=no eclipse]
    character(len=:),allocatable,intent(out),optional :: info !! info string

    real(wp),dimension(3),intent(out),optional :: grad !! gradient of `percentsun` w.r.t. the position of the spacecraft
                                                       !! (for fixed positions of the Sun and planet)
                                                       !! [1/(units of the position vectors)]

    real(wp),dimension(3) :: unitsun, d_s_hat, d_p_hat
    real(wp),dimension(3) :: drho_s, drho_p, dc !! gradients of `rho_s`, `rho_p`, and `c`
    real(wp) :: rho_s, rho_p, theta, rdotsun, d_s_mag, d_p_mag, c, a2, b2, x, y, area
    real(wp) :: alpha_s, alpha_p !! half angles of the arcs of the Sun and the body in the overlap

    !              [sc]
    !            /     \
    !        d_s       d_p
    !      /              \
    !  [sun] ---------- [body]

    if (present(grad)) grad = zero

    unitsun = unit(d_s - d_p) ! body to sun unit vector
    rdotsun = dot_product(-d_p,unitsun)

    if (rdotsun > zero) then
        ! sunny side of central body is always fully lit
        ! [the assumption here is the sun is always bigger than the body?]
        if (present(info)) info = 'full sun'
        percentsun = one
    else

        d_s_mag = norm2(d_s)
        d_p_mag = norm2(d_p)
        if (rs >= d_s_mag) then ! inside the Sun
            if (present(info)) info = 'inside Sun'
            percentsun = one
        else if (rp >= d_p_mag) then ! inside the planet
            if (present(info)) info = 'inside Planet'
            percentsun = zero
        else
            rho_s   = asin(rs/d_s_mag)
            rho_p   = asin(rp/d_p_mag)
            d_p_hat = unit(d_p)
            d_s_hat = unit(d_s)
            theta   = atan2(norm2(cross(d_p_hat,d_s_hat)), dot_product(d_p_hat,d_s_hat)) ! apparent distance from sun to body

            if (rho_s + rho_p <= theta) then ! full sunlight
                if (present(info)) info = 'full sunlight'
                percentsun = one
            else if (theta <= rho_p-rho_s) then ! umbra
                if (present(info)) info = 'umbra'
                percentsun = zero
            else if ( (abs(rho_s-rho_p)<theta) .and. (theta < rho_s + rho_p) ) then ! penumbra
                if (present(info)) info = 'penumbra'
                ! see montenbruck and gill, eq. 3.87-3.94
                ! [the angles are computed with atan2 rather than acos, which
                !  is inaccurate when the body is much bigger than the Sun]
                c          = theta
                a2         = rho_s*rho_s
                b2         = rho_p*rho_p
                x          = ((c-rho_p)*(c+rho_p) + a2) / (two * c)
                y          = sqrt(max(zero, (rho_s-x)*(rho_s+x)))
                alpha_s    = atan2(y, x)   ! acos(x/rho_s)
                alpha_p    = atan2(y, c-x) ! acos((c-x)/rho_p)
                area       = a2*alpha_s + b2*alpha_p - c*y
                percentsun = one - area / (pi * a2)
                if (present(grad)) then
                    call angular_radius_gradients()
                    dc = ( (d_s_hat - cos(c)*d_p_hat)/d_p_mag + &
                           (d_p_hat - cos(c)*d_s_hat)/d_s_mag ) / sin(c)
                    grad = - ( two*rho_s*alpha_s * drho_s + &
                               two*rho_p*alpha_p * drho_p - &
                               two*y             * dc ) / (pi * a2) &
                           + two * area / (pi * a2 * rho_s) * drho_s
                end if
            else ! antumbra
                if (present(info)) info = 'antumbra'
                percentsun =  one - rho_p*rho_p/(rho_s*rho_s)
                if (present(grad)) then
                    call angular_radius_gradients()
                    grad = two * (rho_p/rho_s**2) * ( (rho_p/rho_s)*drho_s - drho_p )
                end if
            end if
        end if
    end if

    contains

        subroutine angular_radius_gradients()
            !! compute `drho_s` and `drho_p`
            drho_s = (tan(rho_s)/d_s_mag) * d_s_hat
            drho_p = (tan(rho_p)/d_p_mag) * d_p_hat
        end subroutine angular_radius_gradients

    end subroutine solar_fraction_alt
!*****************************************************************************************

!*****************************************************************************************
!>
!  Fraction of the Sun that is visible when any number of spherical bodies
!  can eclipse it at the same time.
!
!  This is the [[solar_fraction_alt]] model (the Sun and the bodies are disks with
!  their apparent angular radii, and the overlaps are computed as if the disks were
!  in a plane), extended to more than one body. The eclipsed part of the Sun is the
!  union of the bodies' disks on the Sun's disk, and its area is computed by
!  inclusion-exclusion. For two bodies:
!  \( |S \cap (P_1 \cup P_2)| = |S \cap P_1| + |S \cap P_2| - |S \cap P_1 \cap P_2| \).
!  The areas of the intersections are computed by [[disk_intersection_area]].
!
!  The disks are placed in the plane with an azimuthal equidistant projection centered on
!  the Sun, so the distance from the center of the Sun to the center of each body is the
!  angle between them, as in [[solar_fraction_alt]]. With one body, the result is the
!  same as [[solar_fraction_alt]].
!
!  A body is ignored if the spacecraft is on its sunny side, and the Sun is
!  totally eclipsed if the spacecraft is inside a body (the same tests as
!  [[solar_fraction_alt]]).
!
!### References
!  * Montenbruck and Gill, "Satellite Orbits".
!  * M. Hippke, R. Heller, "An exact and fast solution for the common overlap of three
!    disks in mutual transits and eclipses", arXiv:2611.31456, 2026.
!
!@note Multiplying the solar fractions of the bodies is only exact when at most one
!      of them overlaps the Sun. For example, if two bodies each cover a different
!      half of the Sun, the product is 1/4 but the Sun is totally eclipsed.
!
!@note The cost grows as \( 2^m \), where \( m \) is the number of bodies that overlap
!      the Sun at the same time (at most 30 are allowed).
!
!@note [[solar_fraction_multi_wertz]] is the same, for the spherical model of [[solar_fraction]].

    subroutine solar_fraction_multi(d_s, rs, d_p, rp, percentsun, info, grad)

    real(wp),dimension(3),intent(in)   :: d_s !! vector from the spacecraft to the Sun
    real(wp),intent(in)                :: rs  !! radius of the Sun
    real(wp),dimension(:,:),intent(in) :: d_p !! vectors from the spacecraft to the bodies `(3,n)`
    real(wp),dimension(:),intent(in)   :: rp  !! radii of the bodies `(n)`
    real(wp),intent(out)               :: percentsun !! fraction of the Sun visible [0=total eclipse, 1=no eclipse]
    character(len=:),allocatable,intent(out),optional :: info !! info string
    real(wp),dimension(3),intent(out),optional :: grad !! gradient of `percentsun` w.r.t. the position of the spacecraft
                                                       !! (for fixed positions of the Sun and bodies)
                                                       !! [1/(units of the position vectors)]

    integer,parameter :: max_overlapping = 30 !! max number of bodies that can overlap the Sun

    ! for each body that overlaps the Sun:
    real(wp),dimension(size(rp))   :: rho      !! angular radius
    real(wp),dimension(size(rp))   :: dp_mag   !! distance from the spacecraft
    real(wp),dimension(size(rp))   :: cos_th   !! cosine of the angle from the Sun
    real(wp),dimension(size(rp))   :: f        !! \( \theta / \sin \theta \)
    real(wp),dimension(size(rp))   :: h        !! \( -(df/d\theta)/\sin \theta \)
    real(wp),dimension(3,size(rp)) :: p_hat    !! unit vector from the spacecraft
    real(wp),dimension(3,size(rp)) :: q        !! center of the disk in the plane (3d vector)

    ! the disks (the Sun is the first one):
    real(wp),dimension(2,size(rp)+1) :: c      !! centers
    real(wp),dimension(size(rp)+1)   :: r      !! radii
    real(wp),dimension(2,size(rp)+1) :: dudc   !! derivatives of the eclipsed area w.r.t. `c`
    real(wp),dimension(size(rp)+1)   :: dudr   !! derivatives of the eclipsed area w.r.t. `r`

    real(wp),dimension(3) :: s_hat, x_hat, y_hat, w, g, dcos_th, drho_s, du
    real(wp) :: d_s_mag, rho_s, rho_p, cth, theta, u, a
    integer :: i, j, m

    percentsun = one
    if (present(grad)) grad = zero
    if (present(info)) info = 'full sunlight'

    d_s_mag = norm2(d_s)
    if (rs >= d_s_mag) then ! inside the Sun
        if (present(info)) info = 'inside Sun'
        return
    end if
    s_hat = d_s / d_s_mag
    rho_s = asin(rs/d_s_mag)

    ! the bodies that overlap the Sun:
    m = 0
    do i = 1, size(rp)
        if (dot_product(-d_p(:,i),unit(d_s - d_p(:,i))) > zero) cycle ! sunny side of the body
        a = norm2(d_p(:,i))
        if (rp(i) >= a) then ! inside the body
            if (present(info)) info = 'inside Planet'
            percentsun = zero
            return
        end if
        rho_p  = asin(rp(i)/a)
        w      = d_p(:,i) / a
        cth    = dot_product(w,s_hat)
        w      = w - cth*s_hat        ! component perpendicular to the Sun
        theta  = atan2(norm2(w),cth)  ! angle between the Sun and the body
        if (theta >= rho_s + rho_p) cycle ! doesn't overlap the Sun
        if (theta <= rho_p - rho_s) then  ! covers the Sun
            if (present(info)) info = 'umbra'
            percentsun = zero
            return
        end if
        m = m + 1
        if (m > max_overlapping) error stop 'solar_fraction_multi: too many bodies overlap the Sun'
        rho(m)      = rho_p
        dp_mag(m)   = a
        p_hat(:,m)  = d_p(:,i) / a
        cos_th(m)   = cth
        call theta_functions(theta, f(m), h(m))
        q(:,m)      = f(m) * w  ! the azimuthal equidistant projection
    end do
    if (m==0) return

    ! coordinates in the plane perpendicular to the Sun
    i = minloc(abs(s_hat),1)
    x_hat = zero
    x_hat(i) = one
    x_hat = unit(x_hat - dot_product(x_hat,s_hat)*s_hat)
    y_hat = cross(s_hat,x_hat)
    c(:,1) = zero
    r(1)   = rho_s
    do j = 1, m
        c(:,j+1) = [dot_product(q(:,j),x_hat), dot_product(q(:,j),y_hat)]
        r(j+1)   = rho(j)
    end do

    ! the eclipsed area
    if (present(grad)) then
        call eclipsed_area(c(:,1:m+1), r(1:m+1), .false., u, dudc(:,1:m+1), dudr(1:m+1))
    else
        call eclipsed_area(c(:,1:m+1), r(1:m+1), .false., u)
    end if

    percentsun = max(zero, min(one, one - u / (pi*rho_s**2)))
    if (present(info)) info = eclipse_info(u, percentsun)

    if (present(grad)) then
        ! chain rule from the disks to the spacecraft position.
        drho_s = (tan(rho_s)/d_s_mag) * s_hat
        du = dudr(1) * drho_s
        do j = 1, m
            ! radius:
            du = du + dudr(j+1) * (tan(rho(j))/dp_mag(j)) * p_hat(:,j)
            ! center: q = f(theta) * (p_hat - cos(theta)*s_hat), and
            ! the gradient of the area w.r.t. q is g (perpendicular to s_hat).
            ! [the rotation of x_hat and y_hat doesn't change the area]
            g = dudc(1,j+1)*x_hat + dudc(2,j+1)*y_hat
            dcos_th = - (s_hat - cos_th(j)*p_hat(:,j)) / dp_mag(j) &
                      - (p_hat(:,j) - cos_th(j)*s_hat) / d_s_mag
            du = du - h(j) * dot_product(g,p_hat(:,j)) * dcos_th &
                    - f(j) * (g - dot_product(g,p_hat(:,j))*p_hat(:,j)) / dp_mag(j) &
                    + f(j) * cos_th(j) * g / d_s_mag
        end do
        grad = - du / (pi*rho_s**2) + two * u / (pi*rho_s**3) * drho_s
    end if

    contains

        pure subroutine theta_functions(theta, f, h)
            !! \( f = \theta / \sin \theta \) and
            !! \( h = (\sin \theta - \theta \cos \theta) / \sin^3 \theta \),
            !! with series for small angles.
            real(wp),intent(in)  :: theta
            real(wp),intent(out) :: f
            real(wp),intent(out) :: h
            real(wp) :: t2
            if (theta < 0.01_wp) then
                t2 = theta*theta
                f = one + t2*(one/6.0_wp + t2*7.0_wp/360.0_wp)
                h = one/3.0_wp + t2*(two/15.0_wp + t2*two/63.0_wp)
            else
                f = theta / sin(theta)
                h = (sin(theta) - theta*cos(theta)) / sin(theta)**3
            end if
        end subroutine theta_functions

    end subroutine solar_fraction_multi
!*****************************************************************************************

!*****************************************************************************************
!>
!  Fraction of the Sun that is visible when any number of spherical bodies
!  can eclipse it at the same time, with the spherical model of [[solar_fraction]].
!
!  The Sun and the bodies are circular caps on the sphere of directions seen from the
!  spacecraft, with their apparent angular radii, and the solar fraction is the ratio of
!  the solid angles. The eclipsed part of the Sun is the union of the bodies' caps on the
!  Sun's cap, and its area is computed by inclusion-exclusion (see [[solar_fraction_multi]]).
!  The areas of the intersections are computed by [[cap_intersection_area]].
!  With one body, the result is the same as [[solar_fraction]].
!
!  A body only eclipses the Sun if the spacecraft is farther from the Sun than it is,
!  and the Sun is totally eclipsed if the spacecraft is inside a body
!  (the same tests as [[solar_fraction]]).
!
!### References
!  * J. Wertz, "Spacecraft Attitude Determination and Control", 1978.
!  * M. Hippke, R. Heller, "An exact and fast solution for the common overlap of three
!    disks in mutual transits and eclipses", arXiv:2611.31456, 2026.
!
!@note The cost grows as \( 2^m \), where \( m \) is the number of bodies that overlap
!      the Sun at the same time (at most 30 are allowed).

    subroutine solar_fraction_multi_wertz(d_s, rs, d_p, rp, percentsun, info, grad)

    real(wp),dimension(3),intent(in)   :: d_s !! vector from the spacecraft to the Sun
    real(wp),intent(in)                :: rs  !! radius of the Sun
    real(wp),dimension(:,:),intent(in) :: d_p !! vectors from the spacecraft to the bodies `(3,n)`
    real(wp),dimension(:),intent(in)   :: rp  !! radii of the bodies `(n)`
    real(wp),intent(out)               :: percentsun !! fraction of the Sun visible [0=total eclipse, 1=no eclipse]
    character(len=:),allocatable,intent(out),optional :: info !! info string
    real(wp),dimension(3),intent(out),optional :: grad !! gradient of `percentsun` w.r.t. the position of the spacecraft
                                                       !! (for fixed positions of the Sun and bodies)
                                                       !! [1/(units of the position vectors)]

    integer,parameter :: max_overlapping = 30 !! max number of bodies that can overlap the Sun

    ! the caps (the Sun is the first one):
    real(wp),dimension(3,size(rp)+1) :: c      !! unit vectors to the centers
    real(wp),dimension(size(rp)+1)   :: r      !! angular radii
    real(wp),dimension(size(rp)+1)   :: dist   !! distances from the spacecraft
    real(wp),dimension(3,size(rp)+1) :: dudc   !! derivatives of the eclipsed area w.r.t. `c`
    real(wp),dimension(size(rp)+1)   :: dudr   !! derivatives of the eclipsed area w.r.t. `r`

    real(wp),dimension(3) :: du
    real(wp) :: rho_p, theta, u, a, area_sun
    integer :: i, j, m

    percentsun = one
    if (present(grad)) grad = zero
    if (present(info)) info = 'full sunlight'

    dist(1) = norm2(d_s)
    if (rs >= dist(1)) then ! inside the Sun
        if (present(info)) info = 'inside Sun'
        return
    end if
    c(:,1) = d_s / dist(1)
    r(1)   = asin(rs/dist(1))

    ! the bodies that overlap the Sun:
    m = 1
    do i = 1, size(rp)
        if (rp(i) <= zero) cycle ! no eclipse if the body has no radius
        a = norm2(d_p(:,i))
        if (rp(i) >= a) then ! inside the body
            if (present(info)) info = 'inside Planet'
            percentsun = zero
            return
        end if
        if (dist(1) <= norm2(d_s - d_p(:,i))) cycle ! the body isn't between the spacecraft and the Sun
        rho_p = asin(rp(i)/a)
        theta = atan2(norm2(cross(d_p(:,i),d_s)), dot_product(d_p(:,i),d_s)) ! angle between the Sun and the body
        if (theta >= r(1) + rho_p) cycle ! doesn't overlap the Sun
        if (theta <= rho_p - r(1)) then  ! covers the Sun
            if (present(info)) info = 'umbra'
            percentsun = zero
            return
        end if
        m = m + 1
        if (m > max_overlapping+1) error stop 'solar_fraction_multi_wertz: too many bodies overlap the Sun'
        dist(m) = a
        c(:,m)  = d_p(:,i) / a
        r(m)    = rho_p
    end do
    if (m==1) return

    ! the eclipsed area
    if (present(grad)) then
        call eclipsed_area(c(:,1:m), r(1:m), .true., u, dudc(:,1:m), dudr(1:m))
    else
        call eclipsed_area(c(:,1:m), r(1:m), .true., u)
    end if

    area_sun   = fourpi * sin(r(1)/two)**2 ! 2*pi*(1-cos(rho_s))
    percentsun = max(zero, min(one, one - u / area_sun))
    if (present(info)) info = eclipse_info(u, percentsun)

    if (present(grad)) then
        ! chain rule from the caps to the spacecraft position.
        ! for each cap: the gradient of the angular radius is `tan(rho)/dist * c`, and the
        ! derivative of the center is `-(I - c c^T)/dist` (`dudc` is perpendicular to `c`).
        du = zero
        do j = 1, m
            du = du + dudr(j) * (tan(r(j))/dist(j)) * c(:,j) - dudc(:,j) / dist(j)
        end do
        grad = - du / area_sun + &
                 u / area_sun**2 * twopi * sin(r(1)) * (tan(r(1))/dist(1)) * c(:,1)
    end if

    end subroutine solar_fraction_multi_wertz
!*****************************************************************************************

!*****************************************************************************************
!>
!  Area of the part of the first disk (or cap) that is covered by the union of the
!  others, by inclusion-exclusion over the sets of the others, and its derivatives.
!  Used by [[solar_fraction_multi]] and [[solar_fraction_multi_wertz]].

    subroutine eclipsed_area(c, r, spherical, u, dudc, dudr)

    real(wp),dimension(:,:),intent(in) :: c !! centers `(2,n)` of disks, or unit vectors `(3,n)` to the centers of caps
    real(wp),dimension(:),intent(in)   :: r !! radii (or angular radii) `(n)`
    logical,intent(in)                 :: spherical !! if true, they are caps ([[cap_intersection_area]]),
                                                    !! otherwise disks ([[disk_intersection_area]])
    real(wp),intent(out)               :: u !! area of the first one covered by the others
    real(wp),dimension(:,:),intent(out),optional :: dudc !! derivatives of `u` w.r.t. `c`
    real(wp),dimension(:),intent(out),optional   :: dudr !! derivatives of `u` w.r.t. `r`

    real(wp),dimension(size(c,1),size(r)) :: dadc !! derivatives of one intersection area w.r.t. `c`
    real(wp),dimension(size(r))           :: dadr !! derivatives of one intersection area w.r.t. `r`
    integer,dimension(size(r))            :: idx  !! indices of the ones in one intersection
    real(wp) :: a, sgn
    integer :: j, k, mask
    logical :: derivs

    derivs = present(dudc) .and. present(dudr)
    u = zero
    if (present(dudc)) dudc = zero
    if (present(dudr)) dudr = zero

    do mask = 1, 2**(size(r)-1) - 1
        k = 1
        idx(1) = 1
        do j = 2, size(r)
            if (btest(mask,j-2)) then
                k = k + 1
                idx(k) = j
            end if
        end do
        sgn = merge(one, -one, mod(k,2)==0) ! + for an odd number of the others
        if (spherical) then
            if (derivs) then
                call cap_intersection_area(c(:,idx(1:k)), r(idx(1:k)), a, dadc(:,1:k), dadr(1:k))
            else
                call cap_intersection_area(c(:,idx(1:k)), r(idx(1:k)), a)
            end if
        else
            if (derivs) then
                call disk_intersection_area(c(:,idx(1:k)), r(idx(1:k)), a, dadc(:,1:k), dadr(1:k))
            else
                call disk_intersection_area(c(:,idx(1:k)), r(idx(1:k)), a)
            end if
        end if
        u = u + sgn*a
        if (derivs) then
            dudc(:,idx(1:k)) = dudc(:,idx(1:k)) + sgn*dadc(:,1:k)
            dudr(idx(1:k))   = dudr(idx(1:k))   + sgn*dadr(1:k)
        end if
    end do

    end subroutine eclipsed_area
!*****************************************************************************************

!*****************************************************************************************
!>
!  Info string for [[solar_fraction_multi]] and [[solar_fraction_multi_wertz]].

    pure function eclipse_info(u, percentsun) result(info)

    real(wp),intent(in) :: u          !! eclipsed area
    real(wp),intent(in) :: percentsun !! solar fraction
    character(len=:),allocatable :: info

    if (u <= zero) then
        info = 'full sunlight'
    else if (percentsun <= zero) then
        info = 'umbra'
    else
        info = 'partial eclipse'
    end if

    end function eclipse_info
!*****************************************************************************************

!*****************************************************************************************
!>
!  Area of the intersection of any number of disks in a plane, and its
!  derivatives with respect to the centers and radii of the disks.
!
!  This is the method of Hippke & Heller (2026) for three disks, generalized to any
!  number of them:
!
!  * The intersection is empty if any two disks are disjoint.
!  * A disk that contains another one is removed, since it doesn't change the intersection.
!  * The remaining circles each cross all the others at two points. The boundary of
!    the intersection is made of the arcs between consecutive crossings on each circle
!    whose midpoints are inside all the other disks.
!  * The area follows from Green's theorem: the sum of the circular segments cut off by
!    the boundary arcs, plus the area of the polygon of their end points.
!
!  The derivatives are the shape derivative of the area: moving the boundary by
!  \( \delta \mathbf{x} \) changes the area by \( \oint \hat{\mathbf{n}} \cdot \delta \mathbf{x} \, ds \).
!  So, for the arcs of circle \( k \) from angle \( \phi_a \) to \( \phi_b \),
!  \( \partial A / \partial r_k = \sum r_k (\phi_b - \phi_a) \) and
!  \( \partial A / \partial \mathbf{c}_k = \sum r_k [\sin \phi_b - \sin \phi_a, \cos \phi_a - \cos \phi_b] \).
!  They are zero for a removed disk.
!
!### References
!  * M. Hippke, R. Heller, "An exact and fast solution for the common overlap of three
!    disks in mutual transits and eclipses", arXiv:2611.31456, 2026.
!  * M. P. Fewell, "Area of Common Overlap of Three Circles", DSTO-TN-0722,
!    Defence Science and Technology Organisation, Australia, 2006.
!  * W. Kahan, "Miscalculating Area and Angles of a Needle-like Triangle",
!    Lecture notes, University of California, Berkeley, 2014.

    pure subroutine disk_intersection_area(c, r, area, dadc, dadr)

    real(wp),dimension(:,:),intent(in) :: c    !! centers of the disks `(2,n)`
    real(wp),dimension(:),intent(in)   :: r    !! radii of the disks `(n)`
    real(wp),intent(out)               :: area !! area of the intersection of the disks
    real(wp),dimension(:,:),intent(out),optional :: dadc !! derivatives of `area` w.r.t. `c` `(2,n)`
    real(wp),dimension(:),intent(out),optional   :: dadr !! derivatives of `area` w.r.t. `r` `(n)`

    logical,dimension(size(r)) :: keep   !! the disks that aren't removed
    real(wp),dimension(2*size(r)) :: phi !! angles of the crossings on one circle
    ! the boundary arcs:
    integer,dimension(2*size(r)**2)  :: arc_k    !! circle
    real(wp),dimension(2*size(r)**2) :: arc_phi  !! start angle
    real(wp),dimension(2*size(r)**2) :: arc_dphi !! angle swept

    real(wp),dimension(2) :: pm, u, v, p0
    real(wp) :: d, a, hc, beta, alpha, dphi
    integer :: n, i, j, k, l, narc

    n = size(r)
    area = zero
    if (present(dadc)) dadc = zero
    if (present(dadr)) dadr = zero
    if (n==0) return

    ! the intersection is empty if any two disks are disjoint
    do i = 1, n-1
        do j = i+1, n
            if (norm2(c(:,j)-c(:,i)) >= r(i)+r(j)) return
        end do
    end do

    ! remove each disk that contains another one
    ! (of two identical disks, the first one is kept)
    keep = .true.
    do i = 1, n
        do j = 1, n
            if (j==i) cycle
            d = norm2(c(:,j)-c(:,i))
            if (d <= r(i)-r(j)) then ! i contains j
                if (d <= r(j)-r(i) .and. i<j) cycle ! identical
                keep(i) = .false.
                exit
            end if
        end do
    end do

    if (count(keep)==1) then
        k = findloc(keep,.true.,1)
        area = pi*r(k)**2
        if (present(dadr)) dadr(k) = two*pi*r(k)
        return
    end if

    ! the boundary arcs
    narc = 0
    do k = 1, n
        if (.not. keep(k)) cycle
        l = 0
        do j = 1, n
            if (j==k .or. .not. keep(j)) cycle
            ! the two crossings of circles k and j
            d     = norm2(c(:,j)-c(:,k))
            a     = ((d-r(j))*(d+r(j)) + r(k)**2) / (two*d) ! distance from center k to the chord
            hc    = half_chord(d, r(k), r(j))
            beta  = atan2(c(2,j)-c(2,k), c(1,j)-c(1,k))
            alpha = atan2(hc, a)
            phi(l+1) = modulo(beta-alpha, twopi)
            phi(l+2) = modulo(beta+alpha, twopi)
            l = l + 2
        end do
        call sort(phi(1:l))
        do i = 1, l
            if (i<l) then
                dphi = phi(i+1) - phi(i)
            else
                dphi = phi(1) + twopi - phi(l)
            end if
            if (dphi <= zero) cycle
            pm = c(:,k) + r(k)*[cos(phi(i)+dphi/two), sin(phi(i)+dphi/two)]
            if (inside_others(pm,k)) then
                narc = narc + 1
                arc_k(narc)    = k
                arc_phi(narc)  = phi(i)
                arc_dphi(narc) = dphi
            end if
        end do
    end do
    if (narc==0) return ! the disks overlap in pairs, but not all together

    ! Green's theorem: the segments, plus the polygon (with the vertices
    ! relative to the first one, to reduce roundoff)
    k = arc_k(1)
    p0 = c(:,k) + r(k)*[cos(arc_phi(1)), sin(arc_phi(1))]
    do i = 1, narc
        k = arc_k(i)
        u = r(k)*[cos(arc_phi(i)), sin(arc_phi(i))]
        v = r(k)*[cos(arc_phi(i)+arc_dphi(i)), sin(arc_phi(i)+arc_dphi(i))]
        area = area + r(k)**2 * x_minus_sin_x(arc_dphi(i)) / two + &
                      cross2(c(:,k)+u-p0, c(:,k)+v-p0) / two
        if (present(dadr)) dadr(k) = dadr(k) + r(k)*arc_dphi(i)
        if (present(dadc)) dadc(:,k) = dadc(:,k) + [v(2)-u(2), u(1)-v(1)]
    end do
    area = max(zero, area)

    contains

        pure logical function inside_others(p,k)
            !! true if the point `p` is inside all the disks except `k`
            real(wp),dimension(2),intent(in) :: p
            integer,intent(in) :: k
            integer :: j
            inside_others = .true.
            do j = 1, n
                if (j==k .or. .not. keep(j)) cycle
                if (norm2(p-c(:,j)) > r(j)) then
                    inside_others = .false.
                    return
                end if
            end do
        end function inside_others

        pure real(wp) function half_chord(d, r1, r2)
            !! Half the length of the common chord of two circles with radii
            !! `r1` and `r2` and centers `d` apart. This is the height of the triangle
            !! with sides `d`, `r1`, `r2`, computed with the stable formula of Kahan (2014).
            real(wp),intent(in) :: d, r1, r2
            real(wp) :: x, y, z, t
            x = d; y = r1; z = r2   ! sort: x >= y >= z
            if (x<y) then; t = x; x = y; y = t; end if
            if (y<z) then; t = y; y = z; z = t; end if
            if (x<y) then; t = x; x = y; y = t; end if
            t = (x+(y+z)) * (z-(x-y)) * (z+(x-y)) * (x+(y-z))
            half_chord = sqrt(max(zero,t)) / (two*d)
        end function half_chord

        pure real(wp) function x_minus_sin_x(x)
            !! \( x - \sin x \), with a series for small `x`.
            real(wp),intent(in) :: x
            real(wp) :: x2
            if (x < 0.5_wp) then
                x2 = x*x
                x_minus_sin_x = x*x2*(one/6.0_wp - x2*(one/120.0_wp - x2*(one/5040.0_wp - &
                                x2*(one/362880.0_wp - x2*(one/39916800.0_wp - &
                                x2*(one/6227020800.0_wp - x2/1307674368000.0_wp))))))
            else
                x_minus_sin_x = x - sin(x)
            end if
        end function x_minus_sin_x

        pure real(wp) function cross2(a,b)
            !! 2d cross product
            real(wp),dimension(2),intent(in) :: a, b
            cross2 = a(1)*b(2) - a(2)*b(1)
        end function cross2

        pure subroutine sort(x)
            !! insertion sort (the arrays are small)
            real(wp),dimension(:),intent(inout) :: x
            integer :: i, j
            real(wp) :: t
            do i = 2, size(x)
                t = x(i)
                j = i - 1
                do while (j >= 1)
                    if (x(j) <= t) exit
                    x(j+1) = x(j)
                    j = j - 1
                end do
                x(j+1) = t
            end do
        end subroutine sort

    end subroutine disk_intersection_area
!*****************************************************************************************

!*****************************************************************************************
!>
!  Area (solid angle) of the intersection of any number of circular caps on the unit
!  sphere, and its derivatives with respect to the centers and angular radii of the caps.
!
!  This is the spherical version of [[disk_intersection_area]]. The boundary of the
!  intersection is found the same way (the arcs between consecutive crossings on each
!  circle whose midpoints are inside all the other caps), and the area is also the sum of
!  the segments cut off by the arcs, plus the polygon (with geodesic sides) of their end points:
!
!  * The segment of cap \( k \) cut off by an arc that spans the angle \( \Delta \phi \)
!    around its center is the sector, \( (1 - \cos \rho_k) \Delta \phi \), minus the
!    isosceles triangle with the center, whose area \( E \) is given by
!    \( \tan (E/2) = \tau \sin \Delta \phi / (1 + \tau \cos \Delta \phi) \),
!    where \( \tau = \tan^2 (\rho_k/2) \).
!  * The polygon is the sum of the (signed) triangles from its first vertex
!    \( \mathbf{p}_0 \) to each arc, from \( \mathbf{p}_a \) to \( \mathbf{p}_b \), using
!    \( \tan (E/2) = \mathbf{p}_0 \cdot (\mathbf{p}_a \times \mathbf{p}_b) /
!    (1 + \mathbf{p}_0 \cdot \mathbf{p}_a + \mathbf{p}_a \cdot \mathbf{p}_b + \mathbf{p}_b \cdot \mathbf{p}_0) \)
!    (Van Oosterom & Strackee, 1983).
!
!  This is used when all the corners are within 60 degrees of the first one. Otherwise
!  (where the polygon could have nearly antipodal corners), the area is computed with
!  the Gauss-Bonnet theorem:
!  \( A = 2 \pi - \sum \cos \rho_k \Delta \phi_k - \sum \epsilon_v \),
!  where the first sum is over the arcs (\( \cot \rho_k \) is the geodesic curvature of
!  circle \( k \), and \( \sin \rho_k \Delta \phi_k \) is the length of the arc), and
!  the second is over the corners, where the boundary turns by the angle \( \epsilon_v \).
!  Both are exact, but the error of the first is relative to the area (rather than to
!  \( 2 \pi \)), which matters for small caps like the Sun.
!
!  The derivatives are the shape derivative of the area. For the arcs of circle \( k \),
!  from point \( \mathbf{p}_a \) to \( \mathbf{p}_b \):
!  \( \partial A / \partial \rho_k = \sum \sin \rho_k \Delta \phi_k \) (the length of the arcs),
!  and for a rotation \( \boldsymbol{\omega} \) of the cap,
!  \( \delta A = \boldsymbol{\omega} \cdot \sum (\mathbf{p}_b - \mathbf{p}_a) \).
!  So the derivative w.r.t. the center \( \mathbf{c}_k \) (for changes that keep it a unit vector) is
!  \( \sum (\mathbf{p}_b - \mathbf{p}_a) \times \mathbf{c}_k \), which is perpendicular to \( \mathbf{c}_k \).
!
!@note The angular radii must be in \( [0, \pi/2] \) (at most a hemisphere).
!
!### References
!  * M. Hippke, R. Heller, "An exact and fast solution for the common overlap of three
!    disks in mutual transits and eclipses", arXiv:2611.31456, 2026.
!  * A. Van Oosterom, J. Strackee, "The Solid Angle of a Plane Triangle",
!    IEEE Transactions on Biomedical Engineering, BME-30(2), 1983.

    pure subroutine cap_intersection_area(c, rho, area, dadc, dadrho)

    real(wp),dimension(:,:),intent(in) :: c    !! unit vectors to the centers of the caps `(3,n)`
    real(wp),dimension(:),intent(in)   :: rho  !! angular radii of the caps `(n)` [rad]
    real(wp),intent(out)               :: area !! area of the intersection of the caps [sr]
    real(wp),dimension(:,:),intent(out),optional :: dadc   !! derivatives of `area` w.r.t. `c` `(3,n)`
    real(wp),dimension(:),intent(out),optional   :: dadrho !! derivatives of `area` w.r.t. `rho` `(n)`

    logical,dimension(size(rho))      :: keep    !! the caps that aren't removed
    real(wp),dimension(3,size(rho))   :: e1, e2  !! bases perpendicular to the centers
    real(wp),dimension(3,size(rho))   :: g       !! sums of the chords of the arcs of each cap
    real(wp),dimension(2*size(rho))   :: phi     !! angles of the crossings on one circle
    integer,dimension(2*size(rho))    :: partner !! the other circle at each crossing
    ! the boundary arcs:
    integer,dimension(2*size(rho)**2)  :: arc_k    !! circle
    integer,dimension(2*size(rho)**2)  :: arc_j    !! the other circle at the end of the arc
    real(wp),dimension(2*size(rho)**2) :: arc_phi  !! start angle
    real(wp),dimension(2*size(rho)**2) :: arc_dphi !! angle swept

    real(wp),dimension(3) :: pa, pb, p0
    real(wp) :: d, s, alpha, beta, dphi, tau, turning
    logical :: small !! if all the corners are within 60 degrees of the first one
    integer :: n, i, j, k, l, narc

    n = size(rho)
    area = zero
    if (present(dadc))   dadc   = zero
    if (present(dadrho)) dadrho = zero
    if (n==0) return

    ! the intersection is empty if any two caps are disjoint
    do i = 1, n-1
        do j = i+1, n
            if (angle(c(:,i),c(:,j)) >= rho(i)+rho(j)) return
        end do
    end do

    ! remove each cap that contains another one
    ! (of two identical caps, the first one is kept)
    keep = .true.
    do i = 1, n
        do j = 1, n
            if (j==i) cycle
            d = angle(c(:,i),c(:,j))
            if (d <= rho(i)-rho(j)) then ! i contains j
                if (d <= rho(j)-rho(i) .and. i<j) cycle ! identical
                keep(i) = .false.
                exit
            end if
        end do
    end do

    if (count(keep)==1) then
        k = findloc(keep,.true.,1)
        area = fourpi * sin(rho(k)/two)**2 ! 2*pi*(1-cos(rho))
        if (present(dadrho)) dadrho(k) = twopi*sin(rho(k))
        return
    end if

    do k = 1, n
        if (.not. keep(k)) cycle
        i = minloc(abs(c(:,k)),1)
        e1(:,k) = zero
        e1(i,k) = one
        e1(:,k) = unit(cross(c(:,k),e1(:,k)))
        e2(:,k) = cross(c(:,k),e1(:,k))
    end do

    ! the boundary arcs
    narc = 0
    do k = 1, n
        if (.not. keep(k)) cycle
        l = 0
        do j = 1, n
            if (j==k .or. .not. keep(j)) cycle
            ! the two crossings of circles k and j. alpha is the angle at the center
            ! of k in the triangle with sides rho(k), rho(j), and d (the half-angle formula)
            d     = angle(c(:,k),c(:,j))
            s     = (rho(k) + rho(j) + d) / two
            alpha = two * atan2(sqrt(max(zero, sin((d+rho(j)-rho(k))/two)*sin((rho(k)+rho(j)-d)/two))), &
                                sqrt(max(zero, sin(s)*sin((rho(k)+d-rho(j))/two))))
            beta  = atan2(dot_product(c(:,j),e2(:,k)), dot_product(c(:,j),e1(:,k)))
            phi(l+1) = modulo(beta-alpha, twopi)
            phi(l+2) = modulo(beta+alpha, twopi)
            partner(l+1:l+2) = j
            l = l + 2
        end do
        call sort(phi(1:l), partner(1:l))
        do i = 1, l
            if (i<l) then
                dphi = phi(i+1) - phi(i)
                j = partner(i+1)
            else
                dphi = phi(1) + twopi - phi(l)
                j = partner(1)
            end if
            if (dphi <= zero) cycle
            if (inside_others(point(k, phi(i)+dphi/two), k)) then
                narc = narc + 1
                arc_k(narc)    = k
                arc_j(narc)    = j
                arc_phi(narc)  = phi(i)
                arc_dphi(narc) = dphi
            end if
        end do
    end do
    if (narc==0) return ! the caps overlap in pairs, but not all together

    ! each corner is the start of one arc
    p0 = point(arc_k(1), arc_phi(1))
    small = .true.
    do i = 2, narc
        if (dot_product(p0, point(arc_k(i), arc_phi(i))) < 0.5_wp) then
            small = .false.
            exit
        end if
    end do

    g = zero
    turning = zero
    do i = 1, narc
        k    = arc_k(i)
        j    = arc_j(i)
        dphi = arc_dphi(i)
        pa   = point(k, arc_phi(i))
        pb   = point(k, arc_phi(i)+dphi)
        if (small) then
            ! the segment, plus the triangle of the polygon
            tau  = tan(rho(k)/two)**2
            area = area + two*sin(rho(k)/two)**2*dphi - two*atan2(tau*sin(dphi), one + tau*cos(dphi)) + &
                          two*atan2(dot_product(p0,cross(pa-p0,pb-p0)), &
                                    one + dot_product(p0,pa) + dot_product(pa,pb) + dot_product(pb,p0))
        else
            ! Gauss-Bonnet: (1 - cos(rho))*dphi, and dphi plus the corner
            ! at the end of the arc (from circle k to circle j) in the turning
            area    = area + two*sin(rho(k)/two)**2*dphi
            turning = turning + dphi + corner(pb, k, j)
        end if
        if (present(dadrho)) dadrho(k) = dadrho(k) + sin(rho(k))*dphi
        g(:,k) = g(:,k) + (pb - pa)
    end do
    if (.not. small) area = area + (twopi - turning)
    area = max(zero, area)
    if (present(dadc)) then
        do k = 1, n
            if (keep(k)) dadc(:,k) = cross(g(:,k),c(:,k))
        end do
    end if

    contains

        pure real(wp) function corner(p, k, j)
            !! the angle the boundary turns at the point `p`, from circle `k` to circle `j`
            real(wp),dimension(3),intent(in) :: p
            integer,intent(in) :: k, j
            real(wp),dimension(3) :: tk, tj
            tk = cross(c(:,k),p) ! tangent directions
            tj = cross(c(:,j),p)
            corner = atan2(dot_product(p,cross(tk,tj)), dot_product(tk,tj))
        end function corner

        pure function point(k, phi) result(p)
            !! the point on circle `k` at angle `phi`
            integer,intent(in)    :: k
            real(wp),intent(in)   :: phi
            real(wp),dimension(3) :: p
            p = cos(rho(k))*c(:,k) + sin(rho(k))*(cos(phi)*e1(:,k) + sin(phi)*e2(:,k))
        end function point

        pure real(wp) function angle(a, b)
            !! angle between two vectors
            real(wp),dimension(3),intent(in) :: a, b
            angle = atan2(norm2(cross(a,b)), dot_product(a,b))
        end function angle

        pure logical function inside_others(p,k)
            !! true if the point `p` is inside all the caps except `k`
            real(wp),dimension(3),intent(in) :: p
            integer,intent(in) :: k
            integer :: j
            inside_others = .true.
            do j = 1, n
                if (j==k .or. .not. keep(j)) cycle
                if (angle(p,c(:,j)) > rho(j)) then
                    inside_others = .false.
                    return
                end if
            end do
        end function inside_others

        pure subroutine sort(x, ix)
            !! insertion sort of `x`, carrying `ix` along (the arrays are small)
            real(wp),dimension(:),intent(inout) :: x
            integer,dimension(:),intent(inout)  :: ix
            integer :: i, j, it
            real(wp) :: t
            do i = 2, size(x)
                t  = x(i)
                it = ix(i)
                j  = i - 1
                do while (j >= 1)
                    if (x(j) <= t) exit
                    x(j+1)  = x(j)
                    ix(j+1) = ix(j)
                    j = j - 1
                end do
                x(j+1)  = t
                ix(j+1) = it
            end do
        end subroutine sort

    end subroutine cap_intersection_area
!*****************************************************************************************

!*****************************************************************************************
!>
!  Another eclipse model, using circular area assumptions,
!  coded up based on the nixspace documentation.
!  The results are very similar to `solar_fraction_alt`.
!
!### References
!  * https://nyxspace.com/nyxspace/MathSpec/celestial/eclipse/#nomenclature

    subroutine solar_fraction_alt2(r_l, Rl, r_e, Re, percentsun, info)

    real(wp),dimension(3),intent(in) :: r_l !! vector from the spacecraft to the Sun
    real(wp),intent(in)              :: Rl  !! radius of the Sun
    real(wp),dimension(3),intent(in) :: r_e !! vector from the spacecraft to the planet
    real(wp),intent(in)              :: Re  !! radius of the planet
    real(wp),intent(out)             :: percentsun !! fraction of the Sun visible [0=total eclipse, 1=no eclipse]
    character(len=:),allocatable,intent(out),optional :: info !! info string

    real(wp) :: rlp, rep, dp, r_l_mag, r_e_mag, &
                d1, d2, dp2, rlp2, rep2, At, Astar

    ! this check isn't mentioned in the reference, but needed
    ! for sc -- sun -- body case
    if (dot_product(-r_e,unit(r_l-r_e)) > zero) then
        ! sunny side of body is always fully lit
        ! [the assumption here is the sun is always bigger than the body?]
        if (present(info)) info = 'full sun'
        percentsun = one
        return
    end if

    r_l_mag = norm2(r_l)
    r_e_mag = norm2(r_e)

    ! these checks also aren't in the writeup:
    if (Rl >= r_l_mag) then ! inside the Sun
        if (present(info)) info = 'inside Sun'
        percentsun = one; return
    else if (Re >= r_e_mag) then ! inside the planet
        if (present(info)) info = 'inside Planet'
        percentsun = zero; return
    end if

    rlp = asin(Rl/r_l_mag)
    rep = asin(Re/r_e_mag)
    dp  = safe_acos(dot_product(r_l,r_e)/(r_l_mag*r_e_mag))

    ! modified this check:
    !if (dp-rlp<rep) then  ! original
    if (rlp+rep<=dp) then  ! corrected
        if (present(info)) info = 'full sun'
        percentsun = one ! full sun
    else if (rep>=dp+rlp) then
        if (present(info)) info = 'umbra'
        percentsun = zero ! umbra
    else if (rlp-rep>=dp .or. dp>=rlp+rep) then ! antumbra
        if (present(info)) info = 'antumbra'
        percentsun = one - rep*rep/(rlp*rlp)
    else ! penumbra
        if (present(info)) info = 'penumbra'
        dp2   = dp*dp
        rlp2  = rlp*rlp
        rep2  = rep*rep
        d1    = (dp2 - rlp2 + rep2) / (two*dp)
        d2    = (dp2 + rlp2 - rep2) / (two*dp)
        At    = A(rep, rep2, d1) + A(rlp, rlp2, d2)
        Astar = pi*rlp2
        percentsun = (Astar - At) / Astar
    end if

    contains
        pure real(wp) function A(r,r2,d)
            real(wp),intent(in) :: r, r2, d
            A = r2*safe_acos(d/r) - d*sqrt(max(zero, r2 - d*d))
        end function A
    end subroutine solar_fraction_alt2
!*****************************************************************************************

!*****************************************************************************************
!>
!  `acos` with range checking, to protect for roundoff.

    pure real(wp) function safe_acos(x)

    real(wp),intent(in) :: x

    safe_acos = acos(min(one,max(-one,x)))

    end function safe_acos
!*****************************************************************************************

!*****************************************************************************************
!>
!  Unit tests for the listing module.

    subroutine lighting_module_test()

    real(wp) :: rs, rp
    real(wp),dimension(3) :: d_s, d_p, srp

    real(wp),parameter :: au = 149597870.7_wp !! astronomical unit [km]
    real(wp),parameter :: solar_irradiance = 1361.0_wp !! nominal total solar irradiance at 1 au [W/m^2]
                                                       !! (IAU 2015 Resolution B3)

    ! solar radiation pressure at 1 au should be irradiance/c, directed away from the sun:
    srp = solar_radiation_pressure(1.0_wp, 1.0_wp, [au,zero,zero], 1.0_wp)
    write(*,*) ''
    write(*,*) 'srp at 1 au [N/m^2]: ', srp
    if (abs(-srp(1)*c_light*km2m/solar_irradiance - one) > 1.0e-3_wp .or. any(srp(2:3)/=zero)) &
        error stop 'error in solar_radiation_pressure'

    rs = 1.0_wp ! sun radius
    rp = 1.0_wp ! planet radius

    ! sun -- body -- sc  -> 0.0
    d_s = [-100.0_wp, 0.0_wp, 0.0_wp]
    d_p = [-10.0_wp, 0.0_wp, 0.0_wp]
    call go()

    ! sc -- sun -- body  -> 1.0
    d_s = [10.0_wp, 0.0_wp, 0.0_wp]
    d_p = [100.0_wp, 0.0_wp, 0.0_wp]
    call go()

    ! sc -- body -- sun  -> 0.0
    d_s = [100.0_wp, 0.0_wp, 0.0_wp]
    d_p = [10.0_wp, 0.0_wp, 0.0_wp]
    call go()

    ! sc -- body -- sun  -> penumbra
    d_s = [100.0_wp, 0.0_wp, 0.0_wp]
    d_p = [10.0_wp, 1.0_wp, 0.0_wp]
    call go()

    ! body -- sc -- sun
    d_s = [-100.0_wp, 0.0_wp, 0.0_wp]
    d_p = [100.0_wp, 0.0_wp, 0.0_wp]
    call go()

    !....................................
    ! sc -- body -- sun  -> antumbra
    rs = 100.0_wp
    d_s = [20000.0_wp, 0.0_wp, 0.0_wp]
    d_p = [400.0_wp,  0.0_wp, 0.0_wp]
    call go()

    rs = 100.0_wp  ! umbra
    d_s = [20000.0_wp, 0.0_wp, 0.0_wp]
    d_p = [100.0_wp,  0.0_wp, 0.0_wp]
    call go()

    ! realistic sun/earth case:
    !  sun -- earth -- sc
    rs = 696000.0_wp
    rp = 6378.0_wp
    d_s = [-149597870.7_wp, 0.0_wp, 0.0_wp]
    d_p = [-6778.0_wp, 6400.0_wp, 0.0_wp]
    call go()

    ! ! an edge case, a very small sun very close to the body on x-axis,
    ! ! sc on y-axis very close to body    .. i don't think any properly handle this .. .double check...
    ! rs = 0.0001_wp ! sun radius
    ! rp = 10.0_wp ! planet radius
    ! d_p = [0.0001_wp, -rp-0.01_wp, 0.0_wp]
    ! d_s = d_p + [-rp-0.01_wp, 0.0_wp, 0.0_wp]
    ! call go()

    contains

        subroutine go()
            real(wp) :: phi1, phi2, phi3
            character(len=:),allocatable :: info1, info2, info3
            print*, '----------------------------------'
            write(*,*) ''
            call solar_fraction(     d_s, rs, d_p, rp, phi1, info1)
            call solar_fraction_alt( d_s, rs, d_p, rp, phi2, info2)
            call solar_fraction_alt2(d_s, rs, d_p, rp, phi3, info3)
            write(*,*) 'phi1 = ', phi1, info1
            write(*,*) 'phi2 = ', phi2, info2
            write(*,*) 'phi3 = ', phi3, info3
            write(*,*) 'diff 1= ', abs(phi1-phi2) ! spherical vs circular
            write(*,*) 'diff 2= ', abs(phi2-phi3) ! two circular models
            if (abs(phi1-phi2)>1.0e-4_wp) error stop 'WARNING: large difference between models'
            print*, ''
        end subroutine go
    end subroutine lighting_module_test
!*****************************************************************************************

!*****************************************************************************************
    end module lighting_module
!*****************************************************************************************