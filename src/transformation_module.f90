!*****************************************************************************************
!> author: Jacob Williams
!
!  Coordinate transformations.

    module transformation_module

    use numbers_module
    use kind_module
    use vector_module
    use ephemeris_module
    use iau_orientation_module
    use time_module
    use celestial_body_module
    use iso_fortran_env, only: error_unit

    implicit none

    private

    !frame center options for two_body_rotating_frame:
    integer,parameter,public :: center_at_primary_body   = 1
    integer,parameter,public :: center_at_secondary_body = 2
    integer,parameter,public :: center_at_barycenter     = 3

    !abstract frame classes:

    type,abstract,public :: reference_frame
        !! a reference frame defines an orientation at
        !! a specified frame center at a specified epoch.
        !! Usually, the center is the `primary_body` of the
        !! frame, but can be otherwise for a
        !! [[two_body_rotating_frame]].
        private
        type(celestial_body) :: primary_body = body_earth  !! the primary body of the frame
        real(wp) :: et = zero  !! epoch at which the frame is defined [sec]
    contains
        private
        procedure,pass(from),public :: transform        !! coordinate transformation routine
        procedure(c_cdot_func),deferred :: get_c_cdot   !! to get the rotating matrix for the frame orientation
    end type reference_frame

    type,abstract,extends(reference_frame),public :: inertial_frame_class
        !! a non-rotating frame (a frame where the orientation axes are time invariant)
    end type inertial_frame_class

    type,abstract,extends(reference_frame),public :: rotating_frame_class
        !! a rotating frame (a frame where the orientation axes vary with time)
    end type rotating_frame_class

    type,abstract,extends(rotating_frame_class),public :: iau_rotating_frame_class
        !! frame defined by the orientation of a celestial body using the IAU models.
    end type iau_rotating_frame_class

    !concrete rotating frames:

    type,extends(rotating_frame_class),public :: two_body_rotating_frame
        !! The two-body rotating frame is constructed from the states
        !! of two celestial bodies. The x-axis is from the primary to the
        !! secondary body, and the z-axis is along the angular momentum vector.
        !!
        !!@note The usual convention is used for the angular velocity of the
        !!      frame (`r x v / r**2`), which does not include the rotation of
        !!      the orbit plane.
        type(celestial_body) :: secondary_body = body_moon  !! the secondary body used to construct the frame
        integer :: center = center_at_barycenter  !! the frame center (can be primary_body,secondary_body, or barycenter)
        real(wp),dimension(6) :: rv12 = zero  !! [r,v] of secondary body w.r.t. primary body
        real(wp),dimension(3) :: a12 = zero   !! acceleration of secondary body w.r.t. primary body
                                              !! (only computed for the derivatives w.r.t. the frame epoch)
        logical :: inertial = .false. !! to make it a quasi-inertial frame (cdot is zero)
    contains
        procedure :: from_primary_to_center
        procedure :: get_c_cdot => get_c_cdot_two_body_rotating
    end type two_body_rotating_frame
    interface two_body_rotating_frame
        module procedure :: two_body_rotating_frame_constructor
    end interface two_body_rotating_frame

    type,extends(two_body_rotating_frame),public :: two_body_rotating_pulsating_frame
        !! This frame is an extension of the two-body rotating frame, where
        !! a scale factor is used to scale the position and velocity of the state
        !! based on the distance between the primary and secondary bodies.
        real(wp) :: scale = zero !! scale factor (must be set to a value > 0)
    contains
        procedure :: get_c_cdot => get_c_cdot_two_body_rotating_pulsating
    end type two_body_rotating_pulsating_frame
    interface two_body_rotating_pulsating_frame
        module procedure :: two_body_rotating_pulsating_frame_constructor
    end interface two_body_rotating_pulsating_frame

    !... note: could also have a two_body_rotating_pulsating_crtbp_frame
    !          which scales r,v,t based on the crtbp assumptions...

    !IAU rotating frames:
    type,extends(iau_rotating_frame_class),public :: iau_earth_rotating_frame
        !! IAU Earth frame
    contains
        procedure :: get_c_cdot => get_c_cdot_iau_earth
    end type iau_earth_rotating_frame
    interface iau_earth_rotating_frame
        module procedure :: iau_earth_rotating_frame_constructor
    end interface iau_earth_rotating_frame

    type,extends(iau_rotating_frame_class),public :: iau_moon_rotating_frame
        !! IAU Moon frame
    contains
        procedure :: get_c_cdot => get_c_cdot_iau_moon
    end type iau_moon_rotating_frame
    interface iau_moon_rotating_frame
        module procedure :: iau_moon_rotating_frame_constructor
    end interface iau_moon_rotating_frame

    !inertial frame definitions:

    type,extends(inertial_frame_class),public :: icrf_frame
        !! the fundamental inertial frame
        !! for the ephemeris (i.e., J2000).
    contains
        procedure :: get_c_cdot => get_c_cdot_icrf
    end type icrf_frame
    interface icrf_frame
        module procedure :: icrf_frame_constructor
    end interface icrf_frame

    type,extends(inertial_frame_class),public :: ecliptic_frame
        !! Mean ecliptic frame.
    contains
        procedure :: get_c_cdot => get_c_cdot_ecliptic
    end type ecliptic_frame
    interface ecliptic_frame
        module procedure :: ecliptic_frame_constructor
    end interface ecliptic_frame

    abstract interface
        subroutine c_cdot_func(me,eph,to_icrf,c,cdot,status_ok,c_et,cdot_et)
            import :: wp,reference_frame,ephemeris_class
            implicit none
            class(reference_frame),intent(inout)         :: me
            class(ephemeris_class),intent(inout)         :: eph     !! for ephemeris computations
                                                                    !! (assumed to have already
                                                                    !! been initialized)
            logical,intent(in)                           :: to_icrf !! if true, the matrices are for
                                                                    !! frame -> ICRF, otherwise ICRF -> frame
            real(wp),dimension(3,3),intent(out)          :: c       !! the rotation matrix
            real(wp),dimension(3,3),intent(out),optional :: cdot    !! the time derivative of `c`
                                                                    !! used for the velocity transformation
            logical,intent(out)                          :: status_ok
            real(wp),dimension(3,3),intent(out),optional :: c_et    !! derivative of `c` w.r.t.
                                                                    !! the frame epoch `me%et`
            real(wp),dimension(3,3),intent(out),optional :: cdot_et !! derivative of `cdot` w.r.t.
                                                                    !! the frame epoch `me%et`
        end subroutine c_cdot_func
    end interface

    !test routine:
    public :: transformation_module_test

    contains
!********************************************************************************

!********************************************************************************
!>
!  Constructor for a [[two_body_rotating_frame]]

    pure function two_body_rotating_frame_constructor(&
                primary_body,secondary_body,center,et,inertial) result(f)

    implicit none

    type(two_body_rotating_frame) :: f
    type(celestial_body),intent(in) :: primary_body   !! the primary body of
                                                      !! the frame
    type(celestial_body),intent(in) :: secondary_body !! the secondary body used
                                                      !! to construct the frame
    integer,intent(in)              :: center         !! the frame center (can
                                                      !! be `primary_body`,
                                                      !! `secondary_body`, or
                                                      !! `barycenter`)
    real(wp),intent(in)             :: et             !! epoch at which the
                                                      !! frame is defined [sec]
    logical,intent(in),optional     :: inertial       !! if true, it's a quasi-inertial frame
                                                      !! [default is false]

    f%primary_body   = primary_body
    f%secondary_body = secondary_body
    f%center         = center
    f%et             = et
    if (present(inertial)) f%inertial = inertial

    end function two_body_rotating_frame_constructor
!********************************************************************************

!********************************************************************************
!>
!  Constructor for a [[two_body_rotating_pulsating_frame]]

    pure function two_body_rotating_pulsating_frame_constructor(&
                primary_body,secondary_body,center,scale,et) result(f)

    implicit none

    type(two_body_rotating_pulsating_frame) :: f
    type(celestial_body),intent(in) :: primary_body   !! the primary body of
                                                      !! the frame
    type(celestial_body),intent(in) :: secondary_body !! the secondary body used
                                                      !! to construct the frame
    integer,intent(in)              :: center         !! the frame center (can
                                                      !! be `primary_body`,
                                                      !! `secondary_body`, or
                                                      !! `barycenter`)
    real(wp),intent(in)             :: scale          !! scale factor
    real(wp),intent(in)             :: et             !! epoch at which the
                                                      !! frame is defined [sec]

    f%primary_body   = primary_body
    f%secondary_body = secondary_body
    f%center         = center
    f%scale          = scale
    f%et             = et

    end function two_body_rotating_pulsating_frame_constructor
!********************************************************************************

!********************************************************************************
!>
!  Constructor for a [[iau_earth_rotating_frame]]

    pure function iau_earth_rotating_frame_constructor(b,et) result(f)

    implicit none

    type(iau_earth_rotating_frame)  :: f
    type(celestial_body),intent(in) :: b   !! the central body
    real(wp),intent(in)             :: et  !! epoch at which the
                                           !! frame is defined [sec]

    f%primary_body   = b
    f%et             = et

    end function iau_earth_rotating_frame_constructor
!********************************************************************************

!********************************************************************************
!>
!  Constructor for a [[iau_moon_rotating_frame]]

    pure function iau_moon_rotating_frame_constructor(b,et) result(f)

    implicit none

    type(iau_moon_rotating_frame)   :: f
    type(celestial_body),intent(in) :: b   !! the central body
    real(wp),intent(in)             :: et  !! epoch at which the
                                           !! frame is defined [sec]

    f%primary_body   = b
    f%et             = et

    end function iau_moon_rotating_frame_constructor
!********************************************************************************

!********************************************************************************
!>
!  Constructor for a [[icrf_frame]]
!
!@note the `et` doesn't matter for inertial frames

    pure function icrf_frame_constructor(b) result(f)

    implicit none

    type(icrf_frame)  :: f
    type(celestial_body),intent(in) :: b   !! the central body

    f%primary_body = b

    end function icrf_frame_constructor
!********************************************************************************

!********************************************************************************
!>
!  Constructor for a [[ecliptic_frame]]
!
!@note the `et` doesn't matter for inertial frames

    pure function ecliptic_frame_constructor(b) result(f)

    implicit none

    type(ecliptic_frame)  :: f
    type(celestial_body),intent(in) :: b   !! the central body

    f%primary_body = b

    end function ecliptic_frame_constructor
!********************************************************************************

!********************************************************************************
!>
!  Transform a Cartesian state from one reference frame to another at
!  a specified epoch. The `from` and `to` [[reference_frame]]s may each
!  be defined at a different epoch. The `et` ephemeris time is the time
!  the transformation is to be done, and accounts for the motion of the two
!  frame centers from `from%et` and `to%et` to `et`.
!
!### Partial derivatives
!
!  * `jac` is the Jacobian of `rv_out` w.r.t. `rv`:
!    \( \left[ \begin{array}{cc} \mathbf{C} & \mathbf{0} \\
!                                \dot{\mathbf{C}} & \mathbf{C} \end{array} \right] \)
!  * `jac_et` are the partial derivatives of `rv_out` w.r.t. the three epochs:
!     1. `et`, the time of the transformation (the motion of the two frame centers,
!        which requires their relative acceleration from the ephemeris `get_rva`),
!     2. `from%et`, the epoch of the `from` frame (the motion of its axes), and
!     3. `to%et`, the epoch of the `to` frame (the motion of its axes).
!
!    If both frames are defined at the time of the transformation, the total derivative
!    w.r.t. that time is `sum(jac_et,dim=2)`. For an inertial frame, its column is zero.
!
!    These are the derivatives of what is computed here, so they treat the ephemeris
!    velocity as the derivative of its position, and they include the rotation of the
!    orbit plane for the [[two_body_rotating_frame]] axes (which is not included
!    in its angular velocity; see the note there).

    subroutine transform(from,rv,to,et,eph,rv_out,status_ok,jac,jac_et)

    implicit none

    class(reference_frame),intent(inout) :: from
    real(wp),dimension(6),intent(in)     :: rv      !! state in the `from` frame [km, km/s]
    class(reference_frame),intent(inout) :: to
    real(wp),intent(in)                  :: et      !! the time of the transformation [sec]
    class(ephemeris_class),intent(inout) :: eph     !! for ephemeris computations (assumed to have already been initialized)
    real(wp),dimension(6),intent(out)    :: rv_out  !! state in the `to` frame [km, km/s]
    logical,intent(out)                  :: status_ok
    real(wp),dimension(6,6),intent(out),optional :: jac     !! partial derivative of `rv_out` w.r.t. `rv`
    real(wp),dimension(6,3),intent(out),optional :: jac_et  !! partial derivatives of `rv_out` w.r.t.
                                                            !! `et`, `from%et`, and `to%et` (the columns)
                                                            !! [km/s, km/s^2]

    ! local variables
    real(wp), dimension(3,3) :: c, cdot
    real(wp), dimension(3,3) :: rot1, rotd1
    real(wp), dimension(3,3) :: rot2, rotd2
    real(wp), dimension(3,3) :: rot1_et, rotd1_et !! derivatives of `rot1` and `rotd1` w.r.t. `from%et`
    real(wp), dimension(3,3) :: rot2_et, rotd2_et !! derivatives of `rot2` and `rotd2` w.r.t. `to%et`
    real(wp), dimension(3)   :: rc21_out, vc21_out
    real(wp), dimension(3)   :: rc21_icrf, vc21_icrf
    real(wp), dimension(3)   :: ac21_icrf !! acceleration of the `from` frame center w.r.t. the `to` frame center
    real(wp), dimension(3)   :: r1, v1    !! state w.r.t. the `to` frame center, in the inertial frame
    logical :: need_et !! if the epoch partials are needed

    need_et = present(jac_et)
    if (present(jac))    jac    = zero
    if (present(jac_et)) jac_et = zero

    ! rotation matrix: input -> inertial
    if (need_et) then
        call from%get_c_cdot(eph=eph,to_icrf=.true.,c=rot1,cdot=rotd1,status_ok=status_ok,&
                             c_et=rot1_et,cdot_et=rotd1_et)
    else
        call from%get_c_cdot(eph=eph,to_icrf=.true.,c=rot1,cdot=rotd1,status_ok=status_ok)
    end if
    if (.not. status_ok) then
        write(error_unit,'(A)') 'Error in transform: '//&
                        'Could not compute rotation matrix from FROM frame to inertial.'
        rv_out = zero
        return
    end if
    ! rotation matrix: inertial -> output
    if (need_et) then
        call to%get_c_cdot(eph=eph,to_icrf=.false.,c=rot2,cdot=rotd2,status_ok=status_ok,&
                           c_et=rot2_et,cdot_et=rotd2_et)
    else
        call to%get_c_cdot(eph=eph,to_icrf=.false.,c=rot2,cdot=rotd2,status_ok=status_ok)
    end if
    if (.not. status_ok) then
        write(error_unit,'(A)') 'Error in transform: '//&
                        'Could not compute rotation matrix from inertial to TO frame.'
        rv_out = zero
        return
    end if

    ! rotation matrix: input -> output
    c    = matmul(rot2, rot1)
    cdot = matmul(rotd2, rot1) + matmul(rot2, rotd1)

    ! get the state of the `from` frame center w.r.t. the `to` frame center,
    ! at the transformation time:
    if (need_et) then
        call rvcto_rvcfrom_icrf(from, to, eph, et, &
                    rc21_icrf, vc21_icrf, status_ok, ac21_icrf)
    else
        call rvcto_rvcfrom_icrf(from, to, eph, et, &
                    rc21_icrf, vc21_icrf, status_ok)
    end if

    if (status_ok) then

        ! to->from frame center state: inertial -> output frame
        rc21_out = matmul(rot2, rc21_icrf)
        vc21_out = matmul(rotd2, rc21_icrf) + matmul(rot2, vc21_icrf)

        ! rotation + translation:
        rv_out(1:3) = matmul(c, rv(1:3)) + rc21_out
        rv_out(4:6) = matmul(c, rv(4:6)) + matmul(cdot,rv(1:3)) + vc21_out

        if (present(jac)) then
            jac(1:3,1:3) = c
            jac(4:6,1:3) = cdot
            jac(4:6,4:6) = c
        end if

        if (need_et) then
            ! the time of the transformation (the motion of the frame centers):
            jac_et(1:3,1) = matmul(rot2, vc21_icrf)
            jac_et(4:6,1) = matmul(rotd2, vc21_icrf) + matmul(rot2, ac21_icrf)
            ! the epoch of the `from` frame:
            jac_et(1:3,2) = matmul(rot2, matmul(rot1_et, rv(1:3)))
            jac_et(4:6,2) = matmul(rot2, matmul(rot1_et, rv(4:6))) + &
                            matmul(matmul(rotd2, rot1_et) + matmul(rot2, rotd1_et), rv(1:3))
            ! the epoch of the `to` frame:
            r1 = matmul(rot1, rv(1:3)) + rc21_icrf
            v1 = matmul(rot1, rv(4:6)) + matmul(rotd1, rv(1:3)) + vc21_icrf
            jac_et(1:3,3) = matmul(rot2_et, r1)
            jac_et(4:6,3) = matmul(rotd2_et, r1) + matmul(rot2_et, v1)
        end if

    else !error
        rv_out = zero
    end if

    end subroutine transform
!********************************************************************************

!********************************************************************************
    subroutine rvcto_rvcfrom_icrf(from, to, eph, et, rc21, vc21, status_ok, ac21)

    !! Returns the state of the `from` frame center w.r.t. the `to` frame center,
    !! at the specified ephemeris time `et`.

    implicit none

    class(reference_frame),intent(in)    :: from
    class(reference_frame),intent(in)    :: to
    class(ephemeris_class),intent(inout) :: eph       !! for ephemeris computations (assumed to have already been initialized)
    real(wp),intent(in)                  :: et        !! ephemeris time [sec]
    real(wp),dimension(3),intent(out)    :: rc21      !! position of `from` frame center w.r.t. `to` frame center
    real(wp),dimension(3),intent(out)    :: vc21      !! velocity of `from` frame center w.r.t. `to` frame center
    logical,intent(out)                  :: status_ok !! true if there were no errors
    real(wp),dimension(3),intent(out),optional :: ac21 !! acceleration of `from` frame center w.r.t.
                                                       !! `to` frame center

    ! local variables
    real(wp),dimension(6) :: rvc1  !! inertial state of `from` frame center w.r.t. `from` primary body
    real(wp),dimension(6) :: rvc2  !! inertial state of `to`   frame center w.r.t. `to`   primary body
    real(wp),dimension(6) :: rvb21 !! inertial state of `from` primary body w.r.t. `to`   primary body
    real(wp),dimension(6) :: rvc21 !! inertial state of `from` frame center w.r.t. `to`   frame center
    real(wp),dimension(9) :: rvab21 !! `rvb21` and its acceleration
    real(wp),dimension(3) :: ac1   !! acceleration of `from` frame center w.r.t. `from` primary body
    real(wp),dimension(3) :: ac2   !! acceleration of `to`   frame center w.r.t. `to`   primary body

    if (present(ac21)) ac21 = zero
    ac1 = zero
    ac2 = zero

    ! get TO primary body -> FROM primary body state [inertial]
    if (present(ac21)) then
        call eph%get_rva(et,from%primary_body,to%primary_body,rvab21,status_ok)
        rvb21 = rvab21(1:6)
    else
        call eph%get_rv(et,from%primary_body,to%primary_body,rvb21,status_ok)
    end if
    if (status_ok) then

        ! currently, only the two-body rotating frames may be
        ! centered somewhere other than the primary body.
        select type (from)
        class is (two_body_rotating_frame)
            if (present(ac21)) then
                call from%from_primary_to_center(eph,et,rvc1,status_ok,ac1)
            else
                call from%from_primary_to_center(eph,et,rvc1,status_ok)
            end if
        class default
            rvc1 = zero
        end select

        if (status_ok) then

            select type (to)
            class is (two_body_rotating_frame)
                if (present(ac21)) then
                    call to%from_primary_to_center(eph,et,rvc2,status_ok,ac2)
                else
                    call to%from_primary_to_center(eph,et,rvc2,status_ok)
                end if
            class default
                rvc2 = zero
            end select

            if (status_ok) then
                rvc21 = rvb21 + rvc1 - rvc2
                rc21  = rvc21(1:3)
                vc21  = rvc21(4:6)
                if (present(ac21)) ac21 = rvab21(7:9) + ac1 - ac2
                return
            else
                write(error_unit,'(A)') 'Error in rvcto_rvcfrom_icrf: '//&
                                         'Could not compute center of TO frame.'
            end if

        else
            write(error_unit,'(A)') 'Error in rvcto_rvcfrom_icrf: '//&
                                     'Could not compute center of FROM frame.'
        end if

    else !error
        write(error_unit,'(A)') 'Error in rvcto_rvcfrom_icrf: '//&
                                 'Could not compute translation.'
    end if

    ! we end up here if there was an error:
    rc21 = zero
    vc21 = zero
    if (present(ac21)) ac21 = zero

    end subroutine rvcto_rvcfrom_icrf
!********************************************************************************

!********************************************************************************
    subroutine from_primary_to_center(me,eph,et,rc,status_ok,ac)

    !! returns the state of the frame center w.r.t. the frame primary body.

    implicit none

    class(two_body_rotating_frame),intent(in) :: me
    class(ephemeris_class),intent(inout)      :: eph        !! for ephemeris computations (assumed to have already been initialized)
    real(wp),intent(in)                       :: et         !! ephemeris time [sec]
    real(wp),dimension(6),intent(out)         :: rc         !! state of frame center w.r.t. primary body [inertial]
    logical,intent(out)                       :: status_ok  !! true if no errors.
    real(wp),dimension(3),intent(out),optional :: ac        !! acceleration of frame center w.r.t.
                                                            !! primary body [inertial]

    real(wp) :: mu1 !! gravitational parameter of primary body
    real(wp) :: mu2 !! gravitational parameter of secondary body
    real(wp),dimension(9) :: rva !! state and acceleration of secondary body w.r.t. primary body

    if (present(ac)) ac = zero

    if (me%center == center_at_primary_body) then
        rc = zero
        status_ok = .true.
    else

        ! primary body -> secondary body state [inertial]:
        if (present(ac)) then
            call eph%get_rva(et,me%secondary_body,me%primary_body,rva,status_ok)
            rc = rva(1:6)
            ac = rva(7:9)
        else
            call eph%get_rv(et,me%secondary_body,me%primary_body,rc,status_ok)
        end if
        if (status_ok) then
            if (me%center == center_at_barycenter) then
                mu1 = me%primary_body%mu
                mu2 = me%secondary_body%mu
                rc = rc * ( mu2/(mu1 + mu2) )
                if (present(ac)) ac = ac * ( mu2/(mu1 + mu2) )
            elseif (me%center == center_at_secondary_body) then
                !frame center is secondary body (rc already computed)
            else
                error stop 'invalid rotating frame center selection.'
            end if
        else
            write(error_unit,'(A)') 'Error in from_primary_to_center: '//&
                                    'Could not compute primary to secondary body state.'
        end if
    end if

    end subroutine from_primary_to_center
!********************************************************************************

!********************************************************************************
    subroutine get_c_cdot_two_body_rotating(me,eph,to_icrf,c,cdot,status_ok,c_et,cdot_et)

    !! rotation matrix for ROTATING <-> ICRF
    !!
    !! The derivative of `c` w.r.t. the frame epoch (`c_et`) is the full derivative,
    !! including the rotation of the orbit plane, so it requires the acceleration
    !! of the secondary body w.r.t. the primary body (from the ephemeris `get_rva`).
    !! `cdot` uses the usual angular velocity (`r x v / r**2`), which does not include it.

    implicit none

    class(two_body_rotating_frame),intent(inout) :: me
    class(ephemeris_class),intent(inout)         :: eph     !! for ephemeris computations (assumed to have already been initialized)
    logical,intent(in)                           :: to_icrf
    real(wp),dimension(3,3),intent(out)          :: c
    real(wp),dimension(3,3),intent(out),optional :: cdot
    logical,intent(out)                          :: status_ok
    real(wp),dimension(3,3),intent(out),optional :: c_et    !! derivative of `c` w.r.t. `me%et`
    real(wp),dimension(3,3),intent(out),optional :: cdot_et !! derivative of `cdot` w.r.t. `me%et`

    real(wp),dimension(3) :: r         !! position of secondary body w.r.t. primary body [inertial frame]
    real(wp),dimension(3) :: v         !! velocity of secondary body w.r.t. primary body [inertial frame]
    real(wp),dimension(3) :: a         !! acceleration of secondary body w.r.t. primary body [inertial frame]
    real(wp),dimension(3) :: h         !! angular momentum vector
    real(wp),dimension(3) :: hdot      !! time derivative of `h`
    real(wp),dimension(3) :: w         !! angular velocity of frame
    real(wp),dimension(3) :: wdot      !! time derivative of `w`
    logical               :: need_et   !! if we need to compute the derivatives w.r.t. the epoch
    real(wp),dimension(3) :: rhat      !! `r` unit vector
    real(wp),dimension(3) :: hhat      !! `h` unit vector
    real(wp),dimension(3) :: rhatdot   !! time derivative of `rhat`
    real(wp),dimension(3) :: hhatdot   !! time derivative of `hhat`
    real(wp),dimension(9) :: rva       !! state and acceleration of secondary body w.r.t. primary body
    real(wp),dimension(3,3) :: cd      !! `cdot`
    real(wp),dimension(3,3) :: ce      !! `c_et`
    real(wp),dimension(3,3) :: cde     !! `cdot_et`
    real(wp) :: r2                     !! `r` magnitude squared

    need_et = present(c_et) .or. present(cdot_et)

    ! get position & velocity of secondary body w.r.t. primary body, in the inertial frame
    if (need_et) then
        call eph%get_rva(me%et,me%secondary_body,me%primary_body,rva,status_ok)
        me%rv12 = rva(1:6)
        me%a12  = rva(7:9)
    else
        call eph%get_rv(me%et,me%secondary_body,me%primary_body,me%rv12,status_ok)
    end if

    if (status_ok) then

        r      = me%rv12(1:3)
        v      = me%rv12(4:6)
        h      = cross(r,v)
        rhat   = unit(r)
        hhat   = unit(h)
        c(1,:) = rhat
        c(3,:) = hhat
        c(2,:) = cross(hhat,rhat)
        r2     = dot_product(r,r)
        w      = h / r2                     ! see: https://en.wikipedia.org/wiki/Angular_velocity

        if (me%inertial) then
            ! quasi inertial frame
            cd = zero
        else
            cd = -matmul(c,cross_matrix(w)) ! see: http://arxiv.org/pdf/1311.6010.pdf
        end if

        if (need_et) then
            a       = me%a12
            hdot    = cross(r,a)
            rhatdot = (v - rhat*dot_product(rhat,v)) / sqrt(r2)
            hhatdot = (hdot - hhat*dot_product(hhat,hdot)) / norm2(h)
            ce(1,:) = rhatdot
            ce(2,:) = cross(hhatdot,rhat) + cross(hhat,rhatdot)
            ce(3,:) = hhatdot
            if (me%inertial) then
                cde = zero
            else
                wdot = hdot/r2 - two*dot_product(r,v)*h/r2**2
                cde  = -matmul(ce,cross_matrix(w)) - matmul(c,cross_matrix(wdot))
            end if
        end if

        if (to_icrf) then
            c = transpose(c)
            cd = transpose(cd)
            if (need_et) then
                ce  = transpose(ce)
                cde = transpose(cde)
            end if
        end if

        if (present(cdot))    cdot    = cd
        if (present(c_et))    c_et    = ce
        if (present(cdot_et)) cdot_et = cde

    else
        write(error_unit,'(A)') 'Error in get_c_cdot_two_body_rotating: '//&
                                'Could not compute rotation matrix.'
        c = zero
        if (present(cdot))    cdot    = zero
        if (present(c_et))    c_et    = zero
        if (present(cdot_et)) cdot_et = zero
    end if

    end subroutine get_c_cdot_two_body_rotating
!********************************************************************************

!********************************************************************************
    subroutine get_c_cdot_two_body_rotating_pulsating(me,eph,to_icrf,c,cdot,status_ok,c_et,cdot_et)

    !! rotation matrix for ROTATING_PULSATING <-> ICRF

    implicit none

    class(two_body_rotating_pulsating_frame),intent(inout) :: me
    class(ephemeris_class),intent(inout)                   :: eph     !! for ephemeris computations (assumed to have already been initialized)
    logical,intent(in)                                     :: to_icrf
    real(wp),dimension(3,3),intent(out)                    :: c
    real(wp),dimension(3,3),intent(out),optional           :: cdot
    logical,intent(out)                                    :: status_ok
    real(wp),dimension(3,3),intent(out),optional           :: c_et    !! derivative of `c` w.r.t. `me%et`
    real(wp),dimension(3,3),intent(out),optional           :: cdot_et !! derivative of `cdot` w.r.t. `me%et`

    ! local variables
    real(wp),dimension(3,3) :: cr, crdot  !! the rotating frame matrices
    real(wp),dimension(3,3) :: cr_et, crdot_et !! their derivatives w.r.t. the frame epoch
    real(wp),dimension(3) :: r12,v12,a12
    real(wp) :: r12mag  !! distance between the bodies
    real(wp) :: factor  !! the scale factor for the matrices
    real(wp) :: sgn     !! +1 for to ICRF, -1 for from ICRF
    real(wp) :: q       !! `dot(r,v)/r**2` (the time derivative of `factor` is `sgn*q*factor`)
    real(wp) :: qdot    !! time derivative of `q`
    logical :: need_cdot, need_et

    need_cdot = present(cdot)
    need_et   = present(c_et) .or. present(cdot_et)

    if (me%scale <= zero) then
        write(error_unit,'(A)') 'Error in get_c_cdot_two_body_rotating_pulsating: '//&
                                'scale factor must be > 0.'
        c = zero
        if (need_cdot) cdot = zero
        if (present(c_et))    c_et    = zero
        if (present(cdot_et)) cdot_et = zero
        status_ok = .false.
        return
    end if

    ! rotating frame transformation matrices:
    if (need_et) then
        call me%two_body_rotating_frame%get_c_cdot(eph,to_icrf,cr,crdot,status_ok=status_ok,&
                                                   c_et=cr_et,cdot_et=crdot_et)
    else if (need_cdot) then
        call me%two_body_rotating_frame%get_c_cdot(eph,to_icrf,cr,crdot,status_ok=status_ok)
    else
        call me%two_body_rotating_frame%get_c_cdot(eph,to_icrf,cr,status_ok=status_ok)
    end if

    if (status_ok) then

        r12    = me%rv12(1:3) ! was computed in get_c_cdot_two_body_rotating
        v12    = me%rv12(4:6)
        r12mag = norm2(r12)
        q      = dot_product(v12,r12)/(r12mag**2)

        if (to_icrf) then
            factor = r12mag/me%scale
            sgn    = one
        else
            factor = me%scale/r12mag
            sgn    = -one
        end if

        c = factor*cr
        if (need_cdot) cdot = factor*(sgn*q*cr+crdot)

        if (need_et) then
            a12  = me%a12
            qdot = (dot_product(v12,v12) + dot_product(r12,a12))/(r12mag**2) - two*q**2
            if (present(c_et)) c_et = factor*(sgn*q*cr + cr_et)
            if (present(cdot_et)) cdot_et = factor*( sgn*q*(sgn*q*cr + crdot) + &
                                                     sgn*qdot*cr + sgn*q*cr_et + crdot_et )
        end if

    else  !error
        write(error_unit,'(A)') 'Error in get_c_cdot_two_body_rotating_pulsating: '//&
                                'Could not compute rotation matrix.'
        c = zero
        if (need_cdot) cdot = zero
        if (present(c_et))    c_et    = zero
        if (present(cdot_et)) cdot_et = zero
    end if

    end subroutine get_c_cdot_two_body_rotating_pulsating
!********************************************************************************

!********************************************************************************
    subroutine get_c_cdot_icrf(me,eph,to_icrf,c,cdot,status_ok,c_et,cdot_et)

    !! rotation matrix for ICRF <-> ICRF

    implicit none

    class(icrf_frame),intent(inout)              :: me
    class(ephemeris_class),intent(inout)         :: eph     !! for ephemeris computations (assumed to have already been initialized)
    logical,intent(in)                           :: to_icrf
    real(wp),dimension(3,3),intent(out)          :: c
    real(wp),dimension(3,3),intent(out),optional :: cdot
    logical,intent(out)                          :: status_ok
    real(wp),dimension(3,3),intent(out),optional :: c_et
    real(wp),dimension(3,3),intent(out),optional :: cdot_et

    c = identity_3x3
    if (present(cdot))    cdot    = zero
    if (present(c_et))    c_et    = zero
    if (present(cdot_et)) cdot_et = zero
    status_ok = .true.

    end subroutine get_c_cdot_icrf
!********************************************************************************

!********************************************************************************
    subroutine get_c_cdot_ecliptic(me,eph,to_icrf,c,cdot,status_ok,c_et,cdot_et)

    !! rotation matrix for ICRF <-> Mean Ecliptic

    use obliquity_module

    implicit none

    class(ecliptic_frame),intent(inout)          :: me
    class(ephemeris_class),intent(inout)         :: eph
    logical,intent(in)                           :: to_icrf
    real(wp),dimension(3,3),intent(out)          :: c
    real(wp),dimension(3,3),intent(out),optional :: cdot
    logical,intent(out)                          :: status_ok
    real(wp),dimension(3,3),intent(out),optional :: c_et
    real(wp),dimension(3,3),intent(out),optional :: cdot_et

    if (to_icrf) then
        c = mean_ecliptic_to_equatorial_rotmat()
    else
        c = equatorial_to_mean_ecliptic_rotmat()
    end if

    if (present(cdot))    cdot    = zero
    if (present(c_et))    c_et    = zero
    if (present(cdot_et)) cdot_et = zero
    status_ok = .true.

    end subroutine get_c_cdot_ecliptic
!********************************************************************************

!********************************************************************************
    subroutine get_c_cdot_iau_earth(me,eph,to_icrf,c,cdot,status_ok,c_et,cdot_et)

    !! rotation matrix for IAU_EARTH <-> ICRF

    implicit none

    class(iau_earth_rotating_frame),intent(inout) :: me
    class(ephemeris_class),intent(inout)          :: eph     !! for ephemeris computations (assumed to have already been initialized)
    logical,intent(in)                            :: to_icrf
    real(wp),dimension(3,3),intent(out)           :: c
    real(wp),dimension(3,3),intent(out),optional  :: cdot
    logical,intent(out)                           :: status_ok
    real(wp),dimension(3,3),intent(out),optional  :: c_et
    real(wp),dimension(3,3),intent(out),optional  :: cdot_et

    c = icrf_to_iau_earth(me%et)
    if (present(cdot))    cdot    = icrf_to_iau_earth_dot(me%et)
    if (present(c_et))    c_et    = icrf_to_iau_earth_dot(me%et)
    if (present(cdot_et)) cdot_et = icrf_to_iau_earth_ddot(me%et)

    if (to_icrf) then
        c = transpose(c)
        if (present(cdot))    cdot    = transpose(cdot)
        if (present(c_et))    c_et    = transpose(c_et)
        if (present(cdot_et)) cdot_et = transpose(cdot_et)
    end if

    status_ok = .true.

    end subroutine get_c_cdot_iau_earth
!********************************************************************************

!********************************************************************************
    subroutine get_c_cdot_iau_moon(me,eph,to_icrf,c,cdot,status_ok,c_et,cdot_et)

    !! rotation matrix for IAU_MOON <-> ICRF

    implicit none

    class(iau_moon_rotating_frame),intent(inout) :: me
    class(ephemeris_class),intent(inout)         :: eph     !! for ephemeris computations (assumed to have already been initialized)
    logical,intent(in)                           :: to_icrf
    real(wp),dimension(3,3),intent(out)          :: c
    real(wp),dimension(3,3),intent(out),optional :: cdot
    logical,intent(out)                          :: status_ok
    real(wp),dimension(3,3),intent(out),optional :: c_et
    real(wp),dimension(3,3),intent(out),optional :: cdot_et

    c = icrf_to_iau_moon(me%et)
    if (present(cdot))    cdot    = icrf_to_iau_moon_dot(me%et)
    if (present(c_et))    c_et    = icrf_to_iau_moon_dot(me%et)
    if (present(cdot_et)) cdot_et = icrf_to_iau_moon_ddot(me%et)

    if (to_icrf) then
        c = transpose(c)
        if (present(cdot))    cdot    = transpose(cdot)
        if (present(c_et))    c_et    = transpose(c_et)
        if (present(cdot_et)) cdot_et = transpose(cdot_et)
    end if

    status_ok = .true.

    end subroutine get_c_cdot_iau_moon
!********************************************************************************

!********************************************************************************
!>
!  Transformation units test

    subroutine transformation_module_test()

    use jpl_ephemeris_module, only: jpl_ephemeris

    implicit none

    real(wp),dimension(6),parameter :: initial_state = [10000.0_wp,&
                                                        0.0_wp,&
                                                        0.0_wp,&
                                                        1.0_wp,&
                                                        2.0_wp,&
                                                        3.0_wp] !! km, km/s
    real(wp),parameter :: et = zero           !! ephemeris time [sec]
    real(wp),parameter :: scale = 384400.0_wp !! scale factor [km]
    character(len=*),parameter :: ephemeris_file_421 = './eph/JPLEPH.421' !! JPL DE421 ephemeris file

    type(icrf_frame) :: from
    type(two_body_rotating_pulsating_frame) :: to
    type(jpl_ephemeris) :: eph421
    logical :: status_ok
    real(wp),dimension(6) :: rv_out
    type(ecliptic_frame) :: ecliptic_f
    real(wp),dimension(3,3) :: c
    integer :: i !! counter
    type(icrf_frame) :: earth_icrf
    type(two_body_rotating_frame) :: rot
    type(two_body_rotating_pulsating_frame) :: pulsating
    type(iau_earth_rotating_frame) :: iau_earth
    type(iau_moon_rotating_frame) :: iau_moon
    real(wp),dimension(6) :: rv_moon !! state of the moon w.r.t. the earth [icrf]
    real(wp),dimension(6) :: rv_center
    real(wp) :: t, rmag
    integer :: icenter !! frame center counter

    real(wp),parameter :: mu_ratio = body_moon%mu / (body_earth%mu + body_moon%mu)

    !> ecliptic to j2000 rotation matrix from SPICE
    real(wp),dimension(3,3),parameter :: spice_ecliptic = transpose(reshape([ &
        1.0_wp, 0.0_wp, 0.0_wp, &
        0.0_wp, 9.1748206206918181E-01_wp, -3.9777715593191371E-01_wp, &
        0.0_wp, 3.9777715593191371E-01_wp, 9.1748206206918181E-01_wp], [3,3]))

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' transformation_module_test'
    write(*,*) '---------------'
    write(*,*) ''

    !open the ephemeris:
    call eph421%initialize(filename=ephemeris_file_421,status_ok=status_ok)
    if (.not. status_ok) error stop 'Error initializing DE421 ephemeris.'

    !initialize frames:
    !  [NOTE: need to make constructors for the frames]
    ! note: default is Earth-Moon-barycenter:
    from = icrf_frame(et=et)
    to   = two_body_rotating_pulsating_frame(et=et,scale=scale)

    call from%transform(initial_state,to,et,eph421,rv_out,status_ok)
    if (.not. status_ok) error stop 'Error in state transformation.'

    !results:
    write(*,*) ''
    write(*,'(A/,*(E30.16/))') 'initial state (J2000-Earth):', initial_state
    write(*,'(A/,*(E30.16/))') 'final state (Earth-Moon rotating, centered at barycenter, scale=384400):', rv_out
    write(*,*) ''

    ! ecliptic frame:
    ecliptic_f = ecliptic_frame(b=body_earth)
    call ecliptic_f%get_c_cdot(eph421,to_icrf=.true.,c=c,status_ok=status_ok)
    write(*,*) ''
    write(*,*) 'ecliptic to j2000:'
    do i=1,3
        write(*,*) c(i,:)
    end do

    if (.not. all(abs(c-spice_ecliptic) <= 1.0e-12_wp)) &
        error stop 'transformation_module_test failed: ecliptic frame'

    earth_icrf = icrf_frame(b=body_earth)

    do i = 0, 10

        t = i * 1.0e7_wp
        call eph421%get_rv(t,body_moon,body_earth,rv_moon,status_ok)
        if (.not. status_ok) error stop 'Error getting the state of the Moon.'
        rmag = norm2(rv_moon(1:3))

        do icenter = center_at_primary_body, center_at_barycenter

            rot       = two_body_rotating_frame(body_earth,body_moon,icenter,t)
            pulsating = two_body_rotating_pulsating_frame(body_earth,body_moon,icenter,scale,t)

            status_ok = .false.
            call rot%from_primary_to_center(eph421,t,rv_center,status_ok)
            if (.not. status_ok) error stop 'transformation_module_test failed: from_primary_to_center'

            call check_round_trip('two_body_rotating_frame', rot)
            call check_round_trip('two_body_rotating_pulsating_frame', pulsating)

            if (icenter==center_at_primary_body) then
                ! the moon is on the x-axis, and only moves along it:
                call check('moon in rotating frame', rot, rv_moon, &
                           [rmag,zero,zero,dot_product(rv_moon(1:3),rv_moon(4:6))/rmag,zero,zero])
                ! the moon is fixed:
                call check('moon in pulsating frame', pulsating, rv_moon, &
                           [scale,zero,zero,zero,zero,zero])
            else if (icenter==center_at_secondary_body) then
                call check('moon in moon-centered pulsating frame', pulsating, rv_moon, &
                           [zero,zero,zero,zero,zero,zero])
            else
                ! both bodies are fixed:
                call check('moon in barycentric pulsating frame', pulsating, rv_moon, &
                           [scale*(one-mu_ratio),zero,zero,zero,zero,zero])
                call check('earth in barycentric pulsating frame', pulsating, &
                           [zero,zero,zero,zero,zero,zero], &
                           [-scale*mu_ratio,zero,zero,zero,zero,zero])
            end if

        end do

        iau_earth = iau_earth_rotating_frame(body_earth,t)
        iau_moon  = iau_moon_rotating_frame(body_moon,t)
        call check_round_trip('iau_earth_rotating_frame', iau_earth)
        call check_round_trip('iau_moon_rotating_frame', iau_moon)

        ! inertial speed of a fixed point on the earth's equator:
        call iau_earth%transform([6378.137_wp,zero,zero,zero,zero,zero],earth_icrf,t,eph421,rv_out,status_ok)
        if (.not. status_ok .or. .not. abs(norm2(rv_out(4:6))-0.4651_wp) <= 1.0e-4_wp) &
            error stop 'transformation_module_test failed: iau_earth speed'

        ! the same side of the moon always faces the earth, so in the moon-fixed frame, the
        ! earth is always near the x-axis, and is moving slowly (only due to the librations):
        call earth_icrf%transform([zero,zero,zero,zero,zero,zero],iau_moon,t,eph421,rv_out,status_ok)
        if (.not. status_ok .or. .not. rv_out(1)/norm2(rv_out(1:3)) >= 0.98_wp .or. &
            .not. norm2(rv_out(4:6)) <= 0.25_wp) &
            error stop 'transformation_module_test failed: earth in iau_moon frame'

    end do

    ! the scale factor is required:
    write(*,*) ''
    write(*,*) 'this should print an error message:'
    pulsating = two_body_rotating_pulsating_frame(body_earth,body_moon,center_at_barycenter,zero,et)
    call earth_icrf%transform(initial_state,pulsating,et,eph421,rv_out,status_ok)
    if (status_ok) error stop 'transformation_module_test failed: scale factor was not checked'

    !close the ephemeris:
    call eph421%close()

    contains

        subroutine check(name, frame, rv, expected)
            !! transform from the earth-centered icrf frame, and stop if the result is not as expected.
            character(len=*),intent(in) :: name
            class(reference_frame),intent(inout) :: frame !! frame to transform to
            real(wp),dimension(6),intent(in) :: rv !! state in the earth-centered icrf frame
            real(wp),dimension(6),intent(in) :: expected !! expected state in `frame`
            real(wp),dimension(6) :: rv2
            logical :: ok
            call earth_icrf%transform(rv,frame,t,eph421,rv2,ok)
            if (.not. ok) error stop 'transformation_module_test failed: '//name
            call compare(name,rv2,expected)
        end subroutine check

        subroutine check_round_trip(name, frame)
            !! transform from the earth-centered icrf frame and back
            character(len=*),intent(in) :: name
            class(reference_frame),intent(inout) :: frame
            real(wp),dimension(6) :: rv2,rv3
            logical :: ok
            call earth_icrf%transform(initial_state,frame,t,eph421,rv2,ok)
            if (.not. ok) error stop 'transformation_module_test failed: '//name
            call frame%transform(rv2,earth_icrf,t,eph421,rv3,ok)
            if (.not. ok) error stop 'transformation_module_test failed: '//name
            call compare(name//' round trip',rv3,initial_state)
        end subroutine check_round_trip

        subroutine compare(name,actual,expected)
            !! stop if the states are not the same (also if there are any NaNs)
            character(len=*),intent(in) :: name
            real(wp),dimension(6),intent(in) :: actual,expected
            if (.not. (norm2(actual(1:3)-expected(1:3)) <= 1.0e-6_wp .and. &
                       norm2(actual(4:6)-expected(4:6)) <= 1.0e-9_wp)) then
                write(*,*) 'actual:   ', actual
                write(*,*) 'expected: ', expected
                error stop 'transformation_module_test failed: '//name
            end if
        end subroutine compare

    end subroutine transformation_module_test
!********************************************************************************

!********************************************************************************
    end module transformation_module
!********************************************************************************
