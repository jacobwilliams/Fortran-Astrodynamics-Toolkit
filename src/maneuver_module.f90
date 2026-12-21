!*****************************************************************************************
!>
!  Spacecraft engine and finite burn maneuver models, for
!  use with the [[force_model_module]].
!
!  A [[maneuver_force]] is a force that can be added to a [[force_model_class]]. It has three parts:
!
!  * An engine ([[engine_class]]), which gives the thrust and the mass flow rate.
!    Currently, there is one model: [[constant_thrust_engine]].
!  * A control law ([[control_law_class]]), which gives the direction of the thrust as a function
!    of time. Currently, there is one model: [[quadratic_control_law]].
!  * The frame that the direction is defined in ([[maneuver_frame]]). This has a body, and
!    the axes. For example, J2000-Earth-LVLH.
!
!  New engine and control law models can be created by extending the two abstract classes.
!
!  The acceleration and mass rate are:
!
!  $$ \mathbf{a} = \frac{T}{m} \mathbf{C} \hat{\mathbf{u}}, ~~~ \dot{m} = -\frac{T}{g_0 I_{sp}} $$
!
!  where \(\hat{\mathbf{u}}\) is the thrust direction in the maneuver frame, and \(\mathbf{C}\) is the rotation
!  matrix from the maneuver frame to the ICRF.
!
!### Partials
!
!  All the partials are analytical. They are computed with respect to:
!
!  * The position, velocity, and mass of the spacecraft. This
!    includes the change in the orientation of the maneuver frame.
!  * The parameters of the maneuver: first the ones for the control law, and then the ones for the engine.
!    For a [[quadratic_control_law]] and a [[constant_thrust_engine]], there are nine:
!    \([ t_0, \alpha_0, \dot{\alpha}, \ddot{\alpha}, \beta_0, \dot{\beta}, \ddot{\beta}, T, I_{sp} ]\)
!
!  The partials of the propagated state with respect to
!  these can be integrated with the `derivs` method of [[force_model_class]]. The partials with respect to
!  the start and stop times of the burn can also be computed (see [[start_segment]]).
!
!### Notes
!  * The thrust is always on when the maneuver is enabled. The control law
!    reference time `t0` does not start the burn. Since the acceleration is discontinuous at
!    the start and end of a burn, the integration should be stopped there, and
!    the maneuver turned on or off with `fm%forces(i)%f%enabled`.
!  * Propellant is only used if the mass is included in the integrated state
!    (see the `derivs` method of [[force_model_class]]).
!
!# Example
!
!  A 400 N engine, thrusting along the LVLH x-axis (for a circular orbit, this is the velocity
!  direction), with the declination changing at 0.01 deg/sec:
!
!```fortran
!    type(constant_thrust_engine) :: engine
!    type(quadratic_control_law)  :: control
!    type(maneuver_force)         :: burn
!
!    call engine%initialize(thrust=400.0_wp, isp=320.0_wp)
!    call control%initialize(t0=et, betadot=0.01_wp*deg2rad)
!    call burn%initialize(engine, control, maneuver_frame(body_earth, lvlh_axes))
!
!    call fm%initialize(body_earth, eph=eph)
!    call fm%add(gravity)
!    call fm%add(burn)
!
!    x = [rv, mass]
!    call fm%derivs(et, x, xdot, status_ok)
!```

    module maneuver_module

    use kind_module,            only: wp
    use numbers_module,         only: zero,one,standard_gravity,identity_3x3
    use conversion_module,      only: m2km
    use celestial_body_module,  only: celestial_body,body_earth
    use ephemeris_module,       only: ephemeris_class
    use vector_module,          only: cross,cross_matrix,outer_product,unit,spherical_to_cartesian
    use relative_motion_module, only: from_lvlh_to_ijk,from_rsw_to_ijk,from_vuw_to_ijk
    use force_model_module,     only: force_class

    implicit none

    private

    integer,parameter,public :: inertial_axes = 0 !! the J2000 (ICRF) axes
    integer,parameter,public :: lvlh_axes     = 1 !! the LVLH axes (see [[relative_motion_module]])
    integer,parameter,public :: rsw_axes      = 2 !! the RSW axes (see [[relative_motion_module]])
    integer,parameter,public :: vuw_axes      = 3 !! the VUW axes (see [[relative_motion_module]])

    type,abstract,public :: engine_class
        !! The base abstract class for a spacecraft engine.
        !!
        !! If the thrust or mass rate depend on parameters that the partials are to be computed
        !! for, then `n_params` and `get_param_partials` also have to be overridden.
    contains
        procedure(thrust_func),deferred,public :: get_thrust !! compute the thrust and mass rate
        procedure,public :: n_params => engine_n_params !! the number of parameters (zero unless overridden)
        procedure,public :: get_param_partials => engine_param_partials
            !! compute the partials with respect to the parameters
    end type engine_class

    type,extends(engine_class),public :: constant_thrust_engine
        !! An engine with constant thrust and specific impulse.
        !!
        !! The parameters are \([T, I_{sp}]\).
        real(wp) :: thrust = zero !! thrust [N]
        real(wp) :: isp    = zero !! specific impulse [sec]
    contains
        procedure,public :: initialize         => initialize_constant_thrust
        procedure,public :: get_thrust         => constant_thrust
        procedure,public :: n_params           => constant_thrust_n_params
        procedure,public :: get_param_partials => constant_thrust_param_partials
    end type constant_thrust_engine

    type,abstract,public :: control_law_class
        !! The base abstract class for a control law, which is the thrust
        !! direction in the maneuver frame as a function of time.
        !!
        !! If there are parameters that the partials are to be computed for, then `n_params`
        !! and `get_param_partials` also have to be overridden.
    contains
        procedure(direction_func),deferred,public :: get_direction !! compute the thrust direction
        procedure,public :: n_params => control_law_n_params !! the number of parameters (zero unless overridden)
        procedure,public :: get_param_partials => control_law_param_partials
            !! compute the partials with respect to the parameters
    end type control_law_class

    type,extends(control_law_class),public :: quadratic_control_law
        !! Right ascension \(\alpha\) and declination \(\beta\) that are quadratic functions of time:
        !!
        !! $$ \alpha = \alpha_0 + \dot{\alpha} (t-t_0) + \frac{1}{2} \ddot{\alpha} (t-t_0)^2 $$
        !! $$ \beta  = \beta_0  + \dot{\beta}  (t-t_0) + \frac{1}{2} \ddot{\beta}  (t-t_0)^2 $$
        !!
        !! The thrust direction in the maneuver frame is:
        !!
        !! $$ \hat{\mathbf{u}} = [ \cos\alpha \cos\beta, ~ \sin\alpha \cos\beta, ~ \sin\beta ] $$
        !!
        !! The parameters are \([ t_0, \alpha_0, \dot{\alpha}, \ddot{\alpha}, \beta_0, \dot{\beta}, \ddot{\beta} ]\).
        !! Note that changing \(t_0\) is equivalent to changing the others,
        !! so they can't all be independent variables in an optimization problem.
        real(wp) :: t0        = zero !! reference ephemeris time [sec]
        real(wp) :: alpha0    = zero !! right ascension at `t0` [rad]
        real(wp) :: alphadot  = zero !! right ascension rate at `t0` [rad/s]
        real(wp) :: alphaddot = zero !! right ascension acceleration [rad/s^2]
        real(wp) :: beta0     = zero !! declination at `t0` [rad]
        real(wp) :: betadot   = zero !! declination rate at `t0` [rad/s]
        real(wp) :: betaddot  = zero !! declination acceleration [rad/s^2]
    contains
        procedure,public :: initialize         => initialize_quadratic_control_law
        procedure,public :: get_angles         => quadratic_control_law_angles
        procedure,public :: get_direction      => quadratic_control_law_direction
        procedure,public :: n_params           => quadratic_control_law_n_params
        procedure,public :: get_param_partials => quadratic_control_law_param_partials
    end type quadratic_control_law

    type,public :: maneuver_frame
        !! The frame that the thrust direction is defined in, which is the axes, and the
        !! body that they are relative to. For example, J2000-Earth-LVLH is
        !! `maneuver_frame(body_earth,lvlh_axes)`.
        !!
        !! The body doesn't have to be the central body of the [[force_model_class]],
        !! but if it isn't, then an ephemeris is required.
        type(celestial_body) :: body = body_earth !! the state of the spacecraft with respect to this
                                                  !! body is used to compute the axes
                                                  !! (it is not used for `inertial_axes`)
        integer :: axes = inertial_axes !! the axes: `inertial_axes`, `lvlh_axes`, `rsw_axes`, or `vuw_axes`
    contains
        procedure,public :: name   => maneuver_frame_name
        procedure,public :: rotate => rotate_from_maneuver_frame
    end type maneuver_frame

    type,extends(force_class),public :: maneuver_force
        !! A finite burn maneuver.
        class(engine_class),allocatable      :: engine      !! the engine
        class(control_law_class),allocatable :: control_law !! the control law
        type(maneuver_frame)                 :: frame       !! the frame for the thrust direction
    contains
        procedure,public :: initialize         => initialize_maneuver
        procedure,public :: get_acc            => maneuver_acc
        procedure,public :: get_mass_rate      => maneuver_mass_rate
        procedure,public :: n_params           => maneuver_n_params
        procedure,public :: get_param_partials => maneuver_param_partials
    end type maneuver_force

    abstract interface

        subroutine thrust_func(me,et,rv,mass,central_body,eph,thrust,mdot,status_ok,dthrust,dmdot)
        !! Compute the thrust and mass rate of an engine.
        import :: wp,engine_class,celestial_body,ephemeris_class
        implicit none
        class(engine_class),intent(inout)          :: me
        real(wp),intent(in)                        :: et           !! ephemeris time [sec]
        real(wp),dimension(6),intent(in)           :: rv           !! state of the spacecraft w.r.t. the
                                                                   !! central body (ICRF) [km, km/s]
        real(wp),intent(in)                        :: mass         !! spacecraft mass [kg]
        type(celestial_body),intent(in)            :: central_body !! the central body
        class(ephemeris_class),pointer,intent(in)  :: eph          !! the ephemeris (may not be associated)
        real(wp),intent(out)                       :: thrust       !! thrust [N]
        real(wp),intent(out)                       :: mdot         !! time derivative of the spacecraft mass
                                                                   !! (negative if mass is being used) [kg/s]
        logical,intent(out)                        :: status_ok    !! true if there were no problems
        real(wp),dimension(7),intent(out),optional :: dthrust      !! partials of `thrust` with respect
                                                                   !! to \([\mathbf{r},\mathbf{v},m]\)
        real(wp),dimension(7),intent(out),optional :: dmdot        !! partials of `mdot` with respect
                                                                   !! to \([\mathbf{r},\mathbf{v},m]\)
        end subroutine thrust_func

        subroutine direction_func(me,et,u,status_ok)
        !! Compute the thrust direction.
        import :: wp,control_law_class
        implicit none
        class(control_law_class),intent(inout) :: me
        real(wp),intent(in)                    :: et        !! ephemeris time [sec]
        real(wp),dimension(3),intent(out)      :: u         !! thrust direction in the maneuver frame (unit vector)
        logical,intent(out)                    :: status_ok !! true if there were no problems
        end subroutine direction_func

    end interface

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  The default number of parameters for an [[engine_class]], which is zero.

    pure function engine_n_params(me) result(n)

    implicit none

    class(engine_class),intent(in) :: me
    integer :: n !! number of parameters

    n = 0

    end function engine_n_params
!*****************************************************************************************

!*****************************************************************************************
!>
!  The default parameter partials for an [[engine_class]].
!  This is only valid if there aren't any parameters.

    subroutine engine_param_partials(me,et,rv,mass,central_body,eph,dthrust,dmdot,status_ok)

    implicit none

    class(engine_class),intent(inout)         :: me
    real(wp),intent(in)                       :: et           !! ephemeris time [sec]
    real(wp),dimension(6),intent(in)          :: rv           !! state of the spacecraft w.r.t. the
                                                              !! central body (ICRF) [km, km/s]
    real(wp),intent(in)                       :: mass         !! spacecraft mass [kg]
    type(celestial_body),intent(in)           :: central_body !! the central body
    class(ephemeris_class),pointer,intent(in) :: eph          !! the ephemeris (may not be associated)
    real(wp),dimension(:),intent(out)         :: dthrust      !! partials of the thrust with respect to
                                                              !! the parameters (size is `n_params()`)
    real(wp),dimension(:),intent(out)         :: dmdot        !! partials of the mass rate with respect to
                                                              !! the parameters (size is `n_params()`)
    logical,intent(out)                       :: status_ok    !! true if there were no problems

    dthrust   = zero
    dmdot     = zero
    status_ok = me%n_params()==0

    end subroutine engine_param_partials
!*****************************************************************************************

!*****************************************************************************************
!>
!  The default number of parameters for a [[control_law_class]], which is zero.

    pure function control_law_n_params(me) result(n)

    implicit none

    class(control_law_class),intent(in) :: me
    integer :: n !! number of parameters

    n = 0

    end function control_law_n_params
!*****************************************************************************************

!*****************************************************************************************
!>
!  The default parameter partials for a [[control_law_class]].
!  This is only valid if there aren't any parameters.

    subroutine control_law_param_partials(me,et,du,status_ok)

    implicit none

    class(control_law_class),intent(inout) :: me
    real(wp),intent(in)                    :: et        !! ephemeris time [sec]
    real(wp),dimension(:,:),intent(out)    :: du        !! partials of the thrust direction (in the maneuver
                                                        !! frame) with respect to the parameters
                                                        !! (size is `3 x n_params()`)
    logical,intent(out)                    :: status_ok !! true if there were no problems

    du        = zero
    status_ok = me%n_params()==0

    end subroutine control_law_param_partials
!*****************************************************************************************

!*****************************************************************************************
!>
!  Initialize a [[constant_thrust_engine]].

    subroutine initialize_constant_thrust(me,thrust,isp)

    implicit none

    class(constant_thrust_engine),intent(out) :: me
    real(wp),intent(in) :: thrust !! thrust (must be >=0) [N]
    real(wp),intent(in) :: isp    !! specific impulse (must be >0) [sec]

    me%thrust = thrust
    me%isp    = isp

    end subroutine initialize_constant_thrust
!*****************************************************************************************

!*****************************************************************************************
!>
!  Thrust and mass rate for a [[constant_thrust_engine]].

    subroutine constant_thrust(me,et,rv,mass,central_body,eph,thrust,mdot,status_ok,dthrust,dmdot)

    implicit none

    class(constant_thrust_engine),intent(inout) :: me
    real(wp),intent(in)                         :: et
    real(wp),dimension(6),intent(in)            :: rv
    real(wp),intent(in)                         :: mass
    type(celestial_body),intent(in)             :: central_body
    class(ephemeris_class),pointer,intent(in)   :: eph
    real(wp),intent(out)                        :: thrust
    real(wp),intent(out)                        :: mdot
    logical,intent(out)                         :: status_ok
    real(wp),dimension(7),intent(out),optional  :: dthrust
    real(wp),dimension(7),intent(out),optional  :: dmdot

    thrust = zero
    mdot   = zero
    if (present(dthrust)) dthrust = zero
    if (present(dmdot))   dmdot   = zero

    status_ok = me%thrust>=zero .and. me%isp>zero
    if (.not. status_ok) return

    thrust = me%thrust
    mdot   = -me%thrust / (standard_gravity*me%isp)

    end subroutine constant_thrust
!*****************************************************************************************

!*****************************************************************************************
!>
!  Number of parameters for a [[constant_thrust_engine]].

    pure function constant_thrust_n_params(me) result(n)

    implicit none

    class(constant_thrust_engine),intent(in) :: me
    integer :: n

    n = 2

    end function constant_thrust_n_params
!*****************************************************************************************

!*****************************************************************************************
!>
!  Partials with respect to the thrust and specific
!  impulse for a [[constant_thrust_engine]].

    subroutine constant_thrust_param_partials(me,et,rv,mass,central_body,eph,dthrust,dmdot,status_ok)

    implicit none

    class(constant_thrust_engine),intent(inout) :: me
    real(wp),intent(in)                         :: et
    real(wp),dimension(6),intent(in)            :: rv
    real(wp),intent(in)                         :: mass
    type(celestial_body),intent(in)             :: central_body
    class(ephemeris_class),pointer,intent(in)   :: eph
    real(wp),dimension(:),intent(out)           :: dthrust
    real(wp),dimension(:),intent(out)           :: dmdot
    logical,intent(out)                         :: status_ok

    dthrust = zero
    dmdot   = zero

    status_ok = me%thrust>=zero .and. me%isp>zero
    if (.not. status_ok) return

    dthrust(1) = one
    dmdot(1)   = -one / (standard_gravity*me%isp)
    dmdot(2)   = me%thrust / (standard_gravity*me%isp**2)

    end subroutine constant_thrust_param_partials
!*****************************************************************************************

!*****************************************************************************************
!>
!  Initialize a [[quadratic_control_law]].

    subroutine initialize_quadratic_control_law(me,t0,alpha0,beta0,alphadot,betadot,alphaddot,betaddot)

    implicit none

    class(quadratic_control_law),intent(out) :: me
    real(wp),intent(in)          :: t0        !! reference ephemeris time [sec]
    real(wp),intent(in),optional :: alpha0    !! right ascension at `t0` [rad] [default is 0]
    real(wp),intent(in),optional :: beta0     !! declination at `t0` [rad] [default is 0]
    real(wp),intent(in),optional :: alphadot  !! right ascension rate at `t0` [rad/s] [default is 0]
    real(wp),intent(in),optional :: betadot   !! declination rate at `t0` [rad/s] [default is 0]
    real(wp),intent(in),optional :: alphaddot !! right ascension acceleration [rad/s^2] [default is 0]
    real(wp),intent(in),optional :: betaddot  !! declination acceleration [rad/s^2] [default is 0]

    me%t0 = t0
    if (present(alpha0))    me%alpha0    = alpha0
    if (present(beta0))     me%beta0     = beta0
    if (present(alphadot))  me%alphadot  = alphadot
    if (present(betadot))   me%betadot   = betadot
    if (present(alphaddot)) me%alphaddot = alphaddot
    if (present(betaddot))  me%betaddot  = betaddot

    end subroutine initialize_quadratic_control_law
!*****************************************************************************************

!*****************************************************************************************
!>
!  Right ascension and declination for a [[quadratic_control_law]].

    pure subroutine quadratic_control_law_angles(me,et,alpha,beta)

    implicit none

    class(quadratic_control_law),intent(in) :: me
    real(wp),intent(in)  :: et    !! ephemeris time [sec]
    real(wp),intent(out) :: alpha !! right ascension [rad]
    real(wp),intent(out) :: beta  !! declination [rad]

    real(wp) :: dt !! time from `t0`

    dt    = et - me%t0
    alpha = me%alpha0 + dt*(me%alphadot + 0.5_wp*me%alphaddot*dt)
    beta  = me%beta0  + dt*(me%betadot  + 0.5_wp*me%betaddot*dt)

    end subroutine quadratic_control_law_angles
!*****************************************************************************************

!*****************************************************************************************
!>
!  Thrust direction for a [[quadratic_control_law]].

    subroutine quadratic_control_law_direction(me,et,u,status_ok)

    implicit none

    class(quadratic_control_law),intent(inout) :: me
    real(wp),intent(in)                        :: et
    real(wp),dimension(3),intent(out)          :: u
    logical,intent(out)                        :: status_ok

    real(wp) :: alpha,beta

    call me%get_angles(et,alpha,beta)
    u = spherical_to_cartesian(one,alpha,beta)
    status_ok = .true.

    end subroutine quadratic_control_law_direction
!*****************************************************************************************

!*****************************************************************************************
!>
!  Number of parameters for a [[quadratic_control_law]].

    pure function quadratic_control_law_n_params(me) result(n)

    implicit none

    class(quadratic_control_law),intent(in) :: me
    integer :: n

    n = 7

    end function quadratic_control_law_n_params
!*****************************************************************************************

!*****************************************************************************************
!>
!  Partials of the thrust direction with respect to the
!  parameters for a [[quadratic_control_law]].

    subroutine quadratic_control_law_param_partials(me,et,du,status_ok)

    implicit none

    class(quadratic_control_law),intent(inout) :: me
    real(wp),intent(in)                        :: et
    real(wp),dimension(:,:),intent(out)        :: du
    logical,intent(out)                        :: status_ok

    real(wp) :: alpha,beta
    real(wp) :: dt !! time from `t0`
    real(wp),dimension(3) :: t   !! partials of an angle with respect to its coefficients
    real(wp),dimension(3) :: dua !! partials of the thrust direction with respect to `alpha`
    real(wp),dimension(3) :: dub !! partials of the thrust direction with respect to `beta`

    call me%get_angles(et,alpha,beta)
    dt  = et - me%t0
    t   = [one, dt, 0.5_wp*dt**2]
    dua = [-sin(alpha)*cos(beta), cos(alpha)*cos(beta), zero]
    dub = [-cos(alpha)*sin(beta), -sin(alpha)*sin(beta), cos(beta)]

    du(:,1)   = -(me%alphadot + me%alphaddot*dt)*dua - (me%betadot + me%betaddot*dt)*dub
    du(:,2:4) = outer_product(dua,t)
    du(:,5:7) = outer_product(dub,t)
    status_ok = .true.

    end subroutine quadratic_control_law_param_partials
!*****************************************************************************************

!*****************************************************************************************
!>
!  The name of a [[maneuver_frame]]. For example, `J2000-Earth-LVLH`.

    pure function maneuver_frame_name(me) result(name)

    implicit none

    class(maneuver_frame),intent(in) :: me
    character(len=:),allocatable     :: name

    name = 'J2000-'//trim(me%body%name)//'-'
    select case (me%axes)
    case(inertial_axes); name = 'J2000'
    case(lvlh_axes);     name = name//'LVLH'
    case(rsw_axes);      name = name//'RSW'
    case(vuw_axes);      name = name//'VUW'
    case default;        name = name//'INVALID'
    end select

    end function maneuver_frame_name
!*****************************************************************************************

!*****************************************************************************************
!>
!  Rotate a vector from the [[maneuver_frame]] to the ICRF. Optionally,
!  compute the partials of the rotated vector with respect to the state of the spacecraft
!  (for a constant vector in the maneuver frame).
!
!  This fails if the axes aren't defined, which is when the position
!  and velocity with respect to the body are parallel, or if one is zero.
!
!  For the partials, the vector is expressed using the unit vectors
!  \(\hat{\mathbf{p}}\) (along the position or velocity),
!  \(\hat{\mathbf{q}} = \hat{\mathbf{h}} \times \hat{\mathbf{p}}\), and
!  \(\hat{\mathbf{h}}\) (along the angular momentum):
!
!  $$ \mathbf{w} = w_p \hat{\mathbf{p}} + w_q \hat{\mathbf{q}} + w_h \hat{\mathbf{h}} $$
!  $$ \delta \mathbf{w} = (w_p \mathbf{I} + w_q [\hat{\mathbf{h}} \times]) \delta \hat{\mathbf{p}} +
!     (w_h \mathbf{I} - w_q [\hat{\mathbf{p}} \times]) \delta \hat{\mathbf{h}} $$

    subroutine rotate_from_maneuver_frame(me,et,rv,central_body,eph,u,w,status_ok,rotmat,dwdr,dwdv)

    implicit none

    class(maneuver_frame),intent(in)             :: me
    real(wp),intent(in)                          :: et           !! ephemeris time [sec]
    real(wp),dimension(6),intent(in)             :: rv           !! state of the spacecraft w.r.t. the
                                                                 !! central body (ICRF) [km, km/s]
    type(celestial_body),intent(in)              :: central_body !! the central body
    class(ephemeris_class),pointer,intent(in)    :: eph          !! the ephemeris (only required if `me%body` is
                                                                 !! not the central body)
    real(wp),dimension(3),intent(in)             :: u            !! vector in the maneuver frame
    real(wp),dimension(3),intent(out)            :: w            !! vector in the ICRF
    logical,intent(out)                          :: status_ok    !! true if there were no problems
    real(wp),dimension(3,3),intent(out),optional :: rotmat       !! rotation matrix from the maneuver frame to the ICRF
    real(wp),dimension(3,3),intent(out),optional :: dwdr         !! \( \partial \mathbf{w}/\partial \mathbf{r} \) [1/km]
    real(wp),dimension(3,3),intent(out),optional :: dwdv         !! \( \partial \mathbf{w}/\partial \mathbf{v} \) [s/km]

    real(wp),dimension(3,3) :: c     !! rotation matrix from the maneuver frame to the ICRF
    real(wp),dimension(3,3) :: dwdp  !! partial of `w` with respect to the position or velocity (for constant `h`)
    real(wp),dimension(3,3) :: dwdh  !! partial of `w` with respect to the angular momentum (for constant `p_hat`)
    real(wp),dimension(6)   :: rvb   !! state of the body w.r.t. the central body
    real(wp),dimension(3)   :: r,v,h !! position, velocity, and angular momentum of the spacecraft w.r.t. the body
    real(wp),dimension(3)   :: p_hat,h_hat !! unit vectors
    real(wp) :: w_p,w_q,w_h !! components of `w`

    w = zero
    if (present(rotmat)) rotmat = zero
    if (present(dwdr))   dwdr   = zero
    if (present(dwdv))   dwdv   = zero

    if (me%axes==inertial_axes) then
        status_ok = .true.
        w = u
        if (present(rotmat)) rotmat = identity_3x3
        return
    end if

    rvb = zero
    status_ok = .true.
    if (me%body/=central_body) then
        status_ok = associated(eph)
        if (status_ok) call eph%get_rv(et,me%body,central_body,rvb,status_ok)
    end if
    if (.not. status_ok) return

    r = rv(1:3) - rvb(1:3)
    v = rv(4:6) - rvb(4:6)
    h = cross(r,v)
    status_ok = norm2(h)>zero
    if (.not. status_ok) return

    select case (me%axes)
    case(lvlh_axes)
        call from_lvlh_to_ijk(me%body%mu,r,v,c=c)
        p_hat = unit(r)
        w_p = -u(3); w_q = u(1); w_h = -u(2)
    case(rsw_axes)
        call from_rsw_to_ijk(me%body%mu,r,v,c=c)
        p_hat = unit(r)
        w_p = u(1); w_q = u(2); w_h = u(3)
    case(vuw_axes)
        call from_vuw_to_ijk(me%body%mu,r,v,c=c)
        p_hat = unit(v)
        w_p = u(1); w_q = u(2); w_h = u(3)
    case default
        status_ok = .false.
        return
    end select

    w = matmul(c,u)
    if (present(rotmat)) rotmat = c

    if (present(dwdr) .or. present(dwdv)) then

        h_hat = unit(h)
        dwdp  = matmul(w_p*identity_3x3 + w_q*cross_matrix(h_hat), identity_3x3 - outer_product(p_hat,p_hat))
        dwdh  = matmul(w_h*identity_3x3 - w_q*cross_matrix(p_hat), identity_3x3 - outer_product(h_hat,h_hat)) / norm2(h)

        if (present(dwdr)) then
            dwdr = -matmul(dwdh,cross_matrix(v))
            if (me%axes/=vuw_axes) dwdr = dwdr + dwdp/norm2(r)
        end if
        if (present(dwdv)) then
            dwdv = matmul(dwdh,cross_matrix(r))
            if (me%axes==vuw_axes) dwdv = dwdv + dwdp/norm2(v)
        end if

    end if

    end subroutine rotate_from_maneuver_frame
!*****************************************************************************************

!*****************************************************************************************
!>
!  Initialize a [[maneuver_force]].

    subroutine initialize_maneuver(me,engine,control_law,frame)

    implicit none

    class(maneuver_force),intent(out)    :: me
    class(engine_class),intent(in)       :: engine      !! the engine (a copy of this is made)
    class(control_law_class),intent(in)  :: control_law !! the control law (a copy of this is made)
    type(maneuver_frame),intent(in)      :: frame       !! the frame for the thrust direction

    me%name = 'maneuver ('//frame%name()//')'
    allocate(me%engine, source=engine)
    allocate(me%control_law, source=control_law)
    me%frame = frame

    end subroutine initialize_maneuver
!*****************************************************************************************

!*****************************************************************************************
!>
!  Acceleration due to a [[maneuver_force]].

    subroutine maneuver_acc(me,et,rv,mass,central_body,eph,acc,status_ok,dadr,dadv,dadm)

    implicit none

    class(maneuver_force),intent(inout)          :: me
    real(wp),intent(in)                          :: et
    real(wp),dimension(6),intent(in)             :: rv
    real(wp),intent(in)                          :: mass
    type(celestial_body),intent(in)              :: central_body
    class(ephemeris_class),pointer,intent(in)    :: eph
    real(wp),dimension(3),intent(out)            :: acc
    logical,intent(out)                          :: status_ok
    real(wp),dimension(3,3),intent(out),optional :: dadr
    real(wp),dimension(3,3),intent(out),optional :: dadv
    real(wp),dimension(3),intent(out),optional   :: dadm

    real(wp),dimension(3,3) :: dwdr,dwdv !! partials of `w`
    real(wp),dimension(7)   :: dthrust   !! partials of the thrust w.r.t. `[r,v,m]`
    real(wp),dimension(3)   :: u         !! thrust direction in the maneuver frame
    real(wp),dimension(3)   :: w         !! thrust direction in the ICRF
    real(wp) :: thrust !! thrust [N]
    real(wp) :: mdot   !! mass rate [kg/s]
    real(wp) :: k      !! thrust to acceleration conversion factor

    acc = zero
    if (present(dadr)) dadr = zero
    if (present(dadv)) dadv = zero
    if (present(dadm)) dadm = zero

    status_ok = allocated(me%engine) .and. allocated(me%control_law) .and. mass>zero
    if (.not. status_ok) return
    call me%engine%get_thrust(et,rv,mass,central_body,eph,thrust,mdot,status_ok,dthrust=dthrust)
    if (.not. status_ok) return
    call me%control_law%get_direction(et,u,status_ok)
    if (.not. status_ok) return
    if (present(dadr) .or. present(dadv)) then
        call me%frame%rotate(et,rv,central_body,eph,u,w,status_ok,dwdr=dwdr,dwdv=dwdv)
    else
        call me%frame%rotate(et,rv,central_body,eph,u,w,status_ok)
    end if
    if (.not. status_ok) return

    k   = m2km / mass
    acc = (k * thrust) * w

    if (present(dadr)) dadr = k * (thrust*dwdr + outer_product(w,dthrust(1:3)))
    if (present(dadv)) dadv = k * (thrust*dwdv + outer_product(w,dthrust(4:6)))
    if (present(dadm)) dadm = k * (dthrust(7) - thrust/mass) * w

    end subroutine maneuver_acc
!*****************************************************************************************

!*****************************************************************************************
!>
!  Mass rate due to a [[maneuver_force]].

    subroutine maneuver_mass_rate(me,et,rv,mass,central_body,eph,mdot,status_ok,dmdot)

    implicit none

    class(maneuver_force),intent(inout)        :: me
    real(wp),intent(in)                        :: et
    real(wp),dimension(6),intent(in)           :: rv
    real(wp),intent(in)                        :: mass
    type(celestial_body),intent(in)            :: central_body
    class(ephemeris_class),pointer,intent(in)  :: eph
    real(wp),intent(out)                       :: mdot
    logical,intent(out)                        :: status_ok
    real(wp),dimension(7),intent(out),optional :: dmdot

    real(wp) :: thrust !! thrust [N] (not used)

    mdot = zero
    if (present(dmdot)) dmdot = zero
    status_ok = allocated(me%engine)
    if (.not. status_ok) return
    call me%engine%get_thrust(et,rv,mass,central_body,eph,thrust,mdot,status_ok,dmdot=dmdot)

    end subroutine maneuver_mass_rate
!*****************************************************************************************

!*****************************************************************************************
!>
!  Number of parameters for a [[maneuver_force]]: the ones for the
!  control law, and then the ones for the engine.

    pure function maneuver_n_params(me) result(n)

    implicit none

    class(maneuver_force),intent(in) :: me
    integer :: n

    n = 0
    if (allocated(me%control_law)) n = n + me%control_law%n_params()
    if (allocated(me%engine))      n = n + me%engine%n_params()

    end function maneuver_n_params
!*****************************************************************************************

!*****************************************************************************************
!>
!  Partials of the acceleration and mass rate with respect
!  to the parameters for a [[maneuver_force]].

    subroutine maneuver_param_partials(me,et,rv,mass,central_body,eph,dadp,dmdotdp,status_ok)

    implicit none

    class(maneuver_force),intent(inout)       :: me
    real(wp),intent(in)                       :: et
    real(wp),dimension(6),intent(in)          :: rv
    real(wp),intent(in)                       :: mass
    type(celestial_body),intent(in)           :: central_body
    class(ephemeris_class),pointer,intent(in) :: eph
    real(wp),dimension(:,:),intent(out)       :: dadp
    real(wp),dimension(:),intent(out)         :: dmdotdp
    logical,intent(out)                       :: status_ok

    real(wp),dimension(:,:),allocatable :: du      !! partials of `u` w.r.t. the control law parameters
    real(wp),dimension(:),allocatable   :: dthrust !! partials of the thrust w.r.t. the engine parameters
    real(wp),dimension(3,3) :: c !! rotation matrix from the maneuver frame to the ICRF
    real(wp),dimension(3)   :: u !! thrust direction in the maneuver frame
    real(wp),dimension(3)   :: w !! thrust direction in the ICRF
    real(wp) :: thrust !! thrust [N]
    real(wp) :: mdot   !! mass rate [kg/s]
    real(wp) :: k      !! thrust to acceleration conversion factor
    integer  :: n      !! number of control law parameters

    dadp    = zero
    dmdotdp = zero

    status_ok = allocated(me%engine) .and. allocated(me%control_law) .and. mass>zero
    if (.not. status_ok) return

    n = me%control_law%n_params()
    allocate(du(3,n), dthrust(me%engine%n_params()))

    call me%engine%get_thrust(et,rv,mass,central_body,eph,thrust,mdot,status_ok)
    if (.not. status_ok) return
    call me%engine%get_param_partials(et,rv,mass,central_body,eph,dthrust,dmdotdp(n+1:),status_ok)
    if (.not. status_ok) return
    call me%control_law%get_direction(et,u,status_ok)
    if (.not. status_ok) return
    call me%control_law%get_param_partials(et,du,status_ok)
    if (.not. status_ok) return
    call me%frame%rotate(et,rv,central_body,eph,u,w,status_ok,rotmat=c)
    if (.not. status_ok) return

    k = m2km / mass
    dadp(:,1:n)  = (k*thrust) * matmul(c,du)
    dadp(:,n+1:) = k * outer_product(w,dthrust)

    end subroutine maneuver_param_partials
!*****************************************************************************************

!*****************************************************************************************
    end module maneuver_module
!*****************************************************************************************
