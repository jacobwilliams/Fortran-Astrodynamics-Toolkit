!*****************************************************************************************
!>
!  An object-oriented force model for trajectory propagation.
!
!  A [[force_model_class]] is a list of forces. Each one adds its part to the total
!  acceleration of the spacecraft, and (optionally) its part to the partial derivatives
!  of the acceleration with respect to the position, velocity, and mass. The partials can be used
!  to integrate the state transition matrix along with the state
!  (see the `derivs` method of [[force_model_class]]).
!
!  A force can also change the mass of the spacecraft, and can have parameters that the partials
!  are computed for (for example, the thrust and control law coefficients of a [[maneuver_force]]).
!
!  The partials with respect to the times where a trajectory starts and ends, and where
!  maneuvers start and stop, can also be computed (see [[start_segment]]).
!
!  The forces are computed with the lower-level routines in this library:
!
!  | Type                         | Force                          | Acceleration            | Partials                        |
!  |------------------------------|--------------------------------|-------------------------|---------------------------------|
!  | [[pointmass_gravity_force]]  | central body point mass        | (two-body)              | [[pointmass_gravity_gradient]]  |
!  | [[zonal_gravity_force]]      | central body J2, J3, J4        | [[gravity_j2_j3_j4]]    | [[pines_gravity]]               |
!  | [[geopotential_force]]       | central body spherical harmonics | any [[geopotential_model]] | [[pines_gravity]]          |
!  | [[third_body_force]]         | third-body point mass          | [[third_body_gravity_alt]] or [[third_body_gravity]] | [[third_body_gravity_gradient]] |
!  | [[relativistic_force]]       | relativistic corrections       | [[relativistic_acceleration]], [[lense_thirring_acceleration]], [[de_sitter_acceleration]] | (the same routines) |
!  | [[drag_force]]               | atmospheric drag               | [[drag_acceleration]], with any [[atmosphere_class]] | [[drag_acceleration]] |
!  | [[solar_radiation_force]]    | solar radiation pressure, with eclipses | [[solar_radiation_pressure]] | [[pointmass_gravity_gradient]], [[solar_fraction_multi]], [[solar_fraction_multi_wertz]] |
!  | [[maneuver_force]]           | finite burn (see [[maneuver_module]]) | any [[engine_class]] and [[control_law_class]] | [[maneuver_force]] |
!
!  New forces can be created by extending [[force_class]], and new
!  atmosphere models by extending [[atmosphere_class]].
!
!### Conventions
!  * The state of the spacecraft is with respect to the central body, with ICRF axes [km, km/s].
!    The accelerations [km/s^2] and the partials [1/s^2] and [1/s] are also in this frame.
!  * The independent variable is the ephemeris time [sec].
!  * The spacecraft mass is in kg, and the areas (both for drag and solar radiation
!    pressure) are in \(\mathrm{m}^2\). Atmospheric density is in \(\mathrm{kg}/\mathrm{km}^3\),
!    as in [[drag_module]].
!  * The gravity models of the central body, and the atmosphere, are defined in the body-fixed frame.
!    This is specified with a function that returns the ICRF to body-fixed rotation
!    matrix at a given ephemeris time. [[icrf_to_iau_earth]] and [[icrf_to_iau_moon]] can be
!    used for this. If it isn't given, then the body-fixed axes are the ICRF axes.
!
!# Example
!
!  Earth orbit, with an 8x8 gravity field, the Sun and Moon, drag, and solar radiation pressure:
!
!```fortran
!    type(jpl_ephemeris),target    :: eph
!    type(geopotential_model_pines) :: grav
!    type(geopotential_force)      :: geopot
!    type(third_body_force)        :: sun, moon
!    type(exponential_atmosphere_model) :: atm
!    type(drag_force)              :: drag
!    type(solar_radiation_force)   :: srp
!    type(force_model_class)       :: fm
!
!    call eph%initialize('JPLEPH.421', status_ok=status_ok)
!    call grav%initialize('GGM03C.GEO', 8, 8, status_ok)
!
!    call geopot%initialize(grav, status_ok, icrf_to_body=icrf_to_iau_earth)
!    call sun%initialize(body_sun)
!    call moon%initialize(body_moon)
!    call atm%initialize(rho0=3.725e-3_wp, h0=400.0_wp, scale_height=58.515_wp, &
!                        req=6378.137_wp, rpol=6356.752_wp)
!    call drag%initialize(cd=2.2_wp, area=10.0_wp, atmosphere=atm, &
!                         omega=7.292115e-5_wp, icrf_to_body=icrf_to_iau_earth)
!    call srp%initialize(cr=1.3_wp, area=10.0_wp, &
!                        eclipse_bodies=[body_earth], eclipse_radii=[6378.137_wp])
!
!    call fm%initialize(body_earth, eph=eph, mass=1000.0_wp)
!    call fm%add(geopot)
!    call fm%add(sun)
!    call fm%add(moon)
!    call fm%add(drag)
!    call fm%add(srp)
!
!    call fm%get_acc(et, rv, acc, status_ok)            ! acceleration
!    call fm%get_acc(et, rv, acc, status_ok, dadr, dadv) ! also the partials
!```
!
!  To integrate this, extend one of the integrator classes
!  (for example, [[rk_variable_step_class]]) to contain the
!  force model, and call the `derivs` method in the derivative function:
!
!```fortran
!    type,extends(rkf78_class) :: propagator
!        type(force_model_class) :: fm
!        real(wp) :: et0 = 0.0_wp  ! epoch
!    end type propagator
!    ...
!    subroutine deriv(me,t,x,xdot)
!    class(rk_variable_step_class),intent(inout) :: me
!    real(wp),intent(in)               :: t
!    real(wp),dimension(:),intent(in)  :: x     ! [r,v] or [r,v,stm]
!    real(wp),dimension(:),intent(out) :: xdot
!    logical :: status_ok
!    select type (me)
!    class is (propagator)
!        call me%fm%derivs(me%et0+t, x, xdot, status_ok)
!        if (.not. status_ok) error stop me%fm%error_message
!    end select
!    end subroutine deriv
!```
!
!### See also
!  * [[maneuver_module]]
!  * [[astro_partials_module]]
!  * [[gravity_module]]
!  * [[geopotential_module]]
!  * [[drag_module]]
!  * [[lighting_module]]

    module force_model_module

    use kind_module,           only: wp
    use numbers_module,        only: zero,one,identity_3x3
    use conversion_module,     only: m2km
    use celestial_body_module, only: celestial_body,body_sun
    use ephemeris_module,      only: ephemeris_class
    use vector_module,         only: cross,cross_matrix,outer_product,unit
    use geodesy_module,        only: heikkinen
    use gravity_module,        only: third_body_gravity,third_body_gravity_alt,gravity_j2_j3_j4,&
                                     relativistic_acceleration,lense_thirring_acceleration,&
                                     de_sitter_acceleration
    use geopotential_module,   only: geopotential_model,geopotential_model_matrix_coeff
    use drag_module,           only: drag_acceleration,exponential_atmosphere
    use lighting_module,       only: solar_radiation_pressure,&
                                     solar_fraction_alt,solar_fraction_alt2,&
                                     solar_fraction_multi,solar_fraction_multi_wertz
    use astro_partials_module, only: pines_gravity,pointmass_gravity_gradient,&
                                     third_body_gravity_gradient

    implicit none

    private

    integer,parameter,public :: shadow_none  = 0 !! no eclipses (always in full sunlight)
    integer,parameter,public :: shadow_wertz = 2 !! use [[solar_fraction]]
                                                 !! (or [[solar_fraction_multi_wertz]] for more than one body)
    integer,parameter,public :: shadow_montenbruck_gill = 3 !! use [[solar_fraction_alt]]
                                                            !! (or [[solar_fraction_multi]] for more than one body)
    integer,parameter,public :: shadow_nyx   = 4 !! use [[solar_fraction_alt2]]
        !! (these are the same codes as used in [[get_sun_fraction]])

    integer,parameter :: max_partials_degree = 140 !! maximum degree for the gravity gradient
                                                   !! (the limit of the unnormalized
                                                   !! coefficients used in [[pines_gravity]])

    type,abstract,public :: force_class
        !! The base abstract class for a force acting on the spacecraft.
        character(len=:),allocatable :: name !! name of the force (used for error messages)
        logical :: enabled = .true. !! if false, the force is ignored by the [[force_model_class]]
        logical :: has_central_gravity = .false. !! if this force includes the point mass
                                                 !! gravity of the central body. Only one force in
                                                 !! a [[force_model_class]] can have this.
    contains
        procedure(force_acc_func),deferred,public :: get_acc !! compute the acceleration and the partials
        procedure,public :: get_mass_rate      => default_mass_rate      !! compute the time derivative of the mass
                                                                         !! (zero unless overridden)
        procedure,public :: n_params           => default_n_params       !! the number of parameters
                                                                         !! (zero unless overridden)
        procedure,public :: get_param_partials => default_param_partials !! compute the partials with respect to
                                                                         !! the parameters (must be overridden
                                                                         !! if there are any)
    end type force_class

    type,abstract,extends(force_class),public :: body_fixed_force_class
        !! The base abstract class for a force that is
        !! defined in the body-fixed frame of the central body.
        procedure(rotation_func),pointer,nopass :: icrf_to_body => null()
            !! function that returns the ICRF to body-fixed rotation matrix
            !! (if not associated, the body-fixed axes are the ICRF axes).
    contains
        procedure,public :: get_rotation => get_body_fixed_rotation
    end type body_fixed_force_class

    type,extends(force_class),public :: pointmass_gravity_force
        !! Point mass gravity of the central body.
        real(wp) :: mu = zero !! gravitational parameter [km^3/s^2].
                              !! If zero, the value from the central body of the
                              !! [[force_model_class]] is used.
    contains
        procedure,public :: initialize => initialize_pointmass
        procedure,public :: get_acc    => pointmass_acc
    end type pointmass_gravity_force

    type,extends(body_fixed_force_class),public :: zonal_gravity_force
        !! Gravity of the central body, with only the J2, J3, and J4 terms
        !! (this includes the point mass term).
        real(wp) :: mu  = zero !! gravitational parameter [km^3/s^2]
        real(wp) :: req = zero !! body equatorial radius [km]
        real(wp) :: j2  = zero !! J2 coefficient
        real(wp) :: j3  = zero !! J3 coefficient
        real(wp) :: j4  = zero !! J4 coefficient
    contains
        procedure,public :: initialize => initialize_zonal
        procedure,public :: get_acc    => zonal_acc
    end type zonal_gravity_force

    type,extends(body_fixed_force_class),public :: geopotential_force
        !! Spherical harmonic gravity of the central body, using one of the
        !! [[geopotential_model]] classes (this includes the point mass term).
        class(geopotential_model),allocatable :: model !! the gravity model
        integer :: n = 0 !! degree to use
        integer :: m = 0 !! order to use
        integer :: n_partials = 0 !! degree to use for the partials
        integer :: m_partials = 0 !! order to use for the partials
        real(wp),dimension(:,:),allocatable :: cnm !! unnormalized C coefficients (for the partials)
        real(wp),dimension(:,:),allocatable :: snm !! unnormalized S coefficients (for the partials)
    contains
        procedure,public :: initialize => initialize_geopotential
        procedure,public :: get_acc    => geopotential_acc
    end type geopotential_force

    type,extends(force_class),public :: third_body_force
        !! Point mass gravity of another body. Requires an ephemeris.
        type(celestial_body) :: body !! the third body
        logical :: use_battin = .true. !! use [[third_body_gravity_alt]], which is more accurate for
                                       !! distant bodies. If false, use [[third_body_gravity]].
    contains
        procedure,public :: initialize => initialize_third_body
        procedure,public :: get_acc    => third_body_acc
    end type third_body_force

    type,extends(body_fixed_force_class),public :: relativistic_force
        !! Relativistic correction to the gravity of the central body. This doesn't
        !! include the Newtonian gravity, so it is used along with one of the forces that does.
        !!
        !! The Schwarzschild term ([[relativistic_acceleration]]) is always included.
        !! The other two are optional.
        real(wp) :: mu = zero !! gravitational parameter [km^3/s^2].
                              !! If zero, the value from the central body of the
                              !! [[force_model_class]] is used.
        logical  :: de_sitter = .false. !! include the effect of the motion of the central body around
                                        !! the Sun ([[de_sitter_acceleration]]). Requires an ephemeris.
                                        !! (It is zero if the central body is the Sun.)
        real(wp) :: angular_momentum = zero !! angular momentum of the central body per unit mass, about the
                                            !! body-fixed z-axis [km^2/s] (negative if the rotation is
                                            !! clockwise about this axis). If not zero, then include
                                            !! the effect of the rotation of the central body
                                            !! ([[lense_thirring_acceleration]]).
    contains
        procedure,public :: initialize => initialize_relativistic
        procedure,public :: get_acc    => relativistic_acc
    end type relativistic_force

    type,abstract,public :: atmosphere_class
        !! The base abstract class for an atmospheric density model.
    contains
        procedure(density_func),deferred,public :: get_density !! compute the density and its gradient
    end type atmosphere_class

    type,extends(atmosphere_class),public :: exponential_atmosphere_model
        !! [[exponential_atmosphere]], as a function of the altitude above a sphere or ellipsoid.
        real(wp) :: rho0 = zero         !! density at the reference altitude [kg/km^3]
        real(wp) :: h0   = zero         !! reference altitude [km]
        real(wp) :: scale_height = zero !! scale height [km]
        real(wp) :: req  = zero         !! body equatorial radius [km]
        real(wp) :: rpol = zero         !! body polar radius [km]
    contains
        procedure,public :: initialize  => initialize_exponential_atmosphere
        procedure,public :: get_density => exponential_atmosphere_density
    end type exponential_atmosphere_model

    type,extends(body_fixed_force_class),public :: drag_force
        !! Atmospheric drag. The atmosphere rotates with the central body.
        real(wp) :: cd    = zero !! drag coefficient [--]
        real(wp) :: area  = zero !! cross-section area [m^2]
        real(wp) :: omega = zero !! rotation rate of the atmosphere about the body-fixed z-axis [rad/s]
        class(atmosphere_class),allocatable :: atmosphere !! the density model
    contains
        procedure,public :: initialize => initialize_drag
        procedure,public :: get_acc    => drag_acc
    end type drag_force

    type,extends(force_class),public :: solar_radiation_force
        !! Solar radiation pressure, with eclipses. Requires an ephemeris.
        !!
        !! The geometric positions of the Sun and the eclipsing bodies are used
        !! (there is no light time or stellar aberration correction).
        real(wp) :: cr      = zero !! coefficient of reflectivity [--]
        real(wp) :: area    = zero !! cross-section area [m^2]
        real(wp) :: rad_sun = 696000.0_wp !! radius of the Sun [km]
        integer  :: shadow_model = shadow_none !! the shadow model to use
        logical  :: shadow_partials = .true. !! include the change of the solar fraction
                                             !! in the partials. This is only nonzero in a
                                             !! penumbra or antumbra. It is exact for
                                             !! `shadow_montenbruck_gill` and `shadow_wertz`. For `shadow_nyx`,
                                             !! the equation for `shadow_montenbruck_gill` is used
                                             !! as an approximation.
        type(celestial_body),dimension(:),allocatable :: eclipse_bodies !! the eclipsing bodies
        real(wp),dimension(:),allocatable :: eclipse_radii !! radii of the eclipsing bodies [km]
    contains
        procedure,public :: initialize => initialize_srp
        procedure,public :: get_acc    => srp_acc
    end type solar_radiation_force

    type,public :: force_container
        !! An element in the list of forces in a [[force_model_class]].
        class(force_class),allocatable :: f !! the force
    end type force_container

    type,public :: force_model_class
        !! A force model, which is a list of forces that are added together.
        type(celestial_body) :: central_body !! the central body
        real(wp) :: mass = zero !! spacecraft mass [kg]
                                !! (required for drag, solar radiation pressure, and maneuvers,
                                !! unless it is an input or part of the state)
        class(ephemeris_class),pointer :: eph => null() !! the ephemeris
                                !! (required for third bodies, solar radiation pressure,
                                !! and the de Sitter relativistic correction)
        type(force_container),dimension(:),allocatable :: forces !! the list of forces, in the order
                                                                 !! they were added
        character(len=:),allocatable :: error_message !! describes the last error, if there was one
    contains
        procedure,public :: initialize => initialize_force_model
        procedure,public :: add        => add_force
        procedure,public :: get_acc    => force_model_acc
        procedure,public :: n_params   => force_model_n_params
        procedure,public :: get_param_partials => force_model_param_partials
        procedure,public :: derivs     => force_model_derivs
        procedure,public :: start_segment
        procedure,public :: end_segment
        procedure,public :: destroy    => destroy_force_model
    end type force_model_class

    abstract interface

        subroutine force_acc_func(me,et,rv,mass,central_body,eph,acc,status_ok,dadr,dadv,dadm)
        !! Compute the acceleration of the spacecraft due to a force,
        !! and optionally its partial derivatives.
        import :: wp,force_class,celestial_body,ephemeris_class
        implicit none
        class(force_class),intent(inout)              :: me
        real(wp),intent(in)                           :: et           !! ephemeris time [sec]
        real(wp),dimension(6),intent(in)              :: rv           !! state of the spacecraft w.r.t. the
                                                                      !! central body (ICRF) [km, km/s]
        real(wp),intent(in)                           :: mass         !! spacecraft mass [kg]
        type(celestial_body),intent(in)               :: central_body !! the central body
        class(ephemeris_class),pointer,intent(in)     :: eph          !! the ephemeris (may not be associated)
        real(wp),dimension(3),intent(out)             :: acc          !! acceleration (ICRF) [km/s^2]
        logical,intent(out)                           :: status_ok    !! true if there were no problems
        real(wp),dimension(3,3),intent(out),optional  :: dadr         !! \( \partial \mathbf{a}/\partial \mathbf{r} \) [1/s^2]
        real(wp),dimension(3,3),intent(out),optional  :: dadv         !! \( \partial \mathbf{a}/\partial \mathbf{v} \) [1/s]
        real(wp),dimension(3),intent(out),optional    :: dadm         !! \( \partial \mathbf{a}/\partial m \) [km/s^2/kg]
        end subroutine force_acc_func

        subroutine density_func(me,et,r,rho,status_ok,drho_dr)
        !! Compute the atmospheric density, and optionally its gradient.
        import :: wp,atmosphere_class
        implicit none
        class(atmosphere_class),intent(inout)      :: me
        real(wp),intent(in)                        :: et        !! ephemeris time [sec]
        real(wp),dimension(3),intent(in)           :: r         !! position vector (body-fixed frame) [km]
        real(wp),intent(out)                       :: rho       !! density [kg/km^3]
        logical,intent(out)                        :: status_ok !! true if there were no problems
        real(wp),dimension(3),intent(out),optional :: drho_dr   !! gradient of the density
                                                                !! (body-fixed frame) [kg/km^4]
        end subroutine density_func

        function rotation_func(et) result(rotmat)
        !! Rotation matrix from the ICRF to a body-fixed frame
        !! (for example, [[icrf_to_iau_earth]]).
        import :: wp
        implicit none
        real(wp),intent(in)     :: et     !! ephemeris time [sec]
        real(wp),dimension(3,3) :: rotmat !! rotation matrix
        end function rotation_func

    end interface

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  Initialize a force model. Any existing forces are removed.

    subroutine initialize_force_model(me,central_body,eph,mass)

    implicit none

    class(force_model_class),intent(inout)            :: me
    type(celestial_body),intent(in)                   :: central_body !! the central body
    class(ephemeris_class),intent(in),target,optional :: eph  !! the ephemeris. The force model keeps
                                                              !! a pointer to this (it isn't copied), so the
                                                              !! actual argument must have the `target`
                                                              !! attribute, and exist as long
                                                              !! as the force model is used.
    real(wp),intent(in),optional                      :: mass !! spacecraft mass [kg]

    call me%destroy()

    me%central_body = central_body
    if (present(eph))  me%eph  => eph
    if (present(mass)) me%mass = mass

    end subroutine initialize_force_model
!*****************************************************************************************

!*****************************************************************************************
!>
!  Destroy a force model.

    subroutine destroy_force_model(me)

    implicit none

    class(force_model_class),intent(inout) :: me

    me%central_body = celestial_body()
    me%mass = zero
    nullify(me%eph)
    if (allocated(me%error_message)) deallocate(me%error_message)
    if (allocated(me%forces)) deallocate(me%forces)
    allocate(me%forces(0))

    end subroutine destroy_force_model
!*****************************************************************************************

!*****************************************************************************************
!>
!  Add a force to the model.
!
!  A copy of the force is added. After this, it can be accessed as `forces(i)%f`, where `i` is
!  the order in which it was added (for example, it can be turned
!  off with `forces(i)%f%enabled = .false.`).
!
!  It is an error to add more than one force that includes the point
!  mass gravity of the central body.

    subroutine add_force(me,f,status_ok)

    implicit none

    class(force_model_class),intent(inout) :: me
    class(force_class),intent(in)          :: f         !! the force to add (it must be initialized)
    logical,intent(out),optional           :: status_ok !! true if there were no problems.
                                                        !! If not present, then an error will
                                                        !! stop the program.

    type(force_container),dimension(:),allocatable :: tmp
    integer :: i !! counter
    integer :: n !! current number of forces

    if (present(status_ok)) status_ok = .true.
    if (.not. allocated(me%forces)) allocate(me%forces(0))
    n = size(me%forces)

    if (f%has_central_gravity) then
        do i = 1, n
            if (me%forces(i)%f%has_central_gravity) then
                me%error_message = 'Error adding '//force_name(f)//': the gravity of '//&
                                   'the central body is already included in '//force_name(me%forces(i)%f)
                if (.not. present(status_ok)) error stop me%error_message
                status_ok = .false.
                return
            end if
        end do
    end if

    allocate(tmp(n+1))
    do i = 1, n
        call move_alloc(me%forces(i)%f, tmp(i)%f)
    end do
    allocate(tmp(n+1)%f, source=f)
    call move_alloc(tmp, me%forces)

    end subroutine add_force
!*****************************************************************************************

!*****************************************************************************************
!>
!  The name of a force, for error messages.

    pure function force_name(f) result(name)

    implicit none

    class(force_class),intent(in) :: f
    character(len=:),allocatable  :: name

    if (allocated(f%name)) then
        name = f%name
    else
        name = 'unnamed force'
    end if

    end function force_name
!*****************************************************************************************

!*****************************************************************************************
!>
!  Compute the total acceleration of the spacecraft, and optionally its partials.

    subroutine force_model_acc(me,et,rv,acc,status_ok,dadr,dadv,mass,contributions,dadm,mdot,dmdot)

    implicit none

    class(force_model_class),intent(inout)       :: me
    real(wp),intent(in)                          :: et        !! ephemeris time [sec]
    real(wp),dimension(6),intent(in)             :: rv        !! state of the spacecraft w.r.t. the
                                                              !! central body (ICRF) [km, km/s]
    real(wp),dimension(3),intent(out)            :: acc       !! total acceleration (ICRF) [km/s^2]
    logical,intent(out)                          :: status_ok !! true if there were no problems. If false, the
                                                              !! outputs are zero, and see `error_message`.
    real(wp),dimension(3,3),intent(out),optional :: dadr      !! \( \partial \mathbf{a}/\partial \mathbf{r} \) [1/s^2]
    real(wp),dimension(3,3),intent(out),optional :: dadv      !! \( \partial \mathbf{a}/\partial \mathbf{v} \) [1/s]
    real(wp),intent(in),optional                 :: mass      !! spacecraft mass [kg]
                                                              !! (if not present, the one in the class is used)
    real(wp),dimension(:,:),allocatable,intent(out),optional :: contributions
        !! the acceleration due to each force: `contributions(:,i)` is for `forces(i)`.
        !! (zero for the ones that are not enabled) [km/s^2]
    real(wp),dimension(3),intent(out),optional   :: dadm      !! \( \partial \mathbf{a}/\partial m \) [km/s^2/kg]
    real(wp),intent(out),optional                :: mdot      !! time derivative of the mass (negative if
                                                              !! mass is being used) [kg/s]
    real(wp),dimension(7),intent(out),optional   :: dmdot     !! partials of `mdot` with respect
                                                              !! to \([\mathbf{r},\mathbf{v},m]\)

    real(wp),dimension(3)   :: a  !! acceleration due to one force
    real(wp),dimension(3,3) :: ar !! partial of `a` w.r.t. position
    real(wp),dimension(3,3) :: av !! partial of `a` w.r.t. velocity
    real(wp),dimension(3)   :: am !! partial of `a` w.r.t. mass
    real(wp),dimension(7)   :: dmd !! partials of `md`
    real(wp) :: md       !! mass rate due to one force
    real(wp) :: m        !! spacecraft mass
    logical  :: partials !! if the partials are to be computed
    integer  :: i        !! counter
    integer  :: n        !! number of forces

    partials = present(dadr) .or. present(dadv) .or. present(dadm)
    m = me%mass
    if (present(mass)) m = mass
    n = 0
    if (allocated(me%forces)) n = size(me%forces)

    call zero_outputs()
    if (present(contributions)) allocate(contributions(3,n), source=zero)

    status_ok = norm2(rv(1:3)) > zero
    if (.not. status_ok) then
        me%error_message = 'Error in force model: invalid position vector'
        return
    end if

    do i = 1, n
        if (.not. me%forces(i)%f%enabled) cycle
        if (partials) then
            call me%forces(i)%f%get_acc(et,rv,m,me%central_body,me%eph,a,status_ok,ar,av,am)
        else
            call me%forces(i)%f%get_acc(et,rv,m,me%central_body,me%eph,a,status_ok)
        end if
        if (status_ok .and. (present(mdot) .or. present(dmdot))) &
            call me%forces(i)%f%get_mass_rate(et,rv,m,me%central_body,me%eph,md,status_ok,dmd)
        if (.not. status_ok) then
            me%error_message = 'Error computing force: '//force_name(me%forces(i)%f)
            call zero_outputs()
            if (present(contributions)) contributions = zero
            return
        end if
        acc = acc + a
        if (present(dadr)) dadr = dadr + ar
        if (present(dadv)) dadv = dadv + av
        if (present(dadm)) dadm = dadm + am
        if (present(mdot)) mdot = mdot + md
        if (present(dmdot)) dmdot = dmdot + dmd
        if (present(contributions)) contributions(:,i) = a
    end do

    contains

        subroutine zero_outputs()
            acc = zero
            if (present(dadr)) dadr = zero
            if (present(dadv)) dadv = zero
            if (present(dadm)) dadm = zero
            if (present(mdot)) mdot = zero
            if (present(dmdot)) dmdot = zero
        end subroutine zero_outputs

    end subroutine force_model_acc
!*****************************************************************************************

!*****************************************************************************************
!>
!  The total number of parameters of all the forces.
!
!  The forces that are not enabled are included in this (their partials are
!  zero), so that a maneuver can be turned on and off without changing
!  the size of the state vector used in `derivs`.

    pure function force_model_n_params(me) result(n)

    implicit none

    class(force_model_class),intent(in) :: me
    integer :: n !! number of parameters

    integer :: i !! counter

    n = 0
    if (.not. allocated(me%forces)) return
    do i = 1, size(me%forces)
        n = n + me%forces(i)%f%n_params()
    end do

    end function force_model_n_params
!*****************************************************************************************

!*****************************************************************************************
!>
!  Compute the partials of the total acceleration and the mass rate with respect
!  to the parameters of all the forces. They are in the order that the forces were added.

    subroutine force_model_param_partials(me,et,rv,dadp,dmdotdp,status_ok,mass)

    implicit none

    class(force_model_class),intent(inout) :: me
    real(wp),intent(in)                    :: et        !! ephemeris time [sec]
    real(wp),dimension(6),intent(in)       :: rv        !! state of the spacecraft w.r.t. the
                                                        !! central body (ICRF) [km, km/s]
    real(wp),dimension(:,:),intent(out)    :: dadp      !! \( \partial \mathbf{a}/\partial \mathbf{p} \)
                                                        !! (the size is `3 x n_params()`)
    real(wp),dimension(:),intent(out)      :: dmdotdp   !! \( \partial \dot{m}/\partial \mathbf{p} \)
                                                        !! (the size is `n_params()`)
    logical,intent(out)                    :: status_ok !! true if there were no problems. If false, the
                                                        !! outputs are zero, and see `error_message`.
    real(wp),intent(in),optional           :: mass      !! spacecraft mass [kg]
                                                        !! (if not present, the one in the class is used)

    real(wp) :: m !! spacecraft mass
    integer  :: i !! counter
    integer  :: j !! number of parameters in the previous forces
    integer  :: n !! number of parameters in one force

    dadp    = zero
    dmdotdp = zero
    m = me%mass
    if (present(mass)) m = mass

    n = me%n_params()
    status_ok = size(dadp,1)==3 .and. size(dadp,2)==n .and. size(dmdotdp)==n
    if (.not. status_ok) then
        me%error_message = 'Error in force model: wrong size of the parameter partials'
        return
    end if
    if (n==0) return

    j = 0
    do i = 1, size(me%forces)
        n = me%forces(i)%f%n_params()
        if (n>0 .and. me%forces(i)%f%enabled) then
            call me%forces(i)%f%get_param_partials(et,rv,m,me%central_body,me%eph,&
                                                   dadp(:,j+1:j+n),dmdotdp(j+1:j+n),status_ok)
            if (.not. status_ok) then
                me%error_message = 'Error computing parameter partials: '//force_name(me%forces(i)%f)
                dadp    = zero
                dmdotdp = zero
                return
            end if
        end if
        j = j + n
    end do

    end subroutine force_model_param_partials
!*****************************************************************************************

!*****************************************************************************************
!>
!  Derivatives of the state, and optionally the mass, the state transition matrix, and the
!  partials with respect to the parameters and the segment times, for use with the
!  integrators. The size of `x` determines which:
!
!  | Size              | `x`                                                                |
!  |-------------------|--------------------------------------------------------------------|
!  | 6                 | \([\mathbf{r},\mathbf{v}]\)                                        |
!  | 42                | \([\mathbf{r},\mathbf{v},\mathbf{\Phi}]\)                          |
!  | 7                 | \([\mathbf{r},\mathbf{v},m]\)                                      |
!  | 56                | \([\mathbf{r},\mathbf{v},m,\mathbf{\Phi}]\)                        |
!  | 56 + 7`n_params()` | \([\mathbf{r},\mathbf{v},m,\mathbf{\Phi},\mathbf{S}]\)            |
!  | 56 + 7(`n_params()` + `nt`) | \([\mathbf{r},\mathbf{v},m,\mathbf{\Phi},\mathbf{S},\mathbf{D}]\) |
!
!  If the mass is not in the state, then it is constant. So, for a maneuver where
!  propellant is being used, the mass should be included.
!
!  The state transition matrix \(\mathbf{\Phi}\) is 6x6, or 7x7 if the mass is included. It is stored
!  by columns (the same as in [[crtbp_derivs_with_stm]]). The initial value is the identity matrix:
!
!  $$ \dot{\mathbf{\Phi}} = \mathbf{A} \mathbf{\Phi}, ~~~
!     \mathbf{A} = \left[ \begin{array}{ccc} \mathbf{0} & \mathbf{I} & \mathbf{0} \\
!     \partial \mathbf{a}/\partial \mathbf{r} &
!     \partial \mathbf{a}/\partial \mathbf{v} &
!     \partial \mathbf{a}/\partial m \\
!     \partial \dot{m}/\partial \mathbf{r} &
!     \partial \dot{m}/\partial \mathbf{v} &
!     \partial \dot{m}/\partial m \end{array} \right] $$
!
!  \(\mathbf{S}\) is the partials of \([\mathbf{r},\mathbf{v},m]\) with respect to the
!  parameters \(\mathbf{p}\) of all the forces (see `get_param_partials` for the order). It is
!  7 x `n_params()`, and is also stored by columns. The initial value is normally zero:
!
!  $$ \dot{\mathbf{S}} = \mathbf{A} \mathbf{S} + \left[ \begin{array}{c} \mathbf{0} \\
!     \partial \mathbf{a}/\partial \mathbf{p} \\
!     \partial \dot{m}/\partial \mathbf{p} \end{array} \right] $$
!
!  \(\mathbf{D}\) is the partials of \([\mathbf{r},\mathbf{v},m]\) with respect to `nt` segment
!  times, and is 7 x `nt`. The derivative is \( \dot{\mathbf{D}} = \mathbf{A} \mathbf{D} \), and
!  the initial value is zero. See [[start_segment]] for how to use it.

    subroutine force_model_derivs(me,et,x,xdot,status_ok,mass)

    implicit none

    class(force_model_class),intent(inout) :: me
    real(wp),intent(in)                    :: et        !! ephemeris time [sec]
    real(wp),dimension(:),intent(in)       :: x         !! state, and optionally the mass, STM, parameter
                                                        !! partials, and segment time partials
    real(wp),dimension(:),intent(out)      :: xdot      !! time derivative of `x` (same size as `x`)
    logical,intent(out)                    :: status_ok !! true if there were no problems. If false, `xdot`
                                                        !! is zero, and see `error_message`.
    real(wp),intent(in),optional           :: mass      !! spacecraft mass [kg]
                                                        !! (if not present, the one in the class is used.
                                                        !! this is ignored if the mass is in `x`)

    real(wp),dimension(3)   :: acc,dadm
    real(wp),dimension(3,3) :: dadr,dadv
    real(wp),dimension(7)   :: dmdot
    real(wp),dimension(7,7) :: a     !! partials of the state derivative w.r.t. the state
    real(wp),dimension(:,:),allocatable :: dadp    !! partials of `acc` w.r.t. the parameters
    real(wp),dimension(:),allocatable   :: dmdotdp !! partials of `mdot` w.r.t. the parameters
    real(wp) :: m    !! spacecraft mass
    real(wp) :: mdot !! time derivative of the mass
    integer  :: n    !! number of state variables: 6 or 7
    integer  :: np   !! number of parameters in `x`
    integer  :: i    !! counter
    integer  :: j    !! index in `x`

    xdot = zero

    n  = 0
    np = 0
    select case (size(x))
    case(6,42); n = 6
    case(7,56); n = 7
    case default
        np = me%n_params()
        if (mod(size(x),7)==0 .and. size(x)>=56+7*np) n = 7
    end select
    status_ok = n>0 .and. size(xdot)==size(x)
    if (.not. status_ok) then
        me%error_message = 'Error in force model: the size of the state vector must be '//&
                           '6, 42, 7, 56, or 56 + 7*(n_params() + number of segment times)'
        return
    end if

    m = me%mass
    if (present(mass)) m = mass
    if (n==7) m = x(7)

    if (size(x)==n) then
        call me%get_acc(et,x(1:6),acc,status_ok,mass=m,mdot=mdot)
    else
        call me%get_acc(et,x(1:6),acc,status_ok,dadr,dadv,mass=m,dadm=dadm,mdot=mdot,dmdot=dmdot)
        a = zero
        a(1:3,4:6) = identity_3x3
        a(4:6,1:3) = dadr
        a(4:6,4:6) = dadv
        a(4:6,7)   = dadm
        a(7,:)     = dmdot
    end if
    if (.not. status_ok) return
    if (np>0) then
        allocate(dadp(3,np),dmdotdp(np))
        call me%get_param_partials(et,x(1:6),dadp,dmdotdp,status_ok,mass=m)
        if (.not. status_ok) return
    end if

    xdot(1:3) = x(4:6)
    xdot(4:6) = acc
    if (n==7) xdot(7) = mdot

    ! the columns of the state transition matrix, the parameter partials, and then the segment time partials:
    do i = 1, size(x)/n - 1
        j = i*n
        xdot(j+1:j+n) = matmul(a(1:n,1:n),x(j+1:j+n))
        if (i>n .and. i<=n+np) then
            xdot(j+4:j+6) = xdot(j+4:j+6) + dadp(:,i-n)
            xdot(j+7)     = xdot(j+7)     + dmdotdp(i-n)
        end if
    end do

    end subroutine force_model_derivs
!*****************************************************************************************

!*****************************************************************************************
!>
!  Start a segment of a trajectory. This and [[end_segment]] are used to compute the partials
!  of the state with respect to the times of the segment boundaries.
!
!  A trajectory is divided into segments at the times where the acceleration is discontinuous (for
!  example, where a maneuver is turned on or off). For `n` segments, there are `n+1` times: the start
!  time, the times between the segments, and the end time. The partials with respect to
!  these are the columns of the matrix \(\mathbf{D}\), which is at the end
!  of the state vector used in `derivs`.
!
!  If a segment starts at \(t_i\), and the state is \(\mathbf{x}\), then the state at a later time \(t\)
!  depends on the start time as:
!
!  $$ \frac{\partial \mathbf{x}(t)}{\partial t_i} = - \mathbf{\Phi}(t,t_i) \dot{\mathbf{x}}(t_i) $$
!
!  This is exact, even if the forces are explicit functions of time (such as
!  third bodies, or a rotating gravity field). And, the partial with respect to the end time of a segment
!  is \(\dot{\mathbf{x}}\). So, this routine subtracts \(\dot{\mathbf{x}}\) from column `itime` at the start
!  of a segment, and [[end_segment]] adds it at the end. Where two segments meet, the result
!  is the difference of the two, and so is zero if the forces are the same.
!  The integrator does the rest.
!
!### Example
!
!  A coast, a burn, and another coast, where the burn is `forces(2)`. There are four
!  times, so the number of state variables is `56+7*(fm%n_params()+4)`:
!
!```fortran
!    x       = 0.0_wp
!    x(1:7)  = [rv, mass]
!    x(8:56) = reshape(phi0, [49])  ! 7x7 identity matrix
!    do i = 1, 3
!        fm%forces(2)%f%enabled = i==2
!        call fm%start_segment(et(i), x, i, status_ok)
!        ! ... integrate x from et(i) to et(i+1) using fm%derivs ...
!        call fm%end_segment(et(i+1), x, i+1, status_ok)
!    end do
!    d = reshape(x(56+7*fm%n_params()+1:), [7,4])  ! partials of the final [r,v,m] w.r.t. et(1:4)
!```
!
!### Notes
!  * The forces that are enabled when these are called must be the
!    ones that are used for the segment.
!  * These are the partials for each time with all of the other times, the initial state, and the
!    parameters held constant. The other dependencies have to be added. For example:
!     * To move a burn without changing its duration, add the columns for the start and stop times.
!     * If the reference time of a [[quadratic_control_law]] is the start time of the
!       burn, add the column of \(\mathbf{S}\) for that parameter.
!     * If the initial state is a function of the start time, add
!       \(\mathbf{\Phi} \, \partial \mathbf{x}_0 / \partial t_0 \).
!  * If there is an impulsive maneuver between two segments, then the state is changed after [[end_segment]] and
!    before [[start_segment]]. If the change is a function of the state (for example, the
!    propellant used is a function of the mass), then \(\mathbf{\Phi}\), \(\mathbf{S}\), and \(\mathbf{D}\)
!    also have to be updated.

    subroutine start_segment(me,et,x,itime,status_ok)

    implicit none

    class(force_model_class),intent(inout) :: me
    real(wp),intent(in)                    :: et        !! ephemeris time of the start of the segment [sec]
    real(wp),dimension(:),intent(inout)    :: x         !! the state vector used in `derivs`
                                                        !! (the size is `56 + 7*(n_params() + nt)`)
    integer,intent(in)                     :: itime     !! the segment time number (1 to `nt`)
    logical,intent(out)                    :: status_ok !! true if there were no problems. If false, `x`
                                                        !! isn't changed, and see `error_message`.

    call add_to_time_partials(me,et,x,itime,-one,status_ok)

    end subroutine start_segment
!*****************************************************************************************

!*****************************************************************************************
!>
!  End a segment of a trajectory. See [[start_segment]] for details.

    subroutine end_segment(me,et,x,itime,status_ok)

    implicit none

    class(force_model_class),intent(inout) :: me
    real(wp),intent(in)                    :: et        !! ephemeris time of the end of the segment [sec]
    real(wp),dimension(:),intent(inout)    :: x         !! the state vector used in `derivs`
                                                        !! (the size is `56 + 7*(n_params() + nt)`)
    integer,intent(in)                     :: itime     !! the segment time number (1 to `nt`)
    logical,intent(out)                    :: status_ok !! true if there were no problems. If false, `x`
                                                        !! isn't changed, and see `error_message`.

    call add_to_time_partials(me,et,x,itime,one,status_ok)

    end subroutine end_segment
!*****************************************************************************************

!*****************************************************************************************
!>
!  Add the derivative of the state, multiplied by a scale factor, to one
!  of the columns of the segment time partials.

    subroutine add_to_time_partials(me,et,x,itime,s,status_ok)

    implicit none

    class(force_model_class),intent(inout) :: me
    real(wp),intent(in)                    :: et        !! ephemeris time [sec]
    real(wp),dimension(:),intent(inout)    :: x         !! the state vector used in `derivs`
    integer,intent(in)                     :: itime     !! the segment time number
    real(wp),intent(in)                    :: s         !! scale factor
    logical,intent(out)                    :: status_ok !! true if there were no problems

    real(wp),dimension(7) :: xdot !! derivative of `[r,v,m]`
    integer :: j  !! index in `x`
    integer :: nt !! number of segment times

    nt = size(x)/7 - 8 - me%n_params()
    status_ok = mod(size(x),7)==0 .and. itime>=1 .and. itime<=nt
    if (.not. status_ok) then
        me%error_message = 'Error in force model: invalid segment time number, or size of the state vector'
        return
    end if

    call me%derivs(et,x(1:7),xdot,status_ok)
    if (.not. status_ok) return

    j = 56 + 7*(me%n_params() + itime - 1)
    x(j+1:j+7) = x(j+1:j+7) + s*xdot

    end subroutine add_to_time_partials
!*****************************************************************************************

!*****************************************************************************************
!>
!  The default mass rate of a force, which is zero.

    subroutine default_mass_rate(me,et,rv,mass,central_body,eph,mdot,status_ok,dmdot)

    implicit none

    class(force_class),intent(inout)           :: me
    real(wp),intent(in)                        :: et           !! ephemeris time [sec]
    real(wp),dimension(6),intent(in)           :: rv           !! state of the spacecraft w.r.t. the
                                                               !! central body (ICRF) [km, km/s]
    real(wp),intent(in)                        :: mass         !! spacecraft mass [kg]
    type(celestial_body),intent(in)            :: central_body !! the central body
    class(ephemeris_class),pointer,intent(in)  :: eph          !! the ephemeris (may not be associated)
    real(wp),intent(out)                       :: mdot         !! time derivative of the spacecraft mass
                                                               !! (negative if mass is being used) [kg/s]
    logical,intent(out)                        :: status_ok    !! true if there were no problems
    real(wp),dimension(7),intent(out),optional :: dmdot        !! partials of `mdot` with respect
                                                               !! to \([\mathbf{r},\mathbf{v},m]\)

    mdot = zero
    if (present(dmdot)) dmdot = zero
    status_ok = .true.

    end subroutine default_mass_rate
!*****************************************************************************************

!*****************************************************************************************
!>
!  The default number of parameters of a force, which is zero.

    pure function default_n_params(me) result(n)

    implicit none

    class(force_class),intent(in) :: me
    integer :: n !! number of parameters

    n = 0

    end function default_n_params
!*****************************************************************************************

!*****************************************************************************************
!>
!  The default partials with respect to the parameters of a force. This is only valid
!  for a force that doesn't have any.

    subroutine default_param_partials(me,et,rv,mass,central_body,eph,dadp,dmdotdp,status_ok)

    implicit none

    class(force_class),intent(inout)          :: me
    real(wp),intent(in)                       :: et           !! ephemeris time [sec]
    real(wp),dimension(6),intent(in)          :: rv           !! state of the spacecraft w.r.t. the
                                                              !! central body (ICRF) [km, km/s]
    real(wp),intent(in)                       :: mass         !! spacecraft mass [kg]
    type(celestial_body),intent(in)           :: central_body !! the central body
    class(ephemeris_class),pointer,intent(in) :: eph          !! the ephemeris (may not be associated)
    real(wp),dimension(:,:),intent(out)       :: dadp         !! \( \partial \mathbf{a}/\partial \mathbf{p} \)
                                                              !! (the size is `3 x n_params()`)
    real(wp),dimension(:),intent(out)         :: dmdotdp      !! \( \partial \dot{m}/\partial \mathbf{p} \)
                                                              !! (the size is `n_params()`)
    logical,intent(out)                       :: status_ok    !! true if there were no problems

    dadp      = zero
    dmdotdp   = zero
    status_ok = me%n_params()==0

    end subroutine default_param_partials
!*****************************************************************************************

!*****************************************************************************************
!>
!  Get the rotation matrix from the ICRF to the body-fixed frame.

    function get_body_fixed_rotation(me,et) result(rotmat)

    implicit none

    class(body_fixed_force_class),intent(in) :: me
    real(wp),intent(in)     :: et     !! ephemeris time [sec]
    real(wp),dimension(3,3) :: rotmat !! ICRF to body-fixed rotation matrix

    if (associated(me%icrf_to_body)) then
        rotmat = me%icrf_to_body(et)
    else
        rotmat = identity_3x3
    end if

    end function get_body_fixed_rotation
!*****************************************************************************************

!*****************************************************************************************
!>
!  Rotate the gradient of a vector from the body-fixed frame to the ICRF.

    pure function rotate_gradient(rotmat,grad) result(g)

    implicit none

    real(wp),dimension(3,3),intent(in) :: rotmat !! ICRF to body-fixed rotation matrix
    real(wp),dimension(3,3),intent(in) :: grad   !! gradient in the body-fixed frame
    real(wp),dimension(3,3)            :: g      !! gradient in the ICRF

    g = matmul(transpose(rotmat),matmul(grad,rotmat))

    end function rotate_gradient
!*****************************************************************************************

!*****************************************************************************************
!>
!  Initialize a [[pointmass_gravity_force]].

    subroutine initialize_pointmass(me,mu)

    implicit none

    class(pointmass_gravity_force),intent(out) :: me
    real(wp),intent(in),optional :: mu !! gravitational parameter [km^3/s^2]. If not present, the
                                       !! value from the central body of the force model is used.

    me%name = 'point mass gravity'
    me%has_central_gravity = .true.
    if (present(mu)) me%mu = mu

    end subroutine initialize_pointmass
!*****************************************************************************************

!*****************************************************************************************
!>
!  Acceleration due to a [[pointmass_gravity_force]].

    subroutine pointmass_acc(me,et,rv,mass,central_body,eph,acc,status_ok,dadr,dadv,dadm)

    implicit none

    class(pointmass_gravity_force),intent(inout) :: me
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

    real(wp) :: mu !! gravitational parameter

    mu = me%mu
    if (mu==zero) mu = central_body%mu

    status_ok = .true.
    acc = -(mu/norm2(rv(1:3))**3) * rv(1:3)
    if (present(dadr)) dadr = pointmass_gravity_gradient(rv(1:3),mu)
    if (present(dadv)) dadv = zero
    if (present(dadm)) dadm = zero

    end subroutine pointmass_acc
!*****************************************************************************************

!*****************************************************************************************
!>
!  Initialize a [[zonal_gravity_force]].

    subroutine initialize_zonal(me,mu,req,j2,j3,j4,icrf_to_body)

    implicit none

    class(zonal_gravity_force),intent(out) :: me
    real(wp),intent(in)          :: mu  !! gravitational parameter [km^3/s^2]
    real(wp),intent(in)          :: req !! body equatorial radius [km]
    real(wp),intent(in)          :: j2  !! J2 coefficient (unnormalized)
    real(wp),intent(in),optional :: j3  !! J3 coefficient (unnormalized) [default is 0]
    real(wp),intent(in),optional :: j4  !! J4 coefficient (unnormalized) [default is 0]
    procedure(rotation_func),optional :: icrf_to_body !! ICRF to body-fixed rotation matrix function

    me%name = 'zonal gravity'
    me%has_central_gravity = .true.
    me%mu  = mu
    me%req = req
    me%j2  = j2
    if (present(j3)) me%j3 = j3
    if (present(j4)) me%j4 = j4
    if (present(icrf_to_body)) me%icrf_to_body => icrf_to_body

    end subroutine initialize_zonal
!*****************************************************************************************

!*****************************************************************************************
!>
!  Acceleration due to a [[zonal_gravity_force]].

    subroutine zonal_acc(me,et,rv,mass,central_body,eph,acc,status_ok,dadr,dadv,dadm)

    implicit none

    class(zonal_gravity_force),intent(inout)     :: me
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

    real(wp),dimension(3,3)   :: rotmat  !! ICRF to body-fixed
    real(wp),dimension(3,3)   :: grad    !! gradient in the body-fixed frame
    real(wp),dimension(3)     :: r,a     !! body-fixed position and acceleration
    real(wp),dimension(4,0:0) :: cnm,snm !! unnormalized coefficients

    status_ok = .true.
    rotmat = me%get_rotation(et)
    r = matmul(rotmat,rv(1:3))

    call gravity_j2_j3_j4(r,me%mu,me%req,me%j2,me%j3,me%j4,a)
    acc = matmul(transpose(rotmat),a)

    if (present(dadr)) then
        cnm(:,0) = [zero,-me%j2,-me%j3,-me%j4]
        snm = zero
        call pines_gravity(r,4,0,me%req,me%mu,cnm,snm,a,grad)
        dadr = rotate_gradient(rotmat,grad)
    end if
    if (present(dadv)) dadv = zero
    if (present(dadm)) dadm = zero

    end subroutine zonal_acc
!*****************************************************************************************

!*****************************************************************************************
!>
!  Initialize a [[geopotential_force]].

    subroutine initialize_geopotential(me,model,status_ok,n,m,n_partials,m_partials,icrf_to_body)

    implicit none

    class(geopotential_force),intent(out) :: me
    class(geopotential_model),intent(in)  :: model !! the gravity model (it must already be initialized).
                                                   !! A copy of this is made. The type of this
                                                   !! variable determines the algorithm that is used.
    logical,intent(out)         :: status_ok  !! true if there were no problems
    integer,intent(in),optional :: n          !! degree to use (2 to `model%nmax`) [default is `model%nmax`]
    integer,intent(in),optional :: m          !! order to use (0 to `min(n,model%mmax)`) [default is the maximum]
    integer,intent(in),optional :: n_partials !! degree to use for the partials (0 to `min(n,140)`)
                                              !! [default is the maximum]. A smaller one
                                              !! is faster, but then the partials are approximate.
    integer,intent(in),optional :: m_partials !! order to use for the partials (0 to `min(m,n_partials)`)
                                              !! [default is the maximum]
    procedure(rotation_func),optional :: icrf_to_body !! ICRF to body-fixed rotation matrix function

    me%name = 'geopotential gravity'
    me%has_central_gravity = .true.
    if (present(icrf_to_body)) me%icrf_to_body => icrf_to_body

    me%n = model%nmax
    if (present(n)) me%n = n
    me%m = min(me%n, model%mmax)
    if (present(m)) me%m = m
    me%n_partials = min(me%n, max_partials_degree)
    if (present(n_partials)) me%n_partials = n_partials
    me%m_partials = min(me%m, me%n_partials)
    if (present(m_partials)) me%m_partials = m_partials

    status_ok = me%n>=2 .and. me%n<=model%nmax .and. &
                me%m>=0 .and. me%m<=min(me%n,model%mmax) .and. &
                me%n_partials>=0 .and. me%n_partials<=min(me%n,max_partials_degree) .and. &
                me%m_partials>=0 .and. me%m_partials<=min(me%m,me%n_partials)
    if (.not. status_ok) return

    allocate(me%model, source=model)

    ! some of the models ignore the order, so remove the
    ! coefficients that are not being used:
    select type (g => me%model)
    class is (geopotential_model_matrix_coeff)
        g%cnm(:,me%m+1:) = zero
        g%snm(:,me%m+1:) = zero
    end select

    call me%model%get_unnormalized_coefficients(me%n_partials,me%m_partials,me%cnm,me%snm)

    end subroutine initialize_geopotential
!*****************************************************************************************

!*****************************************************************************************
!>
!  Acceleration due to a [[geopotential_force]].

    subroutine geopotential_acc(me,et,rv,mass,central_body,eph,acc,status_ok,dadr,dadv,dadm)

    implicit none

    class(geopotential_force),intent(inout)      :: me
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

    real(wp),dimension(3,3) :: rotmat !! ICRF to body-fixed
    real(wp),dimension(3,3) :: grad   !! gradient in the body-fixed frame
    real(wp),dimension(3)   :: r,a    !! body-fixed position and acceleration

    acc = zero
    if (present(dadr)) dadr = zero
    if (present(dadv)) dadv = zero
    if (present(dadm)) dadm = zero

    status_ok = allocated(me%model)
    if (.not. status_ok) return

    rotmat = me%get_rotation(et)
    r = matmul(rotmat,rv(1:3))

    call me%model%get_acc(r,me%n,me%m,a)
    acc = matmul(transpose(rotmat),a)

    if (present(dadr)) then
        call pines_gravity(r,me%n_partials,me%m_partials,me%model%re,me%model%mu,&
                           me%cnm,me%snm,a,grad)
        dadr = rotate_gradient(rotmat,grad)
    end if

    end subroutine geopotential_acc
!*****************************************************************************************

!*****************************************************************************************
!>
!  Initialize a [[third_body_force]].

    subroutine initialize_third_body(me,body,use_battin)

    implicit none

    class(third_body_force),intent(out) :: me
    type(celestial_body),intent(in)     :: body       !! the third body
    logical,intent(in),optional         :: use_battin !! use the Battin formulation [default is True]

    me%name = 'third body gravity: '//trim(body%name)
    me%body = body
    if (present(use_battin)) me%use_battin = use_battin

    end subroutine initialize_third_body
!*****************************************************************************************

!*****************************************************************************************
!>
!  Acceleration due to a [[third_body_force]].

    subroutine third_body_acc(me,et,rv,mass,central_body,eph,acc,status_ok,dadr,dadv,dadm)

    implicit none

    class(third_body_force),intent(inout)        :: me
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

    real(wp),dimension(3) :: rb !! third body position w.r.t. the central body

    acc = zero
    if (present(dadr)) dadr = zero
    if (present(dadv)) dadv = zero
    if (present(dadm)) dadm = zero

    status_ok = associated(eph) .and. me%body/=central_body
    if (.not. status_ok) return
    call eph%get_r(et,me%body,central_body,rb,status_ok)
    if (.not. status_ok) return

    if (me%use_battin) then
        call third_body_gravity_alt(rv(1:3),rb,me%body%mu,acc)
    else
        call third_body_gravity(rv(1:3),rb,me%body%mu,acc)
    end if
    if (present(dadr)) dadr = third_body_gravity_gradient(rv(1:3),rb,me%body%mu)

    end subroutine third_body_acc
!*****************************************************************************************

!*****************************************************************************************
!>
!  Initialize a [[exponential_atmosphere_model]].

    subroutine initialize_exponential_atmosphere(me,rho0,h0,scale_height,req,rpol)

    implicit none

    class(exponential_atmosphere_model),intent(out) :: me
    real(wp),intent(in)          :: rho0         !! density at the reference altitude [kg/km^3]
    real(wp),intent(in)          :: h0           !! reference altitude [km]
    real(wp),intent(in)          :: scale_height !! scale height (must be >0) [km]
    real(wp),intent(in)          :: req          !! body equatorial radius [km]
    real(wp),intent(in),optional :: rpol         !! body polar radius [km]. If not present, then the
                                                 !! body is a sphere. Otherwise, the geodetic
                                                 !! altitude is used.

    me%rho0         = rho0
    me%h0           = h0
    me%scale_height = scale_height
    me%req          = req
    me%rpol         = req
    if (present(rpol)) me%rpol = rpol

    end subroutine initialize_exponential_atmosphere
!*****************************************************************************************

!*****************************************************************************************
!>
!  Density and density gradient for a [[exponential_atmosphere_model]].

    subroutine exponential_atmosphere_density(me,et,r,rho,status_ok,drho_dr)

    implicit none

    class(exponential_atmosphere_model),intent(inout) :: me
    real(wp),intent(in)                        :: et
    real(wp),dimension(3),intent(in)           :: r
    real(wp),intent(out)                       :: rho
    logical,intent(out)                        :: status_ok
    real(wp),dimension(3),intent(out),optional :: drho_dr

    real(wp) :: h,lon,lat !! geodetic altitude, longitude, and latitude
    real(wp) :: drho_dh   !! partial of density w.r.t. altitude
    real(wp),dimension(3) :: up !! gradient of the altitude (the normal to the ellipsoid)

    rho = zero
    if (present(drho_dr)) drho_dr = zero
    status_ok = me%scale_height>zero .and. me%req>zero .and. me%rpol>zero
    if (.not. status_ok) return

    if (me%req==me%rpol) then
        h  = norm2(r) - me%req
        up = unit(r)
    else
        call heikkinen(r,me%req,me%rpol,h,lon,lat)
        up = [cos(lat)*cos(lon), cos(lat)*sin(lon), sin(lat)]
    end if

    call exponential_atmosphere(h,me%rho0,me%h0,me%scale_height,rho,drho_dh)
    if (present(drho_dr)) drho_dr = drho_dh * up

    end subroutine exponential_atmosphere_density
!*****************************************************************************************

!*****************************************************************************************
!>
!  Initialize a [[relativistic_force]].

    subroutine initialize_relativistic(me,mu,de_sitter,angular_momentum,icrf_to_body)

    implicit none

    class(relativistic_force),intent(out) :: me
    real(wp),intent(in),optional :: mu !! gravitational parameter [km^3/s^2]. If not present, the
                                       !! value from the central body of the force model is used.
    logical,intent(in),optional  :: de_sitter !! include the effect of the motion of the central body
                                              !! around the Sun [default is false]
    real(wp),intent(in),optional :: angular_momentum !! angular momentum of the central body per unit mass,
                                                     !! about the body-fixed z-axis [km^2/s], to include the
                                                     !! effect of its rotation (about 980 for the Earth)
                                                     !! [default is 0, which is no effect]
    procedure(rotation_func),optional :: icrf_to_body !! ICRF to body-fixed rotation matrix function
                                                      !! (only used with `angular_momentum`)

    me%name = 'relativistic correction'
    if (present(mu)) me%mu = mu
    if (present(de_sitter)) me%de_sitter = de_sitter
    if (present(angular_momentum)) me%angular_momentum = angular_momentum
    if (present(icrf_to_body)) me%icrf_to_body => icrf_to_body

    end subroutine initialize_relativistic
!*****************************************************************************************

!*****************************************************************************************
!>
!  Acceleration due to a [[relativistic_force]].

    subroutine relativistic_acc(me,et,rv,mass,central_body,eph,acc,status_ok,dadr,dadv,dadm)

    implicit none

    class(relativistic_force),intent(inout)      :: me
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

    real(wp),dimension(3,3) :: rotmat !! ICRF to body-fixed
    real(wp),dimension(3,3) :: ar     !! partial of `a` w.r.t. position
    real(wp),dimension(3,3) :: av     !! partial of `a` w.r.t. velocity
    real(wp),dimension(3)   :: a      !! acceleration due to one of the terms
    real(wp),dimension(6)   :: rv_sun !! state of the Sun w.r.t. the central body [km, km/s]
    real(wp) :: mu                    !! gravitational parameter

    mu = me%mu
    if (mu==zero) mu = central_body%mu

    status_ok = .true.
    call relativistic_acceleration(rv(1:3),rv(4:6),mu,acc,dadr,dadv)
    if (present(dadm)) dadm = zero

    if (me%angular_momentum/=zero) then
        rotmat = me%get_rotation(et)  ! (the third row is the body z-axis in the ICRF)
        call lense_thirring_acceleration(rv(1:3),rv(4:6),mu,me%angular_momentum*rotmat(3,:),a,ar,av)
        acc = acc + a
        if (present(dadr)) dadr = dadr + ar
        if (present(dadv)) dadv = dadv + av
    end if

    if (me%de_sitter .and. central_body/=body_sun) then
        status_ok = associated(eph)
        if (status_ok) call eph%get_rv(et,body_sun,central_body,rv_sun,status_ok)
        if (.not. status_ok) then
            acc = zero
            if (present(dadr)) dadr = zero
            if (present(dadv)) dadv = zero
            return
        end if
        call de_sitter_acceleration(rv(4:6),-rv_sun(1:3),-rv_sun(4:6),body_sun%mu,a,av)
        acc = acc + a
        if (present(dadv)) dadv = dadv + av
    end if

    end subroutine relativistic_acc
!*****************************************************************************************

!*****************************************************************************************
!>
!  Initialize a [[drag_force]].

    subroutine initialize_drag(me,cd,area,atmosphere,omega,icrf_to_body)

    implicit none

    class(drag_force),intent(out)       :: me
    real(wp),intent(in)                 :: cd         !! drag coefficient [--]
    real(wp),intent(in)                 :: area       !! cross-section area [m^2]
    class(atmosphere_class),intent(in)  :: atmosphere !! the density model (a copy of this is made)
    real(wp),intent(in),optional        :: omega      !! rotation rate of the atmosphere about the
                                                      !! body-fixed z-axis [rad/s] (about `7.292115e-5`
                                                      !! for the Earth) [default is 0]
    procedure(rotation_func),optional   :: icrf_to_body !! ICRF to body-fixed rotation matrix function

    me%name = 'atmospheric drag'
    me%cd   = cd
    me%area = area
    allocate(me%atmosphere, source=atmosphere)
    if (present(omega)) me%omega = omega
    if (present(icrf_to_body)) me%icrf_to_body => icrf_to_body

    end subroutine initialize_drag
!*****************************************************************************************

!*****************************************************************************************
!>
!  Acceleration due to a [[drag_force]].

    subroutine drag_acc(me,et,rv,mass,central_body,eph,acc,status_ok,dadr,dadv,dadm)

    implicit none

    class(drag_force),intent(inout)              :: me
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

    real(wp),dimension(3,3) :: rotmat  !! ICRF to body-fixed
    real(wp),dimension(3,3) :: av      !! partial of acceleration w.r.t. velocity
    real(wp),dimension(3)   :: omega   !! angular velocity vector of the atmosphere (ICRF) [rad/s]
    real(wp),dimension(3)   :: vrel    !! velocity w.r.t. the atmosphere (ICRF) [km/s]
    real(wp),dimension(3)   :: drho_dr !! density gradient (body-fixed) [kg/km^4]
    real(wp),dimension(3)   :: dadrho  !! partial of the acceleration w.r.t. density
    real(wp) :: rho  !! density [kg/km^3]
    real(wp) :: area !! cross-section area [km^2]

    acc = zero
    if (present(dadr)) dadr = zero
    if (present(dadv)) dadv = zero
    if (present(dadm)) dadm = zero

    status_ok = allocated(me%atmosphere) .and. mass>zero
    if (.not. status_ok) return

    rotmat = me%get_rotation(et)
    call me%atmosphere%get_density(et,matmul(rotmat,rv(1:3)),rho,status_ok,drho_dr)
    if (.not. status_ok) return

    omega = me%omega * rotmat(3,:) ! body z-axis in the ICRF
    vrel  = rv(4:6) - cross(omega,rv(1:3))
    area  = me%area * m2km**2

    call drag_acceleration(vrel,me%cd,area,mass,rho,acc,dadv=av,dadrho=dadrho)

    if (present(dadr)) dadr = outer_product(dadrho,matmul(transpose(rotmat),drho_dr)) - &
                              matmul(av,cross_matrix(omega))
    if (present(dadv)) dadv = av
    if (present(dadm)) dadm = -acc / mass

    end subroutine drag_acc
!*****************************************************************************************

!*****************************************************************************************
!>
!  Initialize a [[solar_radiation_force]].

    subroutine initialize_srp(me,cr,area,eclipse_bodies,eclipse_radii,shadow_model,shadow_partials,rad_sun)

    implicit none

    class(solar_radiation_force),intent(out) :: me
    real(wp),intent(in)          :: cr   !! coefficient of reflectivity [--]
    real(wp),intent(in)          :: area !! cross-section area [m^2]
    type(celestial_body),dimension(:),intent(in),optional :: eclipse_bodies
        !! bodies that can eclipse the Sun [default is none]. This can include the central body.
        !! If more than one eclipses the Sun at the same time: for `shadow_montenbruck_gill`
        !! and `shadow_wertz`, the eclipsed area is the union of the bodies' disks on the Sun
        !! (see [[solar_fraction_multi]] and [[solar_fraction_multi_wertz]]).
        !! For `shadow_nyx`, the solar fractions are multiplied (which is only exact
        !! if at most one of them overlaps the Sun).
    real(wp),dimension(:),intent(in),optional :: eclipse_radii
        !! radii of the `eclipse_bodies` (the same size) [km]
    integer,intent(in),optional  :: shadow_model
        !! the shadow model to use (`shadow_none`, `shadow_wertz`, `shadow_montenbruck_gill`,
        !! or `shadow_nyx`). [default is `shadow_montenbruck_gill` if there are eclipsing bodies]
    logical,intent(in),optional  :: shadow_partials !! include the change of the solar fraction in the
                                                    !! partials [default is True]
    real(wp),intent(in),optional :: rad_sun !! radius of the Sun [km] [default is 696000]

    me%name = 'solar radiation pressure'
    me%cr   = cr
    me%area = area
    allocate(me%eclipse_bodies(0), me%eclipse_radii(0))
    if (present(eclipse_bodies)) then
        me%eclipse_bodies = eclipse_bodies
        me%shadow_model   = shadow_montenbruck_gill
    end if
    if (present(eclipse_radii))   me%eclipse_radii   = eclipse_radii
    if (present(shadow_model))    me%shadow_model    = shadow_model
    if (present(shadow_partials)) me%shadow_partials = shadow_partials
    if (present(rad_sun))         me%rad_sun         = rad_sun

    end subroutine initialize_srp
!*****************************************************************************************

!*****************************************************************************************
!>
!  Acceleration due to a [[solar_radiation_force]].
!
!  It is an error if the shadow model isn't valid, or if the
!  number of eclipsing bodies and radii are different.

    subroutine srp_acc(me,et,rv,mass,central_body,eph,acc,status_ok,dadr,dadv,dadm)

    implicit none

    class(solar_radiation_force),intent(inout)   :: me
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

    real(wp),dimension(3) :: r_sun    !! vector from the spacecraft to the Sun [km]
    real(wp),dimension(3) :: a        !! acceleration in full sunlight [km/s^2]
    real(wp),dimension(3) :: dphi_dr  !! gradient of the solar fraction [1/km]
    real(wp) :: phi !! solar fraction
    real(wp) :: k   !! effective gravitational parameter of the Sun (negative, since it repels) [km^3/s^2]

    acc = zero
    if (present(dadr)) dadr = zero
    if (present(dadv)) dadv = zero
    if (present(dadm)) dadm = zero

    status_ok = associated(eph) .and. mass>zero
    if (.not. status_ok) return
    call position_wrt_spacecraft(body_sun,r_sun)
    if (.not. status_ok) return
    call get_solar_fraction()
    if (.not. status_ok) return

    a   = solar_radiation_pressure(me%area,me%cr,r_sun,one) / mass * m2km
    acc = phi * a
    if (present(dadm)) dadm = -acc / mass

    if (present(dadr)) then
        ! in full sunlight, it has the same form as a (repulsive) point mass
        k = dot_product(a,r_sun) * norm2(r_sun)
        dadr = phi * pointmass_gravity_gradient(r_sun,k) + outer_product(a,dphi_dr)
    end if

    contains

        subroutine position_wrt_spacecraft(b,r)
            !! get the vector from the spacecraft to a body
            type(celestial_body),intent(in)   :: b
            real(wp),dimension(3),intent(out) :: r
            r = zero
            if (b/=central_body) call eph%get_r(et,b,central_body,r,status_ok)
            r = r - rv(1:3)
        end subroutine position_wrt_spacecraft

        subroutine get_solar_fraction()
            !! compute `phi` and, if necessary, `dphi_dr`

            real(wp),dimension(:,:),allocatable :: r_body !! vectors from the spacecraft to the eclipsing bodies
            real(wp),dimension(3) :: grad   !! gradient of `f`
            real(wp) :: f   !! solar fraction for one of the bodies
            real(wp) :: tmp
            integer  :: i   !! counter
            logical  :: partials !! if the partials of the solar fraction are needed

            phi = one
            dphi_dr = zero

            if (me%shadow_model==shadow_none) return
            status_ok = allocated(me%eclipse_bodies) .and. allocated(me%eclipse_radii)
            if (status_ok) status_ok = size(me%eclipse_bodies)==size(me%eclipse_radii)
            if (.not. status_ok) return

            allocate(r_body(3,size(me%eclipse_bodies)))
            do i = 1, size(me%eclipse_bodies)
                call position_wrt_spacecraft(me%eclipse_bodies(i),r_body(:,i))
                if (.not. status_ok) return
            end do
            partials = present(dadr) .and. me%shadow_partials

            select case (me%shadow_model)

            case(shadow_montenbruck_gill)
                ! the union of the bodies' disks on the Sun
                if (partials) then
                    call solar_fraction_multi(r_sun,me%rad_sun,r_body,me%eclipse_radii,phi,grad=dphi_dr)
                else
                    call solar_fraction_multi(r_sun,me%rad_sun,r_body,me%eclipse_radii,phi)
                end if

            case(shadow_wertz)
                ! the union of the bodies' caps on the Sun
                if (partials) then
                    call solar_fraction_multi_wertz(r_sun,me%rad_sun,r_body,me%eclipse_radii,phi,grad=dphi_dr)
                else
                    call solar_fraction_multi_wertz(r_sun,me%rad_sun,r_body,me%eclipse_radii,phi)
                end if

            case(shadow_nyx)
                ! the product of the solar fractions of the bodies
                do i = 1, size(me%eclipse_bodies)
                    associate (rp => me%eclipse_radii(i))
                        call solar_fraction_alt2(r_sun,me%rad_sun,r_body(:,i),rp,f)
                        if (partials) then
                            call solar_fraction_alt(r_sun,me%rad_sun,r_body(:,i),rp,tmp,grad=grad)
                            dphi_dr = f*dphi_dr + phi*grad
                        end if
                        phi = phi * f
                    end associate
                end do

            case default
                status_ok = .false.
            end select

        end subroutine get_solar_fraction

    end subroutine srp_acc
!*****************************************************************************************

!*****************************************************************************************
    end module force_model_module
!*****************************************************************************************
