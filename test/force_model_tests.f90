!*****************************************************************************************
!>
!  Unit tests for the [[force_model_module]] and [[maneuver_module]].
!
!  * Each force is compared to the low-level routines.
!  * The partials are compared to finite differences.
!  * The state transition matrix is compared to finite differences of the propagated state.
!  * A propagated trajectory is compared to one from Orekit.
!
!@note This requires the `GGM03C.GEO` gravity file and the JPL DE421 ephemeris file.

module force_model_tests_module

    use fortran_astrodynamics_toolkit, wp => fat_wp

    implicit none

    real(wp),parameter :: close_sun_dist = 1.496e6_wp !! radius for the `close_sun` orbit [km]
    real(wp),parameter :: close_sun_inc  = 0.4_wp     !! inclination for the `close_sun` orbit [rad]
    real(wp),parameter :: close_sun_rate = sqrt(body_sun%mu/close_sun_dist**3) !! angular rate for the
                                                                               !! `close_sun` orbit [rad/s]

    type,extends(ephemeris_class) :: circular_ephemeris
        !! A simple ephemeris where the Sun and Moon are in circular orbits around the Earth.
        logical :: fail_moon = .false. !! to test an ephemeris failure
        logical :: fail_sun  = .false. !! to test an ephemeris failure
        logical :: close_sun = .false. !! use a much smaller orbit for the Sun
    contains
        procedure :: get_rv => circular_ephemeris_rv
        procedure :: get_r  => circular_ephemeris_r
    end type circular_ephemeris

    type,extends(force_class) :: velocity_force
        !! A user-defined force: a thrust in the direction of the velocity.
        !! It doesn't have a name.
        real(wp) :: thrust = 0.0_wp !! [kg km/s^2]
    contains
        procedure :: get_acc => velocity_force_acc
    end type velocity_force

    type,extends(atmosphere_class) :: failed_atmosphere
        !! An atmosphere model that always fails.
    contains
        procedure :: get_density => failed_atmosphere_density
    end type failed_atmosphere

    type,extends(engine_class) :: variable_engine
        !! A user-defined engine, where the thrust and mass rate depend on the position,
        !! velocity, and mass (this isn't realistic, it's to test all the partials).
        !! It doesn't have any parameters.
    contains
        procedure :: get_thrust => variable_engine_thrust
    end type variable_engine

    type,extends(constant_thrust_engine) :: bad_engine
        !! An engine where the parameter partials always fail.
    contains
        procedure :: get_param_partials => bad_engine_param_partials
    end type bad_engine

    type,extends(control_law_class) :: fixed_control_law
        !! A user-defined control law without any parameters.
        logical :: fail = .false. !! to test a failure
    contains
        procedure :: get_direction => fixed_direction
    end type fixed_control_law

    type,extends(rkf78_class) :: propagator
        !! An integrator that uses a force model.
        type(force_model_class) :: fm
        real(wp) :: et0 = 0.0_wp !! epoch [sec]
    end type propagator

    contains

    subroutine circular_ephemeris_r(me,et,targ,obs,r,status_ok)
        class(circular_ephemeris),intent(inout) :: me
        real(wp),intent(in)                     :: et
        type(celestial_body),intent(in)         :: targ
        type(celestial_body),intent(in)         :: obs
        real(wp),dimension(3),intent(out)       :: r
        logical,intent(out)                     :: status_ok
        real(wp) :: t
        status_ok = obs==body_earth
        r = 0.0_wp
        if (targ==body_sun) then
            t = 0.3_wp + et*2.0e-7_wp
            r = 1.496e8_wp * [cos(t),sin(t)*0.917_wp,sin(t)*0.398_wp]
            if (me%close_sun) then
                t = et*close_sun_rate
                r = close_sun_dist * [cos(t),sin(t)*cos(close_sun_inc),sin(t)*sin(close_sun_inc)]
            end if
            status_ok = status_ok .and. .not. me%fail_sun
        else if (targ==body_moon) then
            t = 1.0_wp + et*2.66e-6_wp
            r = 384400.0_wp * [cos(t),sin(t)*0.9_wp,sin(t)*0.43_wp]
            status_ok = status_ok .and. .not. me%fail_moon
        else
            status_ok = .false.
        end if
    end subroutine circular_ephemeris_r

    subroutine circular_ephemeris_rv(me,et,targ,obs,rv,status_ok)
        class(circular_ephemeris),intent(inout) :: me
        real(wp),intent(in)                     :: et
        type(celestial_body),intent(in)         :: targ
        type(celestial_body),intent(in)         :: obs
        real(wp),dimension(6),intent(out)       :: rv
        logical,intent(out)                     :: status_ok
        real(wp) :: t
        rv = 0.0_wp
        call me%get_r(et,targ,obs,rv(1:3),status_ok)
        if (status_ok .and. targ==body_moon) then
            t = 1.0_wp + et*2.66e-6_wp
            rv(4:6) = 2.66e-6_wp * 384400.0_wp * [-sin(t),cos(t)*0.9_wp,cos(t)*0.43_wp]
        else if (status_ok .and. targ==body_sun) then
            t = 0.3_wp + et*2.0e-7_wp
            rv(4:6) = 2.0e-7_wp * 1.496e8_wp * [-sin(t),cos(t)*0.917_wp,cos(t)*0.398_wp]
            if (me%close_sun) then
                t = et*close_sun_rate
                rv(4:6) = close_sun_rate * close_sun_dist * &
                          [-sin(t),cos(t)*cos(close_sun_inc),cos(t)*sin(close_sun_inc)]
            end if
        end if
    end subroutine circular_ephemeris_rv

    function fast_rotation(et) result(rotmat)
        !! a body that rotates quickly about a tilted axis
        real(wp),intent(in)     :: et
        real(wp),dimension(3,3) :: rotmat
        rotmat = matmul(rotation_matrix(x_axis,0.5_wp),rotation_matrix(z_axis,1.0e-3_wp*(et-6.3e8_wp)))
        rotmat = matmul(rotation_matrix(y_axis,1.0e-3_wp*(et-6.3e8_wp)),rotmat)
    end function fast_rotation

    subroutine velocity_force_acc(me,et,rv,mass,central_body,eph,acc,status_ok,dadr,dadv,dadm)
        class(velocity_force),intent(inout)          :: me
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
        real(wp),dimension(3) :: u
        u = unit(rv(4:6))
        acc = (me%thrust/mass) * u
        status_ok = .true.
        if (present(dadr)) dadr = 0.0_wp
        if (present(dadv)) dadv = (me%thrust/mass/norm2(rv(4:6))) * (identity_3x3 - outer_product(u,u))
        if (present(dadm)) dadm = -acc/mass
    end subroutine velocity_force_acc

    subroutine variable_engine_thrust(me,et,rv,mass,central_body,eph,thrust,mdot,status_ok,dthrust,dmdot)
        class(variable_engine),intent(inout)       :: me
        real(wp),intent(in)                        :: et
        real(wp),dimension(6),intent(in)           :: rv
        real(wp),intent(in)                        :: mass
        type(celestial_body),intent(in)            :: central_body
        class(ephemeris_class),pointer,intent(in)  :: eph
        real(wp),intent(out)                       :: thrust
        real(wp),intent(out)                       :: mdot
        logical,intent(out)                        :: status_ok
        real(wp),dimension(7),intent(out),optional :: dthrust
        real(wp),dimension(7),intent(out),optional :: dmdot
        real(wp),dimension(7) :: dt
        real(wp) :: r
        ! thrust = 100 (7000/r)^2 + 3 vx + 0.1 m
        r      = norm2(rv(1:3))
        thrust = 100.0_wp*(7000.0_wp/r)**2 + 3.0_wp*rv(4) + 0.1_wp*mass
        dt     = [-200.0_wp*7000.0_wp**2/r**4*rv(1:3), 3.0_wp, 0.0_wp, 0.0_wp, 0.1_wp]
        mdot   = -1.0e-3_wp*thrust - 1.0e-6_wp*thrust**2
        status_ok = .true.
        if (present(dthrust)) dthrust = dt
        if (present(dmdot))   dmdot   = -(1.0e-3_wp + 2.0e-6_wp*thrust)*dt
    end subroutine variable_engine_thrust

    subroutine bad_engine_param_partials(me,et,rv,mass,central_body,eph,dthrust,dmdot,status_ok)
        class(bad_engine),intent(inout)           :: me
        real(wp),intent(in)                       :: et
        real(wp),dimension(6),intent(in)          :: rv
        real(wp),intent(in)                       :: mass
        type(celestial_body),intent(in)           :: central_body
        class(ephemeris_class),pointer,intent(in) :: eph
        real(wp),dimension(:),intent(out)         :: dthrust
        real(wp),dimension(:),intent(out)         :: dmdot
        logical,intent(out)                       :: status_ok
        dthrust   = 1.0_wp
        dmdot     = 1.0_wp
        status_ok = .false.
    end subroutine bad_engine_param_partials

    subroutine fixed_direction(me,et,u,status_ok)
        class(fixed_control_law),intent(inout) :: me
        real(wp),intent(in)                    :: et
        real(wp),dimension(3),intent(out)      :: u
        logical,intent(out)                    :: status_ok
        u = unit([0.3_wp,-0.5_wp,0.7_wp])
        status_ok = .not. me%fail
    end subroutine fixed_direction

    subroutine failed_atmosphere_density(me,et,r,rho,status_ok,drho_dr)
        class(failed_atmosphere),intent(inout)     :: me
        real(wp),intent(in)                        :: et
        real(wp),dimension(3),intent(in)           :: r
        real(wp),intent(out)                       :: rho
        logical,intent(out)                        :: status_ok
        real(wp),dimension(3),intent(out),optional :: drho_dr
        rho = 1.0_wp
        status_ok = .false.
        if (present(drho_dr)) drho_dr = 1.0_wp
    end subroutine failed_atmosphere_density

    subroutine deriv(me,t,x,xdot)
        !! derivative function for the [[propagator]]
        class(rk_variable_step_class),intent(inout) :: me
        real(wp),intent(in)               :: t
        real(wp),dimension(:),intent(in)  :: x
        real(wp),dimension(:),intent(out) :: xdot
        logical :: status_ok
        select type (me)
        class is (propagator)
            call me%fm%derivs(me%et0+t,x,xdot,status_ok)
            if (.not. status_ok) error stop me%fm%error_message
        end select
    end subroutine deriv

    subroutine propagate_fm(fm,et0,dt,x0,xf,hmax)
        !! propagate the state (or the state and the STM)
        type(force_model_class),intent(in) :: fm
        real(wp),intent(in) :: et0
        real(wp),intent(in) :: dt
        real(wp),dimension(:),intent(in) :: x0
        real(wp),dimension(size(x0)),intent(out) :: xf
        real(wp),intent(in) :: hmax !! maximum step size [sec]

        type(propagator) :: prop
        type(stepsize_class) :: s
        real(wp),dimension(size(x0)) :: x
        integer :: idid

        call s%initialize(hmin=1.0e-6_wp,hmax=hmax)
        call prop%initialize(size(x0),deriv,[1.0e-13_wp],[1.0e-13_wp],s,100000)
        prop%fm  = fm
        prop%et0 = et0
        x = x0
        call prop%integrate(0.0_wp,x,min(10.0_wp,hmax),dt,xf,idid)
        if (idid<0) error stop 'integration error'
    end subroutine propagate_fm

    subroutine check(what,x,x_true,tol,abs_tol)
        !! check the relative error of an array
        character(len=*),intent(in)      :: what
        real(wp),dimension(:),intent(in) :: x
        real(wp),dimension(:),intent(in) :: x_true
        real(wp),intent(in)              :: tol
        real(wp),intent(in),optional     :: abs_tol !! also accept this absolute error
        real(wp) :: err
        err = norm2(x-x_true)
        if (present(abs_tol)) then
            if (err<=abs_tol) return
        end if
        if (norm2(x_true)>0.0_wp) err = err / norm2(x_true)
        write(*,'(A60,1X,ES10.2)') what,err
        if (.not. err<=tol) error stop 'test failed: '//what
    end subroutine check

    subroutine check_true(what,ok)
        character(len=*),intent(in) :: what
        logical,intent(in) :: ok
        if (.not. ok) error stop 'test failed: '//what
    end subroutine check_true

    subroutine check_partials(what,fm,et,rv,dr,dv,tol_r,tol_v)
        !! compare the partials to 6th order finite differences
        character(len=*),intent(in)           :: what
        type(force_model_class),intent(inout) :: fm
        real(wp),intent(in)                   :: et
        real(wp),dimension(6),intent(in)      :: rv
        real(wp),intent(in)                   :: dr,dv !! steps
        real(wp),intent(in)                   :: tol_r,tol_v !! tolerances

        real(wp),dimension(3),parameter :: coeffs = [45.0_wp,-9.0_wp,1.0_wp]/60.0_wp
        real(wp),dimension(3)   :: acc,acc2,ap,am
        real(wp),dimension(3,3) :: dadr,dadv
        real(wp),dimension(3,6) :: fd
        real(wp),dimension(6)   :: x
        real(wp),dimension(3)   :: dadm,fdm
        real(wp) :: h
        integer  :: i,k
        logical  :: ok

        call fm%get_acc(et,rv,acc,ok,dadr,dadv,dadm=dadm)
        call check_true(what//': status',ok)
        call fm%get_acc(et,rv,acc2,ok)
        call check_true(what//': acceleration with partials',ok .and. all(acc==acc2))

        fd = 0.0_wp
        do i = 1, 6
            h = merge(dr,dv,i<=3)
            do k = 1, 3
                x = rv; x(i) = x(i) + k*h
                call fm%get_acc(et,x,ap,ok); call check_true(what,ok)
                x = rv; x(i) = x(i) - k*h
                call fm%get_acc(et,x,am,ok); call check_true(what,ok)
                fd(:,i) = fd(:,i) + coeffs(k)*(ap-am)/h
            end do
        end do
        fdm = 0.0_wp
        h = 0.01_wp*fm%mass
        do k = 1, 3
            call fm%get_acc(et,rv,ap,ok,mass=fm%mass+k*h); call check_true(what,ok)
            call fm%get_acc(et,rv,am,ok,mass=fm%mass-k*h); call check_true(what,ok)
            fdm = fdm + coeffs(k)*(ap-am)/h
        end do
        call check(what//': da/dm',dadm,fdm,1.0e-9_wp,abs_tol=1.0e-16_wp*norm2(acc))
        call check(what//': da/dr',reshape(dadr,[9]),reshape(fd(:,1:3),[9]),tol_r)
        call check(what//': da/dv',reshape(dadv,[9]),reshape(fd(:,4:6),[9]),tol_v)
    end subroutine check_partials

end module force_model_tests_module

program force_model_tests

    use force_model_tests_module

    implicit none

    character(len=*),parameter :: gravfile = './grav/GGM03C.GEO'   !! gravity coefficient file
    character(len=*),parameter :: ephfile  = './eph/JPLEPH.421'    !! JPL DE421 ephemeris file

    real(wp),parameter :: req  = 6378.137_wp  !! earth equatorial radius [km]
    real(wp),parameter :: rpol = 6356.752_wp  !! earth polar radius [km]
    real(wp),parameter :: j2 = 1.08262668e-3_wp, j3 = -2.5327e-6_wp, j4 = -1.6196e-6_wp
    real(wp),parameter :: omega = 7.292115e-5_wp !! earth rotation rate [rad/s]
    real(wp),parameter :: mass = 500.0_wp     !! [kg]
    real(wp),parameter :: et = 6.3e8_wp       !! epoch [sec]
    real(wp),dimension(6),parameter :: rv = [4000.0_wp,-4500.0_wp,3000.0_wp,5.0_wp,5.5_wp,1.5_wp]

    real(wp),dimension(4),parameter :: segment_times = [0.0_wp,300.0_wp,1200.0_wp,1400.0_wp]
        !! times for the trajectory with two maneuvers [sec from `et`]

    type(circular_ephemeris),target :: eph
    type(force_model_class) :: fm
    type(pointmass_gravity_force) :: pointmass
    real(wp),dimension(3,3) :: c  !! ICRF to IAU_EARTH
    real(wp),dimension(3) :: acc,a,a1
    logical :: ok

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' force_model_tests'
    write(*,*) '---------------'
    write(*,*) ''

    c = icrf_to_iau_earth(et)
    call pointmass%initialize()

    call pointmass_tests()
    call zonal_tests()
    call geopotential_tests()
    call third_body_tests()
    call relativity_tests()
    call relativistic_precession_tests()
    call drag_tests()
    call srp_tests()
    call combined_tests()
    call maneuver_tests()
    call maneuver_propagation_tests()
    call maneuver_sensitivity_tests()
    call segment_time_tests()
    call maneuver_error_tests()
    call error_tests()
    call stm_tests()
    call orekit_test()

    write(*,*) ''
    write(*,*) 'all tests passed'

    contains

    subroutine start(with_pointmass)
        !! start a new force model
        logical,intent(in) :: with_pointmass
        call fm%initialize(body_earth,eph=eph,mass=mass)
        if (with_pointmass) call fm%add(pointmass)
    end subroutine start

    subroutine pointmass_tests()
        type(pointmass_gravity_force) :: f
        call start(.true.)
        call fm%get_acc(et,rv,acc,ok)
        call check('point mass',acc,-body_earth%mu*rv(1:3)/norm2(rv(1:3))**3,1.0e-15_wp)
        call check_partials('point mass',fm,et,rv,10.0_wp,0.1_wp,1.0e-11_wp,0.0_wp)
        call start(.false.)
        call f%initialize(mu=2.0_wp*body_earth%mu) ! specify mu
        call fm%add(f)
        call fm%get_acc(et,rv,a,ok)
        call check('point mass with mu',a,2.0_wp*acc,1.0e-15_wp)
    end subroutine pointmass_tests

    subroutine zonal_tests()
        type(zonal_gravity_force) :: f
        real(wp),dimension(3) :: r
        ! in the ICRF:
        call f%initialize(body_earth%mu,req,j2)
        call start(.false.); call fm%add(f)
        call fm%get_acc(et,rv,acc,ok)
        call gravity_j2_j3_j4(rv(1:3),body_earth%mu,req,j2,0.0_wp,0.0_wp,a)
        call check('J2',acc,a,1.0e-15_wp)
        call check_partials('J2',fm,et,rv,10.0_wp,0.1_wp,1.0e-11_wp,0.0_wp)
        ! body-fixed:
        call f%initialize(body_earth%mu,req,j2,j3,j4,icrf_to_body=icrf_to_iau_earth)
        call start(.false.); call fm%add(f)
        call fm%get_acc(et,rv,acc,ok)
        r = matmul(c,rv(1:3))
        call gravity_j2_j3_j4(r,body_earth%mu,req,j2,j3,j4,a)
        call check('J2-J4, body-fixed',matmul(c,acc),a,1.0e-15_wp)
        call check_partials('J2-J4, body-fixed',fm,et,rv,10.0_wp,0.1_wp,1.0e-11_wp,0.0_wp)
        ! make the zonal terms large, so that the partials have to have the correct signs:
        call f%initialize(body_earth%mu,req,0.1_wp,0.2_wp,-0.3_wp,icrf_to_body=icrf_to_iau_moon)
        call start(.false.); call fm%add(f)
        call check_partials('J2-J4, large',fm,et,rv,10.0_wp,0.1_wp,1.0e-10_wp,0.0_wp)
    end subroutine zonal_tests

    subroutine geopotential_tests()
        type(geopotential_model_mueller)          :: mueller
        type(geopotential_model_lear)             :: lear
        type(geopotential_model_pines)            :: pines
        type(geopotential_model_normalized_pines) :: normalized_pines
        type(geopotential_model_kuga_carrara)     :: kuga
        type(geopotential_model_pines)            :: not_initialized
        type(geopotential_force) :: f
        real(wp),dimension(3,3) :: dadr,dadr2
        real(wp),dimension(3) :: r
        integer :: i

        call test_model(mueller,'mueller')
        call test_model(lear,'lear')
        call test_model(pines,'pines')
        call test_model(normalized_pines,'normalized pines')
        call test_model(kuga,'kuga/carrara')

        ! compare to the model itself:
        call pines%initialize(gravfile,12,12,ok)
        call check_true('read gravity file',ok)
        r = matmul(c,rv(1:3))
        call pines%get_acc(r,12,12,a)
        call f%initialize(pines,ok,icrf_to_body=icrf_to_iau_earth)
        call check_true('geopotential initialize',ok .and. f%n==12 .and. f%m==12)
        call start(.false.); call fm%add(f)
        call fm%get_acc(et,rv,acc,ok,dadr)
        call check('geopotential vs. model',matmul(c,acc),a,1.0e-15_wp)

        ! lower degree for the partials:
        call f%initialize(pines,ok,n_partials=2,icrf_to_body=icrf_to_iau_earth)
        call check_true('geopotential initialize',ok .and. f%n_partials==2 .and. f%m_partials==2)
        call start(.false.); call fm%add(f)
        call fm%get_acc(et,rv,a,ok,dadr2)
        call check('low degree partials: acc',a,acc,0.0_wp)
        call check('low degree partials: da/dr',reshape(dadr2,[9]),reshape(dadr,[9]),1.0e-3_wp)
        call check_true('low degree partials',any(dadr/=dadr2))

        ! high degree:
        call normalized_pines%initialize(gravfile,140,140,ok)
        call check_true('read gravity file',ok)
        call f%initialize(normalized_pines,ok,icrf_to_body=icrf_to_iau_earth)
        call check_true('geopotential initialize',ok .and. f%n_partials==140 .and. f%m_partials==140)
        call start(.false.); call fm%add(f)
        call check_partials('140x140',fm,et,rv,5.0_wp,0.1_wp,1.0e-10_wp,0.0_wp)

        ! very high degree (the degree of the partials is limited, so they are approximate):
        call normalized_pines%initialize(gravfile,200,200,ok)
        call check_true('read gravity file',ok)
        call f%initialize(normalized_pines,ok,icrf_to_body=icrf_to_iau_earth)
        call check_true('geopotential initialize',ok .and. f%n==200 .and. f%n_partials==140 .and. f%m_partials==140)
        call start(.false.); call fm%add(f)
        call check_partials('200x200',fm,et,rv,5.0_wp,0.1_wp,1.0e-6_wp,0.0_wp)

        ! errors:
        do i = 1, 9
            select case (i)
            case(1); call f%initialize(not_initialized,ok)
            case(2); call f%initialize(pines,ok,n=13)
            case(3); call f%initialize(pines,ok,n=1)
            case(4); call f%initialize(pines,ok,n=4,m=5)
            case(5); call f%initialize(pines,ok,m=-1)
            case(6); call f%initialize(pines,ok,n=4,n_partials=5)
            case(7); call f%initialize(pines,ok,n_partials=-1)
            case(8); call f%initialize(pines,ok,m=3,m_partials=4)
            case(9); call f%initialize(pines,ok,m_partials=-1)
            end select
            call check_true('invalid degree and order',.not. ok)
        end do
        call start(.false.); call fm%add(f)
        call fm%get_acc(et,rv,acc,ok)
        call check_true('geopotential not initialized',.not. ok .and. &
                        fm%error_message=='Error computing force: geopotential gravity')
    end subroutine geopotential_tests

    subroutine test_model(model,name)
        !! compare all the gravity models to [[pines_gravity]], for various degrees and orders
        class(geopotential_model),intent(inout) :: model
        character(len=*),intent(in) :: name

        integer,dimension(2,5),parameter :: nm = reshape([12,12, 12,5, 8,8, 7,3, 4,0],[2,5])
        type(geopotential_force) :: f
        type(geopotential_model_pines) :: pines
        character(len=10) :: str
        integer :: i

        call pines%initialize(gravfile,12,12,ok); call check_true('read gravity file',ok)
        call model%initialize(gravfile,12,12,ok); call check_true('read gravity file',ok)
        do i = 1, size(nm,2)
            write(str,'(I0,"x",I0)') nm(:,i)
            call f%initialize(model,ok,n=nm(1,i),m=nm(2,i),icrf_to_body=icrf_to_iau_earth)
            call check_true('geopotential initialize',ok)
            call start(.false.); call fm%add(f)
            call fm%get_acc(et,rv,acc,ok)
            call check_true('geopotential status',ok)
            call pines_gravity(matmul(c,rv(1:3)),nm(1,i),nm(2,i),pines%re,pines%mu,pines%cnm,pines%snm,a)
            call check(name//' '//trim(str),matmul(c,acc),a,1.0e-13_wp)
            call check_partials(name//' '//trim(str),fm,et,rv,10.0_wp,0.1_wp,1.0e-10_wp,0.0_wp)
        end do

        ! incomplete model file:
        call model%initialize(gravfile,12,5,ok); call check_true('read gravity file',ok)
        call f%initialize(model,ok,icrf_to_body=icrf_to_iau_earth)
        call check_true('geopotential initialize',ok .and. f%n==12 .and. f%m==5)
        call start(.false.); call fm%add(f)
        call check_partials(name//' 12x5 file',fm,et,rv,10.0_wp,0.1_wp,1.0e-10_wp,0.0_wp)
    end subroutine test_model

    subroutine third_body_tests()
        type(third_body_force) :: f
        real(wp),dimension(3) :: rb
        real(wp),dimension(6),parameter :: rv_high = [200000.0_wp,150000.0_wp,-50000.0_wp,0.1_wp,0.5_wp,0.2_wp]
        call eph%get_r(et,body_moon,body_earth,rb,ok)
        call f%initialize(body_moon)
        call start(.false.); call fm%add(f)
        call fm%get_acc(et,rv_high,acc,ok)
        call third_body_gravity_alt(rv_high(1:3),rb,body_moon%mu,a)
        call check('moon (battin)',acc,a,0.0_wp)
        call check_partials('moon (battin)',fm,et,rv_high,1000.0_wp,0.1_wp,1.0e-9_wp,0.0_wp)
        call f%initialize(body_moon,use_battin=.false.)
        call start(.false.); call fm%add(f)
        call fm%get_acc(et,rv_high,acc,ok)
        call third_body_gravity(rv_high(1:3),rb,body_moon%mu,a1)
        call check('moon (direct)',acc,a1,0.0_wp)
        call check('moon (direct vs. battin)',a1,a,1.0e-14_wp)
        call check_partials('moon (direct)',fm,et,rv_high,1000.0_wp,0.1_wp,1.0e-9_wp,0.0_wp)
        call f%initialize(body_sun)
        call start(.false.); call fm%add(f)
        call check_partials('sun',fm,et,rv,10000.0_wp,0.1_wp,1.0e-9_wp,0.0_wp)
    end subroutine third_body_tests

    subroutine relativity_tests()
        !! Compared to analytic results from general relativity.
        type(relativistic_force) :: f
        real(wp),parameter :: mu_sun = body_sun%mu
        real(wp),parameter :: sma = 57909050.0_wp, ecc = 0.205630_wp !! orbit of Mercury [km]
        real(wp),parameter :: period = twopi*sqrt(sma**3/mu_sun)     !! [sec]
        real(wp),parameter :: arcsec = 3600.0_wp*180.0_wp/pi
        real(wp),dimension(6) :: x,x0,xf
        real(wp),dimension(3) :: r,e_vec
        real(wp),dimension(2) :: energy,h,energy_newton
        real(wp) :: rmag,vmag,angle
        integer  :: i

        call f%initialize()
        call start(.false.)
        call fm%add(f)
        r = rv(1:3); rmag = norm2(r)

        ! circular orbit: the angular rate squared is mu/(r+mu/c^2)^3, or
        ! mu/r^3*(1-3*mu/(r*c^2)) to this order. So, it is outward, and 3*mu^2/(c^2*r^3):
        x = [r, sqrt(body_earth%mu/rmag)*unit(cross(r,[1.0_wp,2.0_wp,3.0_wp]))]
        call fm%get_acc(et,x,acc,ok)
        a = 3.0_wp*body_earth%mu**2/(c_light**2*rmag**4) * r
        call check('relativity, circular orbit',acc,a,1.0e-14_wp)

        ! radial motion (inward or outward): outward, and mu/(c^2*r^2)*(4*mu/r+3*v^2)
        do i = -1, 1, 2
            x = [r, i*7.0_wp*r/rmag]
            call fm%get_acc(et,x,acc,ok)
            a = body_earth%mu/(c_light*rmag)**2 * (4.0_wp*body_earth%mu/rmag + 3.0_wp*49.0_wp) * r/rmag
            call check('relativity, radial motion',acc,a,1.0e-14_wp)
        end do

        call check_partials('relativity',fm,et,rv,10.0_wp,0.1_wp,1.0e-10_wp,1.0e-10_wp)

        ! specify mu:
        call fm%get_acc(et,rv,acc,ok)
        call f%initialize(mu=body_earth%mu/2.0_wp)
        call fm%initialize(body_sun)
        call fm%add(f)
        call fm%get_acc(et,rv,a,ok)
        call relativistic_acceleration(rv(1:3),rv(4:6),body_earth%mu/2.0_wp,a1)
        call check('relativity with mu',a,a1,0.0_wp)
        call check_true('relativity with mu',norm2(a-acc)>0.1_wp*norm2(acc))

        ! orbit of Mercury, starting at perihelion:
        x0 = 0.0_wp
        x0(1) = sma*(1.0_wp-ecc)
        x0(5) = sqrt(mu_sun/sma*(1.0_wp+ecc)/(1.0_wp-ecc))
        call f%initialize()
        call fm%initialize(body_sun)
        call fm%add(pointmass)
        call fm%add(f)

        ! the post-Newtonian energy and angular momentum are constant:
        call propagate_fm(fm,et,0.3_wp*period,x0,xf,86400.0_wp)
        do i = 1, 2
            x = x0; if (i==2) x = xf
            rmag = norm2(x(1:3)); vmag = norm2(x(4:6))
            energy_newton(i) = vmag**2/2.0_wp - mu_sun/rmag
            energy(i) = energy_newton(i) + (3.0_wp/8.0_wp*vmag**4 + 1.5_wp*mu_sun*vmag**2/rmag + &
                                            0.5_wp*(mu_sun/rmag)**2)/c_light**2
            h(i) = norm2(cross(x(1:3),x(4:6)))*(1.0_wp + (vmag**2/2.0_wp + 3.0_wp*mu_sun/rmag)/c_light**2)
        end do
        call check('relativity, energy',energy(2:2),energy(1:1),1.0e-12_wp)
        call check('relativity, angular momentum',h(2:2),h(1:1),1.0e-12_wp)
        call check_true('Newtonian energy is not constant',&
                        abs(energy_newton(2)/energy_newton(1)-1.0_wp)>1.0e-9_wp)

        ! perihelion precession for one revolution (it is about 43 arcsec per century):
        call propagate_fm(fm,et,period,x0,xf,86400.0_wp)
        e_vec = cross(xf(4:6),cross(xf(1:3),xf(4:6)))/mu_sun - unit(xf(1:3))
        angle = atan2(e_vec(2),e_vec(1))
        call check('perihelion precession of Mercury',[angle],&
                   [6.0_wp*pi*mu_sun/(c_light**2*sma*(1.0_wp-ecc**2))],1.0e-5_wp)
        call check('perihelion precession of Mercury [arcsec/century]',&
                   [angle*arcsec*36525.0_wp*86400.0_wp/period],[42.98_wp],1.0e-4_wp)
    end subroutine relativity_tests

    subroutine relativistic_precession_tests()
        !! The Lense-Thirring and de Sitter terms, compared to the analytic precession rates.
        type(relativistic_force) :: f
        real(wp),parameter :: j_earth = 980.0_wp     !! Earth angular momentum per unit mass [km^2/s]
        real(wp),parameter :: scale = 1.0e4_wp       !! scale factor, to have a larger effect
        real(wp),parameter :: to_mas_per_year = 180.0_wp/pi*3600.0e3_wp*365.25_wp*86400.0_wp
        real(wp),parameter :: au = 1.495978707e8_wp  !! [km]
        real(wp),parameter :: ecc = 0.2_wp, inc = 109.84_wp*pi/180.0_wp
        real(wp),dimension(3,3) :: dadr,dadv,dadr1,dadv1,dadr2,dadv2
        real(wp),dimension(6) :: x0,rv_sun
        real(wp),dimension(3) :: h_hat,z_hat,omega,normal,a2
        real(wp) :: sma,rate,period

        sma = 12270.0_wp ! (this is LAGEOS)
        period = twopi*sqrt(sma**3/body_earth%mu)

        ! each term compared to the low-level routines:
        call start(.false.)
        call f%initialize(de_sitter=.true.,angular_momentum=j_earth,icrf_to_body=icrf_to_iau_earth)
        call fm%add(f)
        call fm%get_acc(et,rv,acc,ok,dadr,dadv)
        call check_true('relativity, all terms',ok)
        call relativistic_acceleration(rv(1:3),rv(4:6),body_earth%mu,a,dadr1,dadv1)
        call lense_thirring_acceleration(rv(1:3),rv(4:6),body_earth%mu,j_earth*c(3,:),a1,dadr2,dadv2)
        dadv1 = dadv1 + dadv2
        call eph%get_rv(et,body_sun,body_earth,rv_sun,ok)
        call de_sitter_acceleration(rv(4:6),-rv_sun(1:3),-rv_sun(4:6),body_sun%mu,a2,dadv2)
        call check('relativity, all terms',acc,a+a1+a2,1.0e-15_wp)
        call check('relativity, all terms: da/dr',reshape(dadr,[9]),reshape(dadr1+dadr2,[9]),1.0e-15_wp)
        call check('relativity, all terms: da/dv',reshape(dadv,[9]),reshape(dadv1+dadv2,[9]),1.0e-15_wp)

        ! the partials, when each term is large:
        call f%initialize(angular_momentum=j_earth*scale,icrf_to_body=icrf_to_iau_earth)
        call start(.false.)
        call fm%add(f)
        call check_partials('Lense-Thirring',fm,et,rv,10.0_wp,0.1_wp,1.0e-10_wp,1.0e-10_wp)
        eph%close_sun = .true.
        call f%initialize(de_sitter=.true.)
        call start(.false.)
        call fm%add(f)
        call check_partials('de Sitter',fm,et,rv,10.0_wp,0.1_wp,1.0e-10_wp,1.0e-10_wp)
        eph%close_sun = .false.

        ! Lense-Thirring: the node and the argument of periapsis precess:
        rate = 2.0_wp*body_earth%mu*j_earth*scale/(c_light**2*sma**3*(1.0_wp-ecc**2)**1.5_wp)
        call orbital_elements_to_rv(body_earth%mu,sma*(1.0_wp-ecc**2),ecc,inc,0.5_wp,1.0_wp,0.0_wp,x0(1:3),x0(4:6))
        h_hat = unit(cross(x0(1:3),x0(4:6)))
        z_hat = [0.0_wp,0.0_wp,1.0_wp]
        call f%initialize(angular_momentum=j_earth*scale)
        call check_precession('Lense-Thirring',f,x0,period,rate*(z_hat - 3.0_wp*cos(inc)*h_hat))
        call f%initialize(angular_momentum=-j_earth*scale) ! opposite rotation
        call check_precession('Lense-Thirring, negative',f,x0,period,-rate*(z_hat - 3.0_wp*cos(inc)*h_hat))

        ! the same, where the pole isn't the ICRF z-axis:
        call f%initialize(angular_momentum=j_earth*scale,icrf_to_body=tilted_pole)
        z_hat = matmul(transpose(tilted_pole(et)),z_hat)
        call check_precession('Lense-Thirring, tilted pole',f,x0,period,rate*(z_hat - 3.0_wp*dot_product(z_hat,h_hat)*h_hat))

        ! the rate for LAGEOS is about 31 milliarcseconds per year:
        call check('Lense-Thirring, LAGEOS',&
                   [2.0_wp*body_earth%mu*j_earth/(c_light**2*sma**3)*to_mas_per_year],[30.65_wp],2.0e-3_wp)

        ! de Sitter: the orbit precesses about the normal of the orbit of the Sun:
        eph%close_sun = .true.
        normal = [0.0_wp,-sin(close_sun_inc),cos(close_sun_inc)]
        rate = 1.5_wp*body_sun%mu*close_sun_rate/(c_light**2*close_sun_dist)
        call f%initialize(de_sitter=.true.)
        call check_precession('de Sitter',f,x0,period,rate*normal)
        eph%close_sun = .false.

        ! the rate for the Earth is 19.2 milliarcseconds per year, in the direction of its motion:
        call de_sitter_acceleration([1.0_wp,2.0_wp,3.0_wp],[au,0.0_wp,0.0_wp],[0.0_wp,sqrt(body_sun%mu/au),0.0_wp],&
                                    body_sun%mu,acc,dadv)
        omega = [dadv(3,2),dadv(1,3),dadv(2,1)]/2.0_wp
        call check('de Sitter, Earth',omega*to_mas_per_year,[0.0_wp,0.0_wp,19.2_wp],1.0e-3_wp)

        ! there isn't any de Sitter term for the Sun (and no ephemeris is required):
        call fm%initialize(body_sun)
        call fm%add(f)
        call fm%get_acc(et,rv,acc,ok)
        call relativistic_acceleration(rv(1:3),rv(4:6),body_sun%mu,a)
        call check_true('de Sitter, central body is the Sun',ok .and. all(acc==a))

    end subroutine relativistic_precession_tests

    subroutine check_precession(what,f,x0,period,omega)
        !! Check the precession of an orbit after one revolution, compared
        !! to the same orbit without the Lense-Thirring and de Sitter terms.
        character(len=*),intent(in)         :: what
        type(relativistic_force),intent(in) :: f
        real(wp),dimension(6),intent(in)    :: x0     !! initial state (at periapsis)
        real(wp),intent(in)                 :: period !! orbit period [sec]
        real(wp),dimension(3),intent(in)    :: omega  !! expected precession rate vector [rad/s]
        type(relativistic_force) :: f0
        real(wp),dimension(6)    :: xf
        real(wp),dimension(3,2)  :: h,e !! orbit normal and eccentricity vectors
        integer :: i
        call f0%initialize()
        do i = 1, 2
            call start(.true.)
            if (i==1) call fm%add(f0)
            if (i==2) call fm%add(f)
            call propagate_fm(fm,et,period,x0,xf,600.0_wp)
            h(:,i) = cross(xf(1:3),xf(4:6))
            e(:,i) = cross(xf(4:6),h(:,i))/body_earth%mu - unit(xf(1:3))
            h(:,i) = unit(h(:,i))
        end do
        call check(what//': orbit normal',h(:,2)-h(:,1),period*cross(omega,h(:,1)),1.0e-4_wp)
        call check(what//': periapsis',e(:,2)-e(:,1),period*cross(omega,e(:,1)),1.0e-4_wp)
    end subroutine check_precession

    function tilted_pole(et) result(rotmat)
        !! a body-fixed frame with a pole that isn't the ICRF z-axis
        real(wp),intent(in)     :: et
        real(wp),dimension(3,3) :: rotmat
        rotmat = matmul(rotation_matrix(z_axis,7.3e-5_wp*mod(et,86400.0_wp)),rotation_matrix(x_axis,0.7_wp))
    end function tilted_pole

    subroutine drag_tests()
        type(exponential_atmosphere_model) :: atm
        type(drag_force) :: f
        real(wp),dimension(3) :: r,vrel,zero3
        real(wp),dimension(3,3) :: dadv
        real(wp) :: h,rho,lon,lat
        zero3 = 0.0_wp

        ! sphere, not rotating:
        call atm%initialize(rho0=3.725e-3_wp,h0=400.0_wp,scale_height=58.515_wp,req=req)
        call f%initialize(cd=2.2_wp,area=10.0_wp,atmosphere=atm)
        call start(.false.); call fm%add(f)
        call fm%get_acc(et,rv,acc,ok)
        call exponential_atmosphere(norm2(rv(1:3))-req,3.725e-3_wp,400.0_wp,58.515_wp,rho)
        call drag_acceleration(rv(4:6),2.2_wp,10.0e-6_wp,mass,rho,a)
        call check('drag, sphere',acc,a,1.0e-14_wp)
        call check_partials('drag, sphere',fm,et,rv,0.5_wp,0.1_wp,1.0e-8_wp,1.0e-9_wp)

        ! ellipsoid, rotating:
        call atm%initialize(rho0=3.725e-3_wp,h0=400.0_wp,scale_height=58.515_wp,req=req,rpol=rpol)
        call f%initialize(cd=2.2_wp,area=10.0_wp,atmosphere=atm,omega=omega,icrf_to_body=icrf_to_iau_earth)
        call start(.false.); call fm%add(f)
        call fm%get_acc(et,rv,acc,ok)
        r = matmul(c,rv(1:3))
        call heikkinen(r,req,rpol,h,lon,lat)
        call exponential_atmosphere(h,3.725e-3_wp,400.0_wp,58.515_wp,rho)
        ! relative velocity is the velocity in the rotating frame:
        vrel = matmul(c,rv(4:6)) + matmul(icrf_to_iau_earth_dot(et),rv(1:3))
        call drag_acceleration(vrel,2.2_wp,10.0e-6_wp,mass,rho,a)
        call check('drag, ellipsoid',matmul(c,acc),a,1.0e-8_wp) ! (omega is not exactly the same as IAU_EARTH)
        call check_partials('drag, ellipsoid',fm,et,rv,0.5_wp,0.1_wp,1.0e-8_wp,1.0e-9_wp)
        ! exaggerate the rotation and the flattening:
        call atm%initialize(rho0=3.725e-3_wp,h0=400.0_wp,scale_height=1000.0_wp,req=req,rpol=5500.0_wp)
        call f%initialize(cd=2.2_wp,area=10.0_wp,atmosphere=atm,omega=20.0_wp*omega,icrf_to_body=icrf_to_iau_moon)
        call start(.false.); call fm%add(f)
        call check_partials('drag, fast rotation',fm,et,rv,10.0_wp,0.01_wp,1.0e-8_wp,1.0e-8_wp)

        ! zero relative velocity:
        call drag_acceleration(zero3,2.2_wp,1.0_wp,mass,1.0_wp,a,dadv=dadv)
        call check_true('drag at zero velocity',all(a==0.0_wp) .and. all(dadv==0.0_wp))
    end subroutine drag_tests

    subroutine srp_tests()
        type(solar_radiation_force) :: f
        real(wp),dimension(3) :: r_sun,u,w
        real(wp),dimension(3,3) :: dadr,dadr2
        real(wp),dimension(6) :: x
        real(wp) :: frac
        integer :: i
        real(wp),parameter :: et2 = et - 6.1e5_wp !! epoch near full moon [sec]
        integer,dimension(3),parameter :: models = [shadow_wertz,shadow_montenbruck_gill,shadow_nyx]
        character(len=3),dimension(3),parameter :: names = ['w  ','mg ','nyx']
        real(wp),dimension(3),parameter :: tols = [1.0e-7_wp,1.0e-7_wp,1.0e-7_wp]

        call eph%get_r(et,body_sun,body_earth,r_sun,ok)
        u = unit(r_sun)
        w = unit(cross(u,[0.3_wp,0.2_wp,0.9_wp]))

        ! sunlight:
        call f%initialize(cr=1.3_wp,area=20.0_wp)
        call start(.false.); call fm%add(f)
        call fm%get_acc(et,rv,acc,ok)
        a = solar_radiation_pressure(20.0_wp,1.3_wp,r_sun-rv(1:3),1.0_wp) / mass / 1000.0_wp
        call check('srp, sunlight',acc,a,1.0e-15_wp)
        call check_true('srp is away from the sun',dot_product(acc,r_sun)<0.0_wp)
        call check_partials('srp, sunlight',fm,et,rv,1.0e6_wp,0.1_wp,1.0e-10_wp,0.0_wp)

        ! penumbra:
        x = 0.0_wp
        x(1:3) = -7000.0_wp*u + 6375.0_wp*w
        do i = 1, 3
            call f%initialize(cr=1.3_wp,area=20.0_wp,eclipse_bodies=[body_earth],eclipse_radii=[req],&
                              shadow_model=models(i))
            call start(.false.); call fm%add(f)
            call fm%get_acc(et,x,acc,ok)
            frac = norm2(acc) / norm2(solar_radiation_pressure(20.0_wp,1.3_wp,r_sun-x(1:3),1.0_wp)/mass/1000.0_wp)
            call check_true('srp in penumbra',frac>0.1_wp .and. frac<0.9_wp)
            call check('srp, penumbra, '//names(i),[frac],&
                [get_sun_fraction(body_earth,req,f%rad_sun,eph,et,x,models(i),0.0_wp,use_geometric=.true.)],1.0e-10_wp)
            call check_partials('srp, penumbra, '//names(i),fm,et,x,0.1_wp,0.1_wp,tols(i),0.0_wp)
        end do

        ! without the shadow partials:
        call f%initialize(cr=1.3_wp,area=20.0_wp)
        call start(.false.); call fm%add(f)
        call fm%get_acc(et,x,a1,ok,dadr)
        call f%initialize(cr=1.3_wp,area=20.0_wp,eclipse_bodies=[body_earth],eclipse_radii=[req],&
                          shadow_partials=.false.)
        call check_true('default shadow model',f%shadow_model==shadow_montenbruck_gill)
        call start(.false.); call fm%add(f)
        call fm%get_acc(et,x,acc,ok,dadr2)
        call check('srp, no shadow partials',reshape(dadr2,[9]),&
                   reshape(dadr,[9])*norm2(acc)/norm2(a1),1.0e-14_wp)

        ! antumbra and umbra:
        call f%initialize(cr=1.3_wp,area=20.0_wp,eclipse_bodies=[body_earth],eclipse_radii=[req])
        call start(.false.); call fm%add(f)
        x(1:3) = -3.0e6_wp*u + 500.0_wp*w
        call check_partials('srp, antumbra',fm,et,x,1000.0_wp,0.1_wp,1.0e-9_wp,0.0_wp)
        x(1:3) = -7000.0_wp*u + 500.0_wp*w
        call fm%get_acc(et,x,acc,ok,dadr)
        call check_true('srp, umbra',ok .and. all(acc==0.0_wp) .and. all(dadr==0.0_wp))

        ! two eclipsing bodies (in the penumbra of both the earth and the moon).
        ! [near full moon. put the spacecraft near the Moon's shadow, and make the Earth big enough]
        call eph%get_r(et2,body_sun,body_earth,r_sun,ok)
        call eph%get_r(et2,body_moon,body_earth,w,ok)
        a = unit(r_sun-w)
        x(1:3) = w - 2000.0_wp*a + 1735.0_wp*unit(cross(a,[0.3_wp,0.2_wp,0.9_wp]))
        frac = sin(angle_between_vectors(-x(1:3),r_sun-x(1:3)))*norm2(x(1:3)) ! earth limb at the center of the sun
        call f%initialize(cr=1.3_wp,area=20.0_wp,eclipse_bodies=[body_earth,body_moon],&
                          eclipse_radii=[frac,1737.4_wp])
        ok = dot_product(x(1:3),r_sun)<0.0_wp
        call check_true('two eclipsing bodies: geometry',ok)
        call start(.false.); call fm%add(f)
        call fm%get_acc(et2,x,acc,ok)
        a = solar_radiation_pressure(20.0_wp,1.3_wp,r_sun-x(1:3),1.0_wp)/mass/1000.0_wp
        call solar_fraction_alt(r_sun-x(1:3),f%rad_sun,-x(1:3),frac,u(1))
        call solar_fraction_alt(r_sun-x(1:3),f%rad_sun,w-x(1:3),1737.4_wp,u(2))
        call check_true('two eclipsing bodies: fractions',all(u(1:2)>0.1_wp .and. u(1:2)<0.9_wp))
        ! the union of the two disks on the Sun. the bodies overlap each other there,
        ! so it's less than either fraction, and neither their product nor 1 minus the
        ! sum of the eclipsed fractions.
        call solar_fraction_multi(r_sun-x(1:3),f%rad_sun,reshape([-x(1:3),w-x(1:3)],[3,2]),&
                                  [frac,1737.4_wp],u(3))
        call check_true('two eclipsing bodies: overlap',u(3)<minval(u(1:2)) .and. &
                        u(3)>u(1)+u(2)-1.0_wp+1.0e-3_wp .and. abs(u(3)-u(1)*u(2))>1.0e-3_wp)
        call check('srp, two eclipsing bodies',acc,u(3)*a,1.0e-10_wp)
        call check_partials('srp, two eclipsing bodies',fm,et2,x,0.1_wp,0.1_wp,1.0e-6_wp,0.0_wp)
        ! the same with the spherical (Wertz) model
        call f%initialize(cr=1.3_wp,area=20.0_wp,eclipse_bodies=[body_earth,body_moon],&
                          eclipse_radii=[frac,1737.4_wp],shadow_model=shadow_wertz)
        call start(.false.); call fm%add(f)
        call fm%get_acc(et2,x,acc,ok)
        call solar_fraction_multi_wertz(r_sun-x(1:3),f%rad_sun,reshape([-x(1:3),w-x(1:3)],[3,2]),&
                                        [frac,1737.4_wp],u(1))
        call check_true('two eclipsing bodies, wertz: close to mg',abs(u(1)-u(3))<1.0e-4_wp)
        call check('srp, two eclipsing bodies, wertz',acc,u(1)*a,1.0e-10_wp)
        call check_partials('srp, two eclipsing bodies, wertz',fm,et2,x,0.1_wp,0.1_wp,1.0e-6_wp,0.0_wp)
    end subroutine srp_tests

    subroutine build_all(fmod)
        !! a force model with everything
        type(force_model_class),intent(out) :: fmod
        type(geopotential_model_pines) :: pines
        type(geopotential_force) :: geopot
        type(third_body_force) :: sun,moon
        type(exponential_atmosphere_model) :: atm
        type(drag_force) :: drag
        type(solar_radiation_force) :: srp
        type(velocity_force) :: thrust

        call pines%initialize(gravfile,8,8,ok)
        call check_true('read gravity file',ok)
        call geopot%initialize(pines,ok,icrf_to_body=icrf_to_iau_earth)
        call check_true('geopotential initialize',ok)
        call sun%initialize(body_sun)
        call moon%initialize(body_moon)
        call atm%initialize(rho0=3.725e-3_wp,h0=400.0_wp,scale_height=58.515_wp,req=req,rpol=rpol)
        call drag%initialize(cd=2.2_wp,area=10.0_wp,atmosphere=atm,omega=omega,icrf_to_body=icrf_to_iau_earth)
        call srp%initialize(cr=1.3_wp,area=10.0_wp,eclipse_bodies=[body_earth],eclipse_radii=[req])
        thrust%thrust = 1.0e-4_wp

        call fmod%initialize(body_earth,eph=eph,mass=mass)
        call fmod%add(geopot)
        call fmod%add(sun)
        call fmod%add(moon)
        call fmod%add(drag)
        call fmod%add(srp)
        call fmod%add(thrust)
    end subroutine build_all

    subroutine combined_tests()
        type(force_model_class) :: fm2
        real(wp),dimension(:,:),allocatable :: contributions
        real(wp),dimension(3,3) :: dadr,dadv,dadr1,dadv1
        real(wp),dimension(6) :: xdot
        integer :: i,j

        call build_all(fm)
        call check_true('number of forces',size(fm%forces)==6)
        call check_partials('all forces',fm,et,rv,5.0_wp,0.1_wp,1.0e-9_wp,1.0e-8_wp)

        call fm%get_acc(et,rv,acc,ok,dadr,dadv,contributions=contributions)
        call check('sum of contributions',sum(contributions,dim=2),acc,1.0e-15_wp)
        call check_true('contributions',all(shape(contributions)==[3,6]) .and. all(norm2(contributions,dim=1)>0.0_wp))

        ! one partial at a time:
        call fm%get_acc(et,rv,a,ok,dadr=dadr1)
        call fm%get_acc(et,rv,a,ok,dadv=dadv1)
        call check_true('one partial at a time',all(dadr==dadr1) .and. all(dadv==dadv1))

        ! one force at a time:
        a1 = 0.0_wp
        do i = 1, 6
            do j = 1, 6
                fm%forces(j)%f%enabled = i==j
            end do
            call fm%get_acc(et,rv,a,ok)
            call check_true('enabled',ok .and. all(a==contributions(:,i)))
            a1 = a1 + a
        end do
        call check('sum of enabled forces',a1,acc,1.0e-15_wp)

        ! change the options of a force after it was added:
        do j = 1, 6
            fm%forces(j)%f%enabled = j==4
        end do
        select type (f => fm%forces(4)%f)
        type is (drag_force)
            f%cd = 2.0_wp*f%cd
        class default
            error stop 'test failed: wrong type'
        end select
        call fm%get_acc(et,rv,a,ok)
        call check('change Cd',a,2.0_wp*contributions(:,4),1.0e-15_wp)

        ! a different mass:
        call fm%get_acc(et,rv,a,ok,mass=2.0_wp*mass)
        call check('change mass',a,contributions(:,4),1.0e-15_wp)
        call fm%derivs(et,rv,xdot,ok,mass=2.0_wp*mass)
        call check('change mass (derivs)',xdot,[rv(4:6),a],0.0_wp)

        ! a copy is independent of the original:
        call build_all(fm)
        fm2 = fm
        fm2%forces(1)%f%enabled = .false.
        call fm%get_acc(et,rv,a,ok)
        call check('copied force model',a,acc,0.0_wp)
        call fm%destroy()
        call fm2%get_acc(et,rv,a,ok)
        call check('copied force model',a,sum(contributions(:,2:),dim=2),1.0e-12_wp)
        call fm%get_acc(et,rv,a,ok)
        call check_true('no forces',ok .and. all(a==0.0_wp))
    end subroutine combined_tests

    subroutine build_maneuver(burn,frame)
        !! a maneuver with all of the parameters
        type(maneuver_force),intent(out) :: burn
        type(maneuver_frame),intent(in)  :: frame
        type(constant_thrust_engine) :: engine
        type(quadratic_control_law)  :: control
        call engine%initialize(thrust=400.0_wp,isp=320.0_wp)
        call control%initialize(t0=et-100.0_wp,alpha0=0.4_wp,beta0=-0.3_wp,alphadot=1.0e-3_wp,&
                                betadot=2.0e-3_wp,alphaddot=-2.0e-6_wp,betaddot=3.0e-6_wp)
        call burn%initialize(engine,control,frame)
    end subroutine build_maneuver

    subroutine maneuver_tests()
        type(constant_thrust_engine) :: engine
        type(variable_engine)        :: engine2
        type(quadratic_control_law)  :: control
        type(fixed_control_law)      :: fixed
        type(maneuver_force) :: burn
        type(maneuver_frame) :: frame
        type(velocity_force) :: thrust
        real(wp),dimension(3,3) :: rot,dadr,dadv
        real(wp),dimension(7) :: dmdot
        real(wp),dimension(6) :: rvb,rv_moon
        real(wp),dimension(3) :: u,w,r,v
        real(wp) :: alpha,beta,mdot
        integer :: i

        ! control law, 200 sec after t0:
        call control%initialize(t0=et-200.0_wp,alpha0=0.1_wp,beta0=0.2_wp,alphadot=1.0e-3_wp,&
                                betadot=2.0e-3_wp,alphaddot=1.0e-5_wp,betaddot=-3.0e-5_wp)
        call control%get_angles(et,alpha,beta)
        call check('control law angles',[alpha,beta],[0.1_wp+0.2_wp+0.2_wp,0.2_wp+0.4_wp-0.6_wp],1.0e-14_wp)
        call control%get_direction(et,u,ok)
        call check('control law direction',u,[cos(alpha)*cos(beta),sin(alpha)*cos(beta),sin(beta)],1.0e-15_wp)
        call control%initialize(t0=et,beta0=halfpi)
        call control%get_direction(et,u,ok)
        call check('control law: +90 deg declination',u,[0.0_wp,0.0_wp,1.0_wp],1.0e-15_wp)

        ! all the frames, using the earth and moon:
        call eph%get_rv(et,body_moon,body_earth,rvb,ok)
        rv_moon = rvb + [1500.0_wp,-900.0_wp,700.0_wp,0.6_wp,1.1_wp,-0.8_wp]
        call check_true('frame name',frame%name()=='J2000')
        do i = 0, 7
            frame = maneuver_frame(merge(body_earth,body_moon,i<4),mod(i,4))
            call build_maneuver(burn,frame)
            call start(.false.); call fm%add(burn)
            associate (x => merge(rv,rv_moon,i<4))
                call fm%get_acc(et,x,acc,ok)
                call check_true('maneuver status',ok)
                r = x(1:3); v = x(4:6)
                if (i>=4) then
                    r = r - rvb(1:3); v = v - rvb(4:6)
                end if
                select case (mod(i,4))
                case(0); rot = identity_3x3
                case(1); call from_lvlh_to_ijk(0.0_wp,r,v,c=rot)
                case(2); call from_rsw_to_ijk( 0.0_wp,r,v,c=rot)
                case(3); call from_vuw_to_ijk( 0.0_wp,r,v,c=rot)
                end select
                call burn%control_law%get_direction(et,u,ok)
                call check(frame%name(),acc,400.0_wp/mass/1000.0_wp*matmul(rot,u),1.0e-15_wp)
                call check_partials(frame%name(),fm,et,x,merge(10.0_wp,2.0_wp,i<4),&
                                    merge(0.01_wp,0.002_wp,i<4),1.0e-9_wp,1.0e-9_wp)
                call check_param_partials(frame%name(),x)
            end associate
        end do
        call check_true('maneuver name',fm%forces(1)%f%name=='maneuver (J2000-Moon-VUW)')

        ! along the velocity vector:
        call engine%initialize(thrust=400.0_wp,isp=320.0_wp)
        call control%initialize(t0=et)
        call burn%initialize(engine,control,maneuver_frame(body_earth,vuw_axes))
        call start(.false.); call fm%add(burn)
        call fm%get_acc(et,rv,acc,ok,dadr,dadv,mdot=mdot,dmdot=dmdot)
        call check('thrust along the velocity',acc,0.4_wp/mass*unit(rv(4:6)),1.0e-15_wp)
        call check('mass rate',[mdot],[-400.0_wp/(9.80665_wp*320.0_wp)],1.0e-15_wp)
        call check_true('mass rate partials',all(dmdot==0.0_wp))
        thrust%thrust = 0.4_wp
        call start(.false.); call fm%add(thrust)
        call fm%get_acc(et,rv,a,ok,mdot=mdot)
        call check('thrust along the velocity',acc,a,1.0e-15_wp)
        call check_true('no mass rate',mdot==0.0_wp)

        ! the velocity direction for a circular orbit in the other frames:
        r = [7000.0_wp,0.0_wp,0.0_wp]; v = [0.0_wp,4.5_wp,6.0_wp]
        call burn%initialize(engine,control,maneuver_frame(body_earth,lvlh_axes))
        call start(.false.); call fm%add(burn)
        call fm%get_acc(et,[r,v],acc,ok)
        call check('circular orbit, lvlh',acc,0.4_wp/mass*unit(v),1.0e-15_wp)
        call control%initialize(t0=et,alpha0=halfpi)
        call burn%initialize(engine,control,maneuver_frame(body_earth,rsw_axes))
        call start(.false.); call fm%add(burn)
        call fm%get_acc(et,[r,v],acc,ok)
        call check('circular orbit, rsw',acc,0.4_wp/mass*unit(v),1.0e-15_wp)

        ! user-defined engine and control law, with no parameters:
        call burn%initialize(engine2,fixed,maneuver_frame(body_earth,lvlh_axes))
        call start(.true.); call fm%add(burn)
        call check_true('no parameters',fm%n_params()==0)
        call fm%get_acc(et,rv,acc,ok,mdot=mdot)
        call fixed%get_direction(et,u,ok)
        call burn%frame%rotate(et,rv,body_earth,fm%eph,u,w,ok)
        a = 100.0_wp*(7000.0_wp/norm2(rv(1:3)))**2 + 3.0_wp*rv(4) + 0.1_wp*mass ! thrust
        call check('user-defined engine',acc,-body_earth%mu*rv(1:3)/norm2(rv(1:3))**3 + &
                                         a(1)/mass/1000.0_wp*w,1.0e-14_wp)
        call check('user-defined engine, mass rate',[mdot],[-1.0e-3_wp*a(1)-1.0e-6_wp*a(1)**2],1.0e-14_wp)
        call start(.false.); call fm%add(burn)
        call check_partials('user-defined engine',fm,et,rv,10.0_wp,0.01_wp,1.0e-9_wp,1.0e-9_wp)
        call check_mass_rate_partials()
        call check_derivs_partials()
    end subroutine maneuver_tests

    subroutine check_mass_rate_partials()
        !! compare the partials of the mass rate to finite differences
        real(wp),dimension(3),parameter :: coeffs = [45.0_wp,-9.0_wp,1.0_wp]/60.0_wp
        real(wp),dimension(7) :: dmdot,fd,x,h
        real(wp) :: mdot,mp,mm
        integer :: i,k
        call fm%get_acc(et,rv,acc,ok,mdot=mdot,dmdot=dmdot)
        h = [10.0_wp,10.0_wp,10.0_wp,0.01_wp,0.01_wp,0.01_wp,1.0_wp]
        fd = 0.0_wp
        do i = 1, 7
            do k = 1, 3
                x = [rv,mass]; x(i) = x(i) + k*h(i)
                call fm%get_acc(et,x(1:6),a,ok,mass=x(7),mdot=mp)
                x = [rv,mass]; x(i) = x(i) - k*h(i)
                call fm%get_acc(et,x(1:6),a,ok,mass=x(7),mdot=mm)
                fd(i) = fd(i) + coeffs(k)*(mp-mm)/h(i)
            end do
        end do
        do i = 1, 7, 3 ! position, velocity, mass
            k = min(i+2,7)
            call check('partials of the mass rate',dmdot(i:k),fd(i:k),1.0e-10_wp)
        end do
    end subroutine check_mass_rate_partials

    subroutine check_derivs_partials()
        !! compare the derivative of the 7x7 STM (when it is the identity matrix, this is the
        !! partials of the state derivative) to finite differences
        real(wp),dimension(3),parameter :: coeffs = [45.0_wp,-9.0_wp,1.0_wp]/60.0_wp
        real(wp),dimension(7),parameter :: h = [10.0_wp,10.0_wp,10.0_wp,0.01_wp,0.01_wp,0.01_wp,1.0_wp]
        real(wp),dimension(56) :: x0,xdot
        real(wp),dimension(7,7) :: a,fd
        real(wp),dimension(7) :: x,xp,xm
        integer :: i,k
        x0 = 0.0_wp
        x0(1:7) = [rv,mass]
        fd = 0.0_wp
        do i = 1, 7
            x0(7+(i-1)*7+i) = 1.0_wp
            do k = 1, 3
                x = x0(1:7); x(i) = x(i) + k*h(i)
                call fm%derivs(et,x,xp,ok); call check_true('derivs status',ok)
                x = x0(1:7); x(i) = x(i) - k*h(i)
                call fm%derivs(et,x,xm,ok); call check_true('derivs status',ok)
                fd(:,i) = fd(:,i) + coeffs(k)*(xp-xm)/h(i)
            end do
        end do
        call fm%derivs(et,x0,xdot,ok)
        call check_true('derivs status',ok)
        a = reshape(xdot(8:56),[7,7])
        ! (compare the rows separately, since they have different units)
        do i = 1, 7
            call check('derivs: position partials',a(i,1:3),fd(i,1:3),1.0e-8_wp)
            call check('derivs: velocity partials',a(i,4:6),fd(i,4:6),1.0e-8_wp)
            call check('derivs: mass partials',a(i,7:7),fd(i,7:7),1.0e-8_wp)
        end do
    end subroutine check_derivs_partials

    subroutine perturb(fmod,i,iparam,dp)
        !! change one of the parameters of a maneuver that uses
        !! [[quadratic_control_law]] and [[constant_thrust_engine]]
        type(force_model_class),intent(inout) :: fmod
        integer,intent(in)  :: i      !! index of the maneuver in the list of forces
        integer,intent(in)  :: iparam !! parameter number
        real(wp),intent(in) :: dp     !! amount to add to it
        select type (f => fmod%forces(i)%f)
        type is (maneuver_force)
            select type (c => f%control_law)
            type is (quadratic_control_law)
                select case (iparam)
                case(1); c%t0        = c%t0        + dp
                case(2); c%alpha0    = c%alpha0    + dp
                case(3); c%alphadot  = c%alphadot  + dp
                case(4); c%alphaddot = c%alphaddot + dp
                case(5); c%beta0     = c%beta0     + dp
                case(6); c%betadot   = c%betadot   + dp
                case(7); c%betaddot  = c%betaddot  + dp
                end select
            end select
            select type (e => f%engine)
            type is (constant_thrust_engine)
                select case (iparam)
                case(8); e%thrust = e%thrust + dp
                case(9); e%isp    = e%isp    + dp
                end select
            end select
        class default
            error stop 'test failed: not a maneuver'
        end select
    end subroutine perturb

    subroutine check_param_partials(what,x)
        !! compare the parameter partials for one maneuver to finite differences
        character(len=*),intent(in) :: what
        real(wp),dimension(6),intent(in) :: x
        real(wp),dimension(3),parameter :: coeffs = [45.0_wp,-9.0_wp,1.0_wp]/60.0_wp
        real(wp),dimension(9),parameter :: h = [4.0_wp,1.0e-2_wp,1.0e-4_wp,1.0e-6_wp,1.0e-2_wp,&
                                                1.0e-4_wp,1.0e-6_wp,1.0_wp,1.0_wp] !! steps
        character(len=1),dimension(9),parameter :: num = ['1','2','3','4','5','6','7','8','9']
        type(force_model_class) :: fp,fmm
        real(wp),dimension(3,9) :: dadp
        real(wp),dimension(9) :: dmdotdp
        real(wp),dimension(3) :: ap,am
        real(wp),dimension(4) :: fd
        real(wp) :: mp,mm
        integer :: i,k
        call check_true('number of parameters',fm%n_params()==9)
        call fm%get_param_partials(et,x,dadp,dmdotdp,ok)
        call check_true('parameter partials status',ok)
        do i = 1, 9
            fd = 0.0_wp
            do k = 1, 3
                fp  = fm; call perturb(fp, 1,i, k*h(i))
                fmm = fm; call perturb(fmm,1,i,-k*h(i))
                call fp%get_acc( et,x,ap,ok,mdot=mp)
                call fmm%get_acc(et,x,am,ok,mdot=mm)
                fd = fd + coeffs(k)*([ap,mp]-[am,mm])/h(i)
            end do
            call check(what//': da/dp'//num(i),dadp(:,i),fd(1:3),1.0e-9_wp)
            call check(what//': dmdot/dp'//num(i),dmdotdp(i:i),fd(4:4),1.0e-9_wp)
        end do
    end subroutine check_param_partials

    subroutine maneuver_propagation_tests()
        !! compare to the rocket equation
        type(constant_thrust_engine) :: engine
        type(quadratic_control_law)  :: control
        type(maneuver_force) :: burn
        real(wp),dimension(7) :: x0,xf
        real(wp),dimension(6) :: x6
        real(wp),dimension(3) :: u
        real(wp) :: mf,ve,mdot,dr
        real(wp),parameter :: dt = 600.0_wp

        ! constant inertial direction, with no gravity:
        call engine%initialize(thrust=1000.0_wp,isp=300.0_wp)
        call control%initialize(t0=et,alpha0=0.5_wp,beta0=0.6_wp)
        call burn%initialize(engine,control,maneuver_frame(body_earth,inertial_axes))
        call start(.false.); call fm%add(burn)
        x0 = [rv,mass]
        call propagate_fm(fm,et,dt,x0,xf,60.0_wp)
        call control%get_direction(et,u,ok)
        ve   = 300.0_wp*9.80665_wp/1000.0_wp ! exhaust velocity [km/s]
        mdot = 1.0_wp/ve
        mf   = mass - mdot*dt
        dr   = ve*(dt - (mf/mdot)*log(mass/mf))
        call check('rocket equation: mass',xf(7:7),[mf],1.0e-13_wp)
        call check('rocket equation: velocity',xf(4:6)-rv(4:6),ve*log(mass/mf)*u,1.0e-11_wp)
        call check('rocket equation: position',xf(1:3)-rv(1:3)-rv(4:6)*dt,dr*u,1.0e-9_wp)

        ! the mass is constant if it isn't in the state:
        call propagate_fm(fm,et,dt,x0(1:6),x6,60.0_wp)
        call check('constant mass',x6(4:6)-rv(4:6),1.0_wp/mass*dt*u,1.0e-11_wp)

        ! with the maneuver disabled:
        fm%forces(1)%f%enabled = .false.
        call propagate_fm(fm,et,dt,x0,xf,60.0_wp)
        call check('no maneuver',xf,[rv(1:3)+rv(4:6)*dt,rv(4:6),mass],1.0e-13_wp)
    end subroutine maneuver_propagation_tests

    subroutine propagate_burns(fmod,x0,xf,times)
        !! burn 1, coast, and then burn 2. The maneuvers are forces 7 and 8.
        !! If `x0` includes the segment time partials, they are also computed.
        type(force_model_class),intent(inout) :: fmod
        real(wp),dimension(:),intent(in) :: x0
        real(wp),dimension(size(x0)),intent(out) :: xf
        real(wp),dimension(4),intent(in),optional :: times !! segment times [sec from `et`]
        real(wp),dimension(4) :: t
        real(wp),dimension(size(x0)) :: x
        logical :: time_partials
        integer :: i
        t = segment_times
        if (present(times)) t = times
        time_partials = size(x0)>56+7*fmod%n_params()
        x = x0
        do i = 1, 3
            fmod%forces(7)%f%enabled = i==1
            fmod%forces(8)%f%enabled = i==3
            if (time_partials) then
                call fmod%start_segment(et+t(i),x,i,ok)
                call check_true('start_segment',ok)
            end if
            call propagate_fm(fmod,et+t(i),t(i+1)-t(i),x,xf,30.0_wp)
            x = xf
            if (time_partials) then
                call fmod%end_segment(et+t(i+1),x,i+1,ok)
                call check_true('end_segment',ok)
            end if
        end do
        xf = x
    end subroutine propagate_burns

    subroutine maneuver_sensitivity_tests()
        !! compare the 7x7 STM, the parameter partials, and the segment time partials to finite
        !! differences of a trajectory with two maneuvers, and all the other forces.
        integer,parameter :: np = 18 !! number of parameters
        integer,parameter :: nt = 4  !! number of segment times
        real(wp),dimension(56+7*(np+nt)) :: x0,xf
        real(wp),dimension(56+7*np) :: xfp
        real(wp),dimension(56) :: xf56
        real(wp),dimension(7)  :: x,xp,xm,total
        real(wp),dimension(7,7+np+nt) :: partials,fd
        real(wp),dimension(4) :: t
        real(wp),dimension(3),parameter :: coeffs = [45.0_wp,-9.0_wp,1.0_wp]/60.0_wp
        real(wp),dimension(7),parameter :: h = [1.0_wp,1.0_wp,1.0_wp,1.0e-3_wp,1.0e-3_wp,1.0e-3_wp,0.5_wp]
        real(wp),dimension(9),parameter :: hp = [2.0_wp,1.0e-2_wp,1.0e-5_wp,3.0e-8_wp,1.0e-2_wp,&
                                                 1.0e-5_wp,3.0e-8_wp,1.0_wp,1.0_wp]
        real(wp),parameter :: ht = 1.0_wp !! step for the segment times [sec]
        type(maneuver_force) :: burn1,burn2
        type(force_model_class) :: fp
        character(len=5) :: str
        integer :: i,k,m

        call build_all(fm)
        fm%forces(5)%f%enabled = .false. ! (srp, since the integrator isn't stopped at the shadow crossings)
        call build_maneuver(burn1,maneuver_frame(body_earth,lvlh_axes))
        call build_maneuver(burn2,maneuver_frame(body_moon,vuw_axes))
        call fm%add(burn1)
        call fm%add(burn2)
        call check_true('two maneuvers',fm%n_params()==np)

        x0 = 0.0_wp
        x0(1:7) = [rv(1:5),1.6_wp,mass]
        do i = 1, 7
            x0(7+(i-1)*7+i) = 1.0_wp
        end do
        call propagate_burns(fm,x0,xf)
        call propagate_burns(fm,x0(1:7),x)
        call check('state with and without the partials',xf(1:7),x,1.0e-11_wp)
        call propagate_burns(fm,x0(1:56),xf56)
        call check('stm with and without the parameters',xf(1:56),xf56,1.0e-10_wp)
        call propagate_burns(fm,x0(1:56+7*np),xfp)
        call check('partials with and without the times',xf(1:56+7*np),xfp,1.0e-10_wp)
        partials = reshape(xf(8:),[7,7+np+nt])

        fd = 0.0_wp
        do i = 1, 7+np+nt
            do k = 1, 3
                if (i<=7) then
                    x = x0(1:7); x(i) = x(i) + k*h(i)
                    call propagate_burns(fm,x,xp)
                    x = x0(1:7); x(i) = x(i) - k*h(i)
                    call propagate_burns(fm,x,xm)
                    fd(:,i) = fd(:,i) + coeffs(k)*(xp-xm)/h(i)
                else if (i<=7+np) then
                    m = mod(i-8,9) + 1 ! parameter number in the maneuver
                    fp = fm; call perturb(fp,7+(i-8)/9,m,k*hp(m))
                    call propagate_burns(fp,x0(1:7),xp)
                    fp = fm; call perturb(fp,7+(i-8)/9,m,-k*hp(m))
                    call propagate_burns(fp,x0(1:7),xm)
                    fd(:,i) = fd(:,i) + coeffs(k)*(xp-xm)/hp(m)
                else
                    m = i - 7 - np ! segment time number
                    t = segment_times; t(m) = t(m) + k*ht
                    call propagate_burns(fm,x0(1:7),xp,times=t)
                    t = segment_times; t(m) = t(m) - k*ht
                    call propagate_burns(fm,x0(1:7),xm,times=t)
                    fd(:,i) = fd(:,i) + coeffs(k)*(xp-xm)/ht
                end if
            end do
            write(str,'(I0)') i
            call check('sensitivity: dr/dx '//str,partials(1:3,i),fd(1:3,i),1.0e-8_wp)
            call check('sensitivity: dv/dx '//str,partials(4:6,i),fd(4:6,i),1.0e-8_wp)
            call check('sensitivity: dm/dx '//str,partials(7:7,i),fd(7:7,i),1.0e-8_wp,abs_tol=1.0e-9_wp)
        end do

        ! move the second maneuver, without changing the duration or the control law
        ! relative to the start time:
        associate (d => partials(:,7+np+1:), s => partials(:,8:7+np))
            total = d(:,3) + d(:,4) + s(:,10)
        end associate
        x = 0.0_wp
        do k = 1, 3
            t = segment_times; t(3:4) = t(3:4) + k*ht
            fp = fm; call perturb(fp,8,1,k*ht)
            call propagate_burns(fp,x0(1:7),xp,times=t)
            t = segment_times; t(3:4) = t(3:4) - k*ht
            fp = fm; call perturb(fp,8,1,-k*ht)
            call propagate_burns(fp,x0(1:7),xm,times=t)
            x = x + coeffs(k)*(xp-xm)/ht
        end do
        call check('move a maneuver: dr/dt',total(1:3),x(1:3),1.0e-8_wp)
        call check('move a maneuver: dv/dt',total(4:6),x(4:6),1.0e-8_wp)
        call check('move a maneuver: dm/dt',total(7:7),x(7:7),0.0_wp,abs_tol=1.0e-9_wp)
    end subroutine maneuver_sensitivity_tests

    subroutine segment_time_tests()
        !! segment times for a coast, with forces that are functions of time
        real(wp),dimension(56+7*3) :: x0,x,xf
        real(wp),dimension(42) :: xbad
        real(wp),dimension(7) :: x1,xp,xm,fd
        real(wp),dimension(7,3) :: d
        real(wp),dimension(3),parameter :: coeffs = [45.0_wp,-9.0_wp,1.0_wp]/60.0_wp
        type(zonal_gravity_force) :: zonal
        type(third_body_force) :: moon
        integer :: i,k
        real(wp),parameter :: dt = 4000.0_wp, h = 5.0_wp

        ! exaggerate the time dependence:
        call zonal%initialize(body_earth%mu,req,0.1_wp,0.1_wp,0.1_wp,icrf_to_body=fast_rotation)
        call moon%initialize(body_moon)
        call start(.false.); call fm%add(zonal); call fm%add(moon)
        call check_true('no parameters',fm%n_params()==0)

        x0 = 0.0_wp
        x0(1:7) = [12000.0_wp,-9000.0_wp,5000.0_wp,2.0_wp,3.5_wp,2.5_wp,mass]
        do i = 1, 7
            x0(7+(i-1)*7+i) = 1.0_wp
        end do
        x = x0
        do i = 1, 2
            call fm%start_segment(et+(i-1)*dt/2.0_wp,x,i,ok);   call check_true('start_segment',ok)
            call propagate_fm(fm,et+(i-1)*dt/2.0_wp,dt/2.0_wp,x,xf,60.0_wp)
            x = xf
            call fm%end_segment(et+i*dt/2.0_wp,x,i+1,ok); call check_true('end_segment',ok)
        end do
        d = reshape(x(57:),[7,3])

        ! nothing happens at the time in the middle:
        call check('coast: middle time',d(1:6,2),[(0.0_wp,i=1,6)],1.0e-9_wp)

        ! the start time, the end time, and both (a change in the epoch):
        do i = 1, 3
            fd = 0.0_wp
            do k = 1, 3
                x1 = x0(1:7)
                call propagate_fm(fm,et+k*h*merge(0,1,i==2),dt+k*h*merge(-1,merge(1,0,i==2),i==1),x1,xp,60.0_wp)
                call propagate_fm(fm,et-k*h*merge(0,1,i==2),dt-k*h*merge(-1,merge(1,0,i==2),i==1),x1,xm,60.0_wp)
                fd = fd + coeffs(k)*(xp-xm)/h
            end do
            select case (i)
            case(1); x1 = d(:,1)
            case(2); x1 = d(:,3)
            case(3); x1 = d(:,1) + d(:,3)
            end select
            call check('coast: dr/dt',x1(1:3),fd(1:3),1.0e-8_wp)
            call check('coast: dv/dt',x1(4:6),fd(4:6),1.0e-8_wp)
        end do
        call check_true('coast: the epoch matters',norm2(x1(1:3))>0.01_wp*norm2(d(1:3,3)))
        call check_true('coast: mass',all(d(7,:)==0.0_wp))

        ! errors:
        x = x0
        call fm%start_segment(et,x,0,ok);       call check_true('invalid time number',.not. ok)
        call fm%end_segment(et,x,4,ok);         call check_true('invalid time number',.not. ok)
        call fm%start_segment(et,x(1:56),1,ok); call check_true('no time partials',.not. ok)
        call fm%start_segment(et,x(1:76),1,ok); call check_true('invalid size',.not. ok)
        xbad = 1.0_wp
        call fm%start_segment(et,xbad,1,ok);    call check_true('invalid size',.not. ok)
        call fm%derivs(et,x(1:76),xf(1:76),ok); call check_true('derivs: invalid size',.not. ok)
        nullify(fm%eph)
        call fm%start_segment(et,x,1,ok);       call check_true('no ephemeris',.not. ok)
        call check_true('x is not changed after an error',all(x==x0))
        write(*,*) 'segment time error tests passed'
    end subroutine segment_time_tests

    subroutine maneuver_error_tests()
        type(constant_thrust_engine) :: engine
        type(bad_engine)             :: engine2
        type(quadratic_control_law)  :: control
        type(fixed_control_law)      :: fixed
        type(maneuver_force)         :: burn,not_initialized
        real(wp),dimension(:,:),allocatable :: dadp
        real(wp),dimension(:),allocatable   :: dmdotdp
        real(wp),dimension(6) :: x
        real(wp),dimension(7) :: x7,xdot7
        real(wp),dimension(63) :: x63,xdot63
        integer :: i

        call engine%initialize(thrust=400.0_wp,isp=320.0_wp)
        call control%initialize(t0=et)
        call expect_failure(not_initialized,'maneuver not initialized')
        call build_maneuver(burn,maneuver_frame(body_earth,lvlh_axes))
        call expect_failure(burn,'maneuver: no mass',no_mass=.true.)
        call check_param_failure()
        burn%frame%axes = 4
        call expect_failure(burn,'maneuver: invalid axes')
        call check_param_failure()
        call check_true('invalid frame name',burn%frame%name()=='J2000-Earth-INVALID')
        burn%frame = maneuver_frame(body_moon,lvlh_axes)
        call expect_failure(burn,'maneuver: no ephemeris',no_eph=.true.)
        burn%frame = maneuver_frame(body_mars,lvlh_axes)
        call expect_failure(burn,'maneuver: body not in the ephemeris')
        call engine%initialize(thrust=400.0_wp,isp=0.0_wp)
        call burn%initialize(engine,control,maneuver_frame(body_earth,lvlh_axes))
        call expect_failure(burn,'maneuver: zero isp')
        call check_param_failure()
        call fm%derivs(et,[rv,mass],xdot7,ok)
        call check_true('maneuver: derivs',.not. ok .and. all(xdot7==0.0_wp))
        call engine%initialize(thrust=-1.0_wp,isp=320.0_wp)
        call burn%initialize(engine,control,maneuver_frame(body_earth,lvlh_axes))
        call expect_failure(burn,'maneuver: negative thrust')
        call engine%initialize(thrust=400.0_wp,isp=320.0_wp)
        fixed%fail = .true.
        call burn%initialize(engine,fixed,maneuver_frame(body_earth,lvlh_axes))
        call expect_failure(burn,'maneuver: control law failure')
        call check_param_failure()

        ! the partials fail, but not the acceleration:
        call engine2%initialize(thrust=400.0_wp,isp=320.0_wp)
        call burn%initialize(engine2,control,maneuver_frame(body_earth,lvlh_axes))
        call start(.false.); call fm%add(burn)
        call fm%get_acc(et,rv,acc,ok)
        call check_true('bad engine: acceleration',ok)
        call check_param_failure()
        call check_true('bad engine: error message',&
            fm%error_message=='Error computing parameter partials: maneuver (J2000-Earth-LVLH)')

        ! radial velocity:
        x = [rv(1:3),0.001_wp*rv(1:3)]
        x(1:3) = [7000.0_wp,0.0_wp,0.0_wp]; x(4:6) = [1.0_wp,0.0_wp,0.0_wp]
        do i = inertial_axes, vuw_axes
            call build_maneuver(burn,maneuver_frame(body_earth,i))
            call start(.false.); call fm%add(burn)
            call fm%get_acc(et,x,acc,ok)
            call check_true('maneuver: radial velocity',ok .eqv. i==inertial_axes)
        end do

        ! the mass is in the state, so the one in the class isn't used:
        fm%mass = 0.0_wp
        x7 = [rv,mass]
        call fm%derivs(et,x7,xdot7,ok)
        call check_true('mass in the state',ok .and. xdot7(7)<0.0_wp)
        x7(7) = 0.0_wp
        fm%mass = mass
        call fm%derivs(et,x7,xdot7,ok)
        call check_true('zero mass in the state',.not. ok .and. all(xdot7==0.0_wp))

        ! wrong sizes:
        call start(.true.); call fm%add(burn)
        allocate(dadp(3,7),dmdotdp(7))
        call fm%get_param_partials(et,rv,dadp,dmdotdp,ok)
        call check_true('wrong number of parameters',.not. ok)
        x63      = 0.0_wp
        x63(1:7) = [rv,mass]
        call fm%derivs(et,x63,xdot63,ok) ! room for only one of the parameters
        call check_true('derivs: wrong number of parameters',.not. ok .and. all(xdot63==0.0_wp))
        call start(.true.)
        call fm%get_param_partials(et,rv,dadp(:,1:0),dmdotdp(1:0),ok)
        call check_true('no parameters',ok)
        write(*,*) 'maneuver error tests passed'
    end subroutine maneuver_error_tests

    subroutine check_param_failure()
        !! for the current force model
        real(wp),dimension(3,fm%n_params()) :: p
        real(wp),dimension(fm%n_params()) :: q
        call fm%get_param_partials(et,rv,p,q,ok)
        call check_true('parameter partials failure',.not. ok .and. all(p==0.0_wp) .and. all(q==0.0_wp))
    end subroutine check_param_failure

    subroutine error_tests()
        type(zonal_gravity_force) :: zonal
        type(third_body_force) :: moon,earth,mars
        type(drag_force) :: drag,drag2
        type(exponential_atmosphere_model) :: atm
        type(failed_atmosphere) :: bad_atm
        type(relativistic_force) :: rel
        type(solar_radiation_force) :: srp
        real(wp),dimension(3,3) :: dadr,dadv
        real(wp),dimension(:,:),allocatable :: contributions
        real(wp),dimension(6) :: x,xdot
        real(wp),dimension(42) :: xdot42

        call zonal%initialize(body_earth%mu,req,j2)
        call start(.true.)
        call fm%add(zonal,ok)
        call check_true('duplicate central gravity',.not. ok .and. size(fm%forces)==1 .and. &
            index(fm%error_message,'zonal gravity')>0 .and. index(fm%error_message,'point mass gravity')>0)

        call fm%derivs(et,rv,xdot42,ok)
        call check_true('derivs size',.not. ok .and. all(xdot42==0.0_wp))
        call fm%derivs(et,rv(1:5),xdot(1:5),ok)
        call check_true('derivs size',.not. ok .and. all(xdot(1:5)==0.0_wp))
        x = 0.0_wp
        call fm%get_acc(et,x,acc,ok)
        call check_true('zero position',.not. ok .and. all(acc==0.0_wp))

        call moon%initialize(body_moon)
        call earth%initialize(body_earth)
        call mars%initialize(body_mars)
        call atm%initialize(rho0=1.0_wp,h0=400.0_wp,scale_height=0.0_wp,req=req)
        call drag%initialize(2.2_wp,10.0_wp,atm)
        call drag2%initialize(2.2_wp,10.0_wp,bad_atm)

        call expect_failure(moon,'no ephemeris',no_eph=.true.)
        call expect_failure(earth,'third body is the central body')
        call expect_failure(mars,'body not in the ephemeris')
        call expect_failure(drag,'atmosphere not initialized')
        call expect_failure(drag2,'atmosphere error')
        call srp%initialize(1.3_wp,10.0_wp)
        call expect_failure(srp,'no ephemeris',no_eph=.true.)
        call rel%initialize(de_sitter=.true.)
        call expect_failure(rel,'de Sitter: no ephemeris',no_eph=.true.)
        call expect_failure(srp,'no mass',no_mass=.true.)
        eph%fail_sun = .true.
        call expect_failure(srp,'sun ephemeris failure')
        call expect_failure(rel,'de Sitter: sun ephemeris failure')
        eph%fail_sun = .false.
        call srp%initialize(1.3_wp,10.0_wp,eclipse_bodies=[body_moon],eclipse_radii=[1737.4_wp])
        eph%fail_moon = .true.
        call expect_failure(srp,'moon ephemeris failure')
        eph%fail_moon = .false.
        call srp%initialize(1.3_wp,10.0_wp,eclipse_bodies=[body_earth])
        call expect_failure(srp,'no eclipse radii')
        call srp%initialize(1.3_wp,10.0_wp,eclipse_bodies=[body_earth],eclipse_radii=[req],shadow_model=1)
        call expect_failure(srp,'invalid shadow model')
        call atm%initialize(rho0=1.0_wp,h0=400.0_wp,scale_height=50.0_wp,req=req)
        call drag%initialize(2.2_wp,10.0_wp,atm)
        call expect_failure(drag,'no mass',no_mass=.true.)

        ! the outputs are zero if one of the forces fails:
        call start(.true.)
        call fm%add(mars)
        call fm%get_acc(et,rv,acc,ok,dadr,dadv,contributions=contributions)
        call check_true('outputs after a failure',.not. ok .and. all(acc==0.0_wp) .and. &
                        all(dadr==0.0_wp) .and. all(dadv==0.0_wp) .and. all(contributions==0.0_wp))
        call check_true('error message',fm%error_message=='Error computing force: third body gravity: Mars')
        fm%forces(2)%f%enabled = .false.
        call fm%get_acc(et,rv,acc,ok)
        call check_true('disabled the failed force',ok)
        write(*,*) 'error tests passed'
    end subroutine error_tests

    subroutine expect_failure(f,what,no_eph,no_mass)
        class(force_class),intent(in) :: f
        character(len=*),intent(in) :: what
        logical,intent(in),optional :: no_eph,no_mass
        call start(.false.)
        if (present(no_eph))  nullify(fm%eph)
        if (present(no_mass)) fm%mass = 0.0_wp
        call fm%add(f)
        call fm%get_acc(et,rv,acc,ok)
        call check_true(what,.not. ok .and. all(acc==0.0_wp) .and. allocated(fm%error_message))
    end subroutine expect_failure

    subroutine stm_tests()
        !! compare the STM to finite differences of the propagated trajectory
        real(wp),dimension(42) :: x0,xf
        real(wp),dimension(6)  :: xp,xm,x
        real(wp),dimension(6,6) :: phi,fd
        real(wp),dimension(3),parameter :: coeffs = [45.0_wp,-9.0_wp,1.0_wp]/60.0_wp
        real(wp),parameter :: dt = 5400.0_wp  !! about one revolution
        real(wp) :: h,tol
        character(len=9) :: str
        integer :: i,j,k

        x0(1:6)  = [4000.0_wp,-4500.0_wp,3000.0_wp,5.0_wp,5.5_wp,1.5833333333_wp]
        x0(7:42) = reshape(identity_6x6,[36])

        do j = 1, 2

            ! the integrator isn't stopped at the shadow crossings,
            ! so it isn't as accurate with the solar radiation pressure:
            call build_all(fm)
            fm%forces(5)%f%enabled = j==2
            tol = merge(1.0e-9_wp,1.0e-6_wp,j==1)
            str = merge(' (no srp)','         ',j==1)

            ! [the steps are not the same for these]
            call propagate_fm(fm,et,dt,x0,xf,60.0_wp)
            call propagate_fm(fm,et,dt,x0(1:6),x,60.0_wp)
            call check('state with and without the stm'//str,xf(1:6),x,merge(1.0e-11_wp,1.0e-9_wp,j==1))

            phi = reshape(xf(7:42),[6,6])
            fd = 0.0_wp
            do i = 1, 6
                h = merge(1.0_wp,1.0e-3_wp,i<=3)
                do k = 1, 3
                    x = x0(1:6); x(i) = x(i) + k*h
                    call propagate_fm(fm,et,dt,x,xp,60.0_wp)
                    x = x0(1:6); x(i) = x(i) - k*h
                    call propagate_fm(fm,et,dt,x,xm,60.0_wp)
                    fd(:,i) = fd(:,i) + coeffs(k)*(xp-xm)/h
                end do
            end do
            ! (compare the position and velocity parts separately, since they have different units)
            call check('stm: dr/dr0'//str,reshape(phi(1:3,1:3),[9]),reshape(fd(1:3,1:3),[9]),tol)
            call check('stm: dr/dv0'//str,reshape(phi(1:3,4:6),[9]),reshape(fd(1:3,4:6),[9]),tol)
            call check('stm: dv/dr0'//str,reshape(phi(4:6,1:3),[9]),reshape(fd(4:6,1:3),[9]),tol)
            call check('stm: dv/dv0'//str,reshape(phi(4:6,4:6),[9]),reshape(fd(4:6,4:6),[9]),tol)

        end do
    end subroutine stm_tests

    subroutine orekit_test()
        !! A low Earth orbit for 40 minutes, starting at 2020-01-01 00:00.
        !! The solutions with J2 and with the Sun and Moon are the reference values
        !! used in the tests of [LLEA](https://github.com/helgee/LLEA)
        !! (the one with the Sun and Moon is from Orekit).
        type(jpl_ephemeris),target :: de421
        type(pointmass_gravity_force) :: earth
        type(zonal_gravity_force) :: zonal
        type(third_body_force) :: sun,moon
        real(wp),parameter :: mu = 3.986004418e5_wp
        real(wp),dimension(6),parameter :: x0 = &
            [1131.340_wp,-2282.343_wp,6672.423_wp,-5.64305_wp,4.30333_wp,2.42879_wp]
        real(wp),dimension(6),parameter :: xf_kepler = &
            [-4219.752737795695_wp,4363.029177180833_wp,-3958.7666166029762_wp,&
             3.689866025052519_wp,-1.9167347770873095_wp,-6.112511100000719_wp]
        real(wp),dimension(6),parameter :: xf_j2 = &
            [-4255.223590627231_wp,4384.471704756651_wp,-3936.1350079623207_wp,&
             3.6559899898490054_wp,-1.884445831960271_wp,-6.123308149589636_wp]
        real(wp),dimension(6),parameter :: xf_third_body = &
            [-4219.7545636149_wp,4363.0305735489_wp,-3958.767123328_wp,&
             3.689863232_wp,-1.9167326384_wp,-6.1125111597_wp]
        real(wp),parameter :: dt = 2400.0_wp
        real(wp) :: et0
        real(wp),dimension(6) :: xf,xk

        et0 = (julian_date(2020,1,1,0,0,0.0_wp) - 2451545.0_wp) * day2sec

        call earth%initialize(mu=mu)
        call fm%initialize(body_earth)
        call fm%add(earth)
        call propagate_fm(fm,et0,dt,x0,xk,60.0_wp)
        call check('two-body vs. Vallado',xk,xf_kepler,1.0e-10_wp)

        call zonal%initialize(mu,6371.0084_wp,1.08262668e-3_wp) ! (this one used the mean radius)
        call fm%initialize(body_earth)
        call fm%add(zonal)
        call propagate_fm(fm,et0,dt,x0,xf,60.0_wp)
        call check('J2 vs. LLEA',xf,xf_j2,1.0e-12_wp)

        call de421%initialize(ephfile,status_ok=ok)
        call check_true('read ephemeris file',ok)
        call sun%initialize(body_sun)
        call moon%initialize(body_moon)
        call fm%initialize(body_earth,eph=de421)
        call fm%add(earth)
        call fm%add(sun)
        call fm%add(moon)
        call propagate_fm(fm,et0,dt,x0,xf,60.0_wp)
        call check('sun and moon vs. Orekit',xf,xf_third_body,1.0e-12_wp)
        call check('sun and moon vs. Orekit (perturbation only)',xf(1:3)-xk(1:3),&
                   xf_third_body(1:3)-xf_kepler(1:3),1.0e-5_wp)
        call de421%close()
    end subroutine orekit_test

end program force_model_tests
