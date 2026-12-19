!*****************************************************************************************
!>
!  Unit tests for the [[force_model_module]].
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

    type,extends(ephemeris_class) :: circular_ephemeris
        !! A simple ephemeris where the Sun and Moon are in circular orbits around the Earth.
        logical :: fail_moon = .false. !! to test an ephemeris failure
        logical :: fail_sun  = .false. !! to test an ephemeris failure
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
        rv = 0.0_wp ! [the force model doesn't need the velocity]
        call me%get_r(et,targ,obs,rv(1:3),status_ok)
    end subroutine circular_ephemeris_rv

    subroutine velocity_force_acc(me,et,rv,mass,central_body,eph,acc,status_ok,dadr,dadv)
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
        real(wp),dimension(3) :: u
        u = unit(rv(4:6))
        acc = (me%thrust/mass) * u
        status_ok = .true.
        if (present(dadr)) dadr = 0.0_wp
        if (present(dadv)) dadv = (me%thrust/mass/norm2(rv(4:6))) * (identity_3x3 - outer_product(u,u))
    end subroutine velocity_force_acc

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

    subroutine check(what,x,x_true,tol)
        !! check the relative error of an array
        character(len=*),intent(in)      :: what
        real(wp),dimension(:),intent(in) :: x
        real(wp),dimension(:),intent(in) :: x_true
        real(wp),intent(in)              :: tol
        real(wp) :: err
        err = norm2(x-x_true)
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
        real(wp) :: h
        integer  :: i,k
        logical  :: ok

        call fm%get_acc(et,rv,acc,ok,dadr,dadv)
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
    call drag_tests()
    call srp_tests()
    call combined_tests()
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
        real(wp),dimension(3),parameter :: tols = [1.0e-4_wp,1.0e-7_wp,1.0e-7_wp] !! (approximate for wertz)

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
        call check('srp, two eclipsing bodies',acc,u(1)*u(2)*a,1.0e-10_wp)
        call check_partials('srp, two eclipsing bodies',fm,et2,x,0.1_wp,0.1_wp,1.0e-6_wp,0.0_wp)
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

    subroutine error_tests()
        type(zonal_gravity_force) :: zonal
        type(third_body_force) :: moon,earth,mars
        type(drag_force) :: drag,drag2
        type(exponential_atmosphere_model) :: atm
        type(failed_atmosphere) :: bad_atm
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
        call expect_failure(srp,'no mass',no_mass=.true.)
        eph%fail_sun = .true.
        call expect_failure(srp,'sun ephemeris failure')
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
