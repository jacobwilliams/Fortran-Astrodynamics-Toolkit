!*****************************************************************************************
!>
!  Unit tests for various astrodynamics routines that aren't
!  covered by the other test programs:
!
!  * [[base_class_module]], [[time_module]], [[obliquity_module]]
!  * [[drag_module]], [[gravity_module]], [[geopotential_module]]
!  * [[gooding_module]], [[orbital_mechanics_module]], [[bplane_module]], [[crtbp_module]]
!  * [[relative_motion_module]]
!  * [[geodesy_module]]
!  * [[rk_module]]

module astro_tests_module

    use fortran_astrodynamics_toolkit, wp => fat_wp

    implicit none

    type,extends(base_class) :: other_body
        !! another class, for testing the [[base_class]] operators
    end type other_body

end module astro_tests_module

program astro_tests

    use astro_tests_module

    implicit none

    real(wp),parameter :: mu_earth = 398600.4415_wp !! [km^3/s^2]
    real(wp),parameter :: re_earth = 6378.137_wp    !! [km]

    real(wp) :: t_last = 0.0_wp !! last time that was reported
    integer :: n_reports = 0    !! number of times the report function was called

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' astro_tests'
    write(*,*) '---------------'
    write(*,*) ''

    call test_base_class()
    call test_time()
    call test_obliquity()
    call test_drag()
    call test_exponential_atmosphere()
    call test_third_body()
    call test_gravity_j2_j3_j4()
    call test_geopotential_high_degree()
    call test_geopotential_poles()
    call test_geopotential_order()
    call test_geopotential_errors()
    call test_kepler_equations()
    call test_orbital_mechanics()
    call test_bplane()
    call test_crtbp()
    call test_relative_frames()
    call test_relative_states()
    call test_cw()
    call test_cartesian_to_geodetic()
    call test_geodesics()
    call test_rk_event()

    write(*,*) ''
    write(*,*) 'all astro_tests passed'

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  Check a logical condition.

    subroutine check(passed,name)

    logical,intent(in) :: passed
    character(len=*),intent(in) :: name

    if (.not. passed) then
        write(*,*) 'FAILED: ', name
        error stop 'astro_tests failed'
    end if

    end subroutine check
!*****************************************************************************************

!*****************************************************************************************
!>
!  Compare two vectors.

    subroutine compare(name,actual,expected,tol)

    character(len=*),intent(in) :: name
    real(wp),dimension(:),intent(in) :: actual
    real(wp),dimension(:),intent(in) :: expected
    real(wp),intent(in) :: tol !! absolute tolerance

    if (.not. all(abs(actual-expected)<=tol)) then ! so that it also fails for a NaN
        write(*,*) 'FAILED: ', name
        write(*,*) '  actual   = ', actual
        write(*,*) '  expected = ', expected
        write(*,*) '  error    = ', actual - expected
        error stop 'astro_tests failed'
    end if

    end subroutine compare
!*****************************************************************************************

!*****************************************************************************************
!>
!  Compare two 3x3 matrices.

    subroutine compare_matrix(name,actual,expected,tol)

    character(len=*),intent(in) :: name
    real(wp),dimension(3,3),intent(in) :: actual
    real(wp),dimension(3,3),intent(in) :: expected
    real(wp),intent(in) :: tol !! absolute tolerance

    call compare(name,reshape(actual,[9]),reshape(expected,[9]),tol)

    end subroutine compare_matrix
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for [[base_class_module]].

    subroutine test_base_class()

    type(other_body) :: b

    b%id = body_earth%id ! same id, but not the same type

    call check(body_earth==body_earth,          '== : same body')
    call check(.not. (body_earth/=body_earth),  '/= : same body')
    call check(.not. (body_earth==body_moon),   '== : different body')
    call check(body_earth/=body_moon,           '/= : different body')
    call check(.not. (body_earth==b),           '== : different type')
    call check(body_earth/=b,                   '/= : different type')

    end subroutine test_base_class
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for [[time_module]].

    subroutine test_time()

    integer :: year,month,day,hrs,min
    real(wp) :: sec

    call compare('jd_to_mjd',[jd_to_mjd(2451545.0_wp)],[51544.5_wp],0.0_wp)
    call compare('mjd_to_jd',[mjd_to_jd(51544.5_wp)],[2451545.0_wp],0.0_wp)

    ! just before midnight:
    call julian_date_to_calendar_date(2451544.5_wp-1.0e-9_wp,year,month,day,hrs,min,sec)
    call check((year==1999 .and. month==12 .and. day==31 .and. hrs==23) .or. &
               (year==2000 .and. month==1 .and. day==1 .and. hrs==0),'julian_date_to_calendar_date')
    call julian_date_to_calendar_date(2451545.0_wp,year,month,day,hrs,min,sec)
    call check(all([year,month,day,hrs,min]==[2000,1,1,12,0]),'julian_date_to_calendar_date: J2000')

    end subroutine test_time
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for [[obliquity_module]].

    subroutine test_obliquity()

    real(wp),dimension(3,3) :: rot,eye
    real(wp),parameter :: century = 36525.0_wp*86400.0_wp  !! [sec]
    real(wp),parameter :: arcsec = 1.0_wp/3600.0_wp        !! [deg]
    real(wp) :: rate

    eye = reshape([1.0_wp,0.0_wp,0.0_wp,0.0_wp,1.0_wp,0.0_wp,0.0_wp,0.0_wp,1.0_wp],[3,3])

    ! values and rates at J2000:
    call compare('obliquity: iau1980',[mean_obliquity_of_ecliptic_iau1980(0.0_wp)],[84381.448_wp*arcsec],1.0e-13_wp)
    call compare('obliquity: iau2006',[mean_obliquity_of_ecliptic_iau2006(0.0_wp)],[84381.406_wp*arcsec],1.0e-13_wp)
    rate = (mean_obliquity_of_ecliptic_iau2006(0.1_wp*century)-&
            mean_obliquity_of_ecliptic_iau2006(-0.1_wp*century))/0.2_wp
    call compare('obliquity: iau2006 rate',[rate/arcsec],[-46.836769_wp],1.0e-4_wp)

    ! the two models are close for a century:
    call compare('obliquity: models',[mean_obliquity_of_ecliptic_iau2006(century)],&
                                     [mean_obliquity_of_ecliptic_iau1980(century)],0.1_wp*arcsec)

    rot = equatorial_to_mean_ecliptic_rotmat()
    call compare_matrix('ecliptic round trip',matmul(rot,mean_ecliptic_to_equatorial_rotmat()),eye,1.0e-15_wp)
    ! the ecliptic pole:
    call compare('ecliptic pole',matmul(rot,[0.0_wp,-sin(84381.448_wp*arcsec*deg2rad),cos(84381.448_wp*arcsec*deg2rad)]),&
                 [0.0_wp,0.0_wp,1.0_wp],1.0e-15_wp)

    rot = equatorial_to_mean_ecliptic_rotmat(mean_obliquity_of_ecliptic_iau2006)
    call compare('ecliptic: iau2006',[atan2(rot(2,3),rot(2,2))*rad2deg],[84381.406_wp*arcsec],1.0e-13_wp)

    end subroutine test_obliquity
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for [[drag_module]].

    subroutine test_drag()

    real(wp),dimension(3) :: acc

    ! 0.5 * rho * cd * A/m * v**2, opposite to the velocity:
    call drag_acceleration([3.0_wp,0.0_wp,-4.0_wp],2.2_wp,1.0e-5_wp,500.0_wp,3.0e-3_wp,acc)
    call compare('drag_acceleration',acc,0.5_wp*3.0e-3_wp*2.2_wp*1.0e-5_wp/500.0_wp*25.0_wp*&
                                         [-0.6_wp,0.0_wp,0.8_wp],1.0e-22_wp)

    end subroutine test_drag
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for [[exponential_atmosphere]], using values for the Earth.
!
!### Reference
!  * D.A. Vallado, "Fundamentals of Astrodynamics and Applications", Table 8-4.

    subroutine test_exponential_atmosphere()

    real(wp),parameter :: kg_m3 = 1.0e9_wp !! kg/m^3 to kg/km^3
    integer,parameter  :: n = 4            !! number of test cases

    ! base altitude, density, and scale height of some of the layers in the table:
    real(wp),dimension(n),parameter :: h0   = [0.0_wp,    200.0_wp,     400.0_wp,     450.0_wp]     !! km
    real(wp),dimension(n),parameter :: rho0 = [1.225_wp,  2.789e-10_wp, 3.725e-12_wp, 1.585e-12_wp] !! kg/m^3
    real(wp),dimension(n),parameter :: hs   = [7.249_wp,  37.105_wp,    58.515_wp,    60.828_wp]    !! km
    ! and the base of the layer above each one:
    real(wp),dimension(n),parameter :: h1   = [25.0_wp,   250.0_wp,     450.0_wp,     500.0_wp]     !! km
    real(wp),dimension(n),parameter :: rho1 = [3.899e-2_wp,7.248e-11_wp,1.585e-12_wp, 6.967e-13_wp] !! kg/m^3

    real(wp),parameter :: dh = 1.0e-3_wp !! finite difference step [km]

    real(wp),dimension(n) :: rho,drho_dh,rho_p,rho_m
    real(wp),dimension(3) :: r,v,acc
    real(wp) :: accmag,rho_sc

    ! at the reference altitude, and one scale height above and below it:
    call exponential_atmosphere(h0,rho0*kg_m3,h0,hs,rho)
    call compare('exponential_atmosphere: h0',rho/(rho0*kg_m3),spread(1.0_wp,1,n),1.0e-15_wp)
    call exponential_atmosphere(h0+hs,rho0*kg_m3,h0,hs,rho)
    call compare('exponential_atmosphere: h0+H',rho/(rho0*kg_m3),spread(exp(-1.0_wp),1,n),1.0e-14_wp)
    call exponential_atmosphere(h0-hs,rho0*kg_m3,h0,hs,rho)
    call compare('exponential_atmosphere: h0-H',rho/(rho0*kg_m3),spread(exp(1.0_wp),1,n),1.0e-14_wp)

    ! each layer must give the density in the table at the base of the next one:
    call exponential_atmosphere(h1,rho0*kg_m3,h0,hs,rho,drho_dh)
    call compare('exponential_atmosphere: earth',rho/(rho1*kg_m3),spread(1.0_wp,1,n),2.0e-3_wp)

    ! compare the partial to a central difference, and check
    ! that the density is the same without it:
    call exponential_atmosphere(h1+dh,rho0*kg_m3,h0,hs,rho_p)
    call exponential_atmosphere(h1-dh,rho0*kg_m3,h0,hs,rho_m)
    call compare('exponential_atmosphere: drho_dh',drho_dh*2.0_wp*dh/(rho_p-rho_m),spread(1.0_wp,1,n),1.0e-7_wp)
    call exponential_atmosphere(h1,rho0*kg_m3,h0,hs,rho_p)
    call compare('exponential_atmosphere: without partial',rho_p/rho,spread(1.0_wp,1,n),1.0e-15_wp)

    ! drag for a 1000 kg, 10 m^2 spacecraft in a 400 km circular orbit
    ! (neglecting the rotation of the atmosphere). It is about 2.4e-6 m/s^2:
    r = [6778.137_wp,0.0_wp,0.0_wp]
    v = [0.0_wp,sqrt(mu_earth/norm2(r)),0.0_wp]
    call exponential_atmosphere(norm2(r)-6378.137_wp,rho0(3)*kg_m3,h0(3),hs(3),rho_sc)
    call drag_acceleration(v,2.2_wp,10.0e-6_wp,1000.0_wp,rho_sc,acc)
    accmag = norm2(acc)*1000.0_wp ! m/s^2
    call compare('earth drag',[accmag/2.41e-6_wp],[1.0_wp],1.0e-2_wp)
    call check(acc(2)<0.0_wp,'earth drag: direction')

    end subroutine test_exponential_atmosphere
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for the third-body routines in [[gravity_module]].

    subroutine test_third_body()

    real(wp),parameter :: mu_moon = 4902.8_wp
    real(wp),dimension(3),parameter :: rb = [300000.0_wp,-200000.0_wp,100000.0_wp]
    real(wp),dimension(3),parameter :: r  = [7000.0_wp,1000.0_wp,-3000.0_wp]

    real(wp),dimension(3) :: acc,acc2

    call third_body_gravity(r,rb,mu_moon,acc)
    call third_body_gravity_alt(r,rb,mu_moon,acc2)
    call compare('third_body_gravity',acc,mu_moon*((rb-r)/norm2(rb-r)**3-rb/norm2(rb)**3),1.0e-22_wp)
    call compare('third_body_gravity_alt',acc2,acc,1.0e-18_wp)

    ! no acceleration at the origin:
    call third_body_gravity_alt([0.0_wp,0.0_wp,0.0_wp],rb,mu_moon,acc)
    call compare('third_body_gravity_alt: origin',acc,[0.0_wp,0.0_wp,0.0_wp],0.0_wp)

    end subroutine test_third_body
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for [[gravity_j2_j3_j4]]. Compared to the gradient of the potential.

    subroutine test_gravity_j2_j3_j4()

    real(wp),dimension(3),parameter :: j = [1082.6e-6_wp,-2.5e-6_wp,-1.6e-6_wp] !! earth
    real(wp),dimension(3,3),parameter :: r = reshape([ 7000.0_wp, 1000.0_wp, 3000.0_wp, &
                                                      -3000.0_wp, 5000.0_wp,-6000.0_wp, &
                                                        100.0_wp,-200.0_wp,  8000.0_wp],[3,3])
    real(wp),parameter :: h = 5.0_wp !! finite difference step size [km]

    real(wp),dimension(3) :: acc,acc_fd,jj,dr
    integer :: i,k,icase

    do icase = 0, 3
        jj = 0.0_wp
        ! use one at a time, with large coefficients so they can all be seen:
        if (icase>0) jj(icase) = 100.0_wp*j(icase)
        do i = 1, size(r,2)
            call gravity_j2_j3_j4(r(:,i),mu_earth,re_earth,jj(1),jj(2),jj(3),acc)
            do k = 1, 3
                dr = 0.0_wp
                dr(k) = h
                acc_fd(k) = (8.0_wp*(potential(r(:,i)+dr,jj)-potential(r(:,i)-dr,jj)) - &
                             (potential(r(:,i)+2.0_wp*dr,jj)-potential(r(:,i)-2.0_wp*dr,jj)))/(12.0_wp*h)
            end do
            call compare('gravity_j2_j3_j4',acc,acc_fd,1.0e-13_wp)
        end do
    end do

    call gravity_j2_j3_j4([0.0_wp,0.0_wp,0.0_wp],mu_earth,re_earth,j(1),j(2),j(3),acc)
    call compare('gravity_j2_j3_j4: center of body',acc,[0.0_wp,0.0_wp,0.0_wp],0.0_wp)

    end subroutine test_gravity_j2_j3_j4

    pure function potential(r,j) result(u)
    !! gravitational potential (relative to a constant,
    !! so there is less roundoff in the finite differences)
    real(wp),dimension(3),intent(in) :: r
    real(wp),dimension(3),intent(in) :: j !! [J2,J3,J4]
    real(wp) :: u

    real(wp) :: rmag,s,q

    rmag = norm2(r)
    s = r(3)/rmag
    q = re_earth/rmag
    u = mu_earth/rmag * (1.0_wp - j(1)*q**2*(3.0_wp*s**2-1.0_wp)/2.0_wp &
                                - j(2)*q**3*(5.0_wp*s**3-3.0_wp*s)/2.0_wp &
                                - j(3)*q**4*(35.0_wp*s**4-30.0_wp*s**2+3.0_wp)/8.0_wp) - mu_earth/8000.0_wp

    end function potential
!*****************************************************************************************

!*****************************************************************************************
!>
!  High degree geopotential models, where the factorials that are
!  used to unnormalize the coefficients would overflow.
!
!  These are done at various latitudes, since the recursions for the Legendre functions
!  that are not stable for high degrees can still be accurate near the equator.

    subroutine test_geopotential_high_degree()

    character(len=*),parameter :: gravfile = './grav/GGM03C.GEO'
    integer,dimension(5),parameter :: ns = [85,86,100,120,140]
    real(wp),dimension(9),parameter :: lats = [2.7_wp,-15.0_wp,30.0_wp,-45.0_wp,60.0_wp,&
                                               75.0_wp,-89.0_wp,90.0_wp,-90.0_wp] !! latitudes [deg]
    real(wp),parameter :: lon = 0.08_wp !! longitude [rad]

    type(geopotential_model_lear)             :: lear
    type(geopotential_model_pines)            :: pines
    type(geopotential_model_normalized_pines) :: normalized_pines
    type(geopotential_model_kuga_carrara)     :: kuga
    real(wp),dimension(3) :: r,a,a_expected
    logical :: status_ok
    integer :: i,j,n

    do i = 1, size(ns)

        n = ns(i)
        call kuga%initialize(gravfile,n,n,status_ok)
        call check(status_ok,'geopotential: kuga')
        call normalized_pines%initialize(gravfile,n,n,status_ok)
        call check(status_ok,'geopotential: normalized_pines')
        call lear%initialize(gravfile,n,n,status_ok)
        call check(status_ok,'geopotential: lear')
        call pines%initialize(gravfile,n,n,status_ok)
        call check(status_ok,'geopotential: pines')

        do j = 1, size(lats)

            if (abs(lats(j))==90.0_wp) then
                r = [0.0_wp,0.0_wp,sign(6420.0_wp,lats(j))]
            else
                r = 6420.0_wp * [cos(lats(j)*deg2rad)*cos(lon),cos(lats(j)*deg2rad)*sin(lon),sin(lats(j)*deg2rad)]
            end if

            call normalized_pines%get_acc(r,n,n,a_expected)
            call kuga%get_acc(r,n,n,a)
            call compare('geopotential: high degree: kuga',a,a_expected,1.0e-15_wp)
            call lear%get_acc(r,n,n,a)
            call compare('geopotential: high degree: lear',a,a_expected,1.0e-15_wp)
            call pines%get_acc(r,n,n,a)
            call compare('geopotential: high degree: pines',a,a_expected,1.0e-15_wp)
            call pines_gravity(r,n,n,pines%re,pines%mu,pines%cnm,pines%snm,a)
            call compare('geopotential: high degree: pines_gravity',a,a_expected,1.0e-15_wp)

        end do
    end do

    end subroutine test_geopotential_high_degree
!*****************************************************************************************

!*****************************************************************************************
!>
!  All the geopotential models at the poles, and very close to them.

    subroutine test_geopotential_poles()

    character(len=*),parameter :: gravfile = './grav/GGM03C.GEO'
    integer,dimension(3),parameter :: ns = [2,8,50]
    real(wp),dimension(7),parameter :: colats = [0.0_wp,1.0e-12_wp,1.0e-8_wp,1.0e-6_wp,&
                                                 1.0e-4_wp,1.0e-2_wp,1.0_wp] !! angle from the pole [deg]
    real(wp),dimension(4),parameter :: lons = [0.0_wp,90.0_wp,200.0_wp,310.0_wp] !! longitudes [deg]
    real(wp),parameter :: rmag = 6420.0_wp !! [km]
    real(wp),parameter :: tol  = 1.0e-16_wp !! [km/s^2] (the acceleration is about 1.0e-2)

    type(geopotential_model_mueller)          :: mueller
    type(geopotential_model_lear)             :: lear
    type(geopotential_model_pines)            :: pines
    type(geopotential_model_normalized_pines) :: normalized_pines
    type(geopotential_model_kuga_carrara)     :: kuga
    real(wp),dimension(3) :: r,a,a_expected
    logical :: status_ok
    integer :: i,j,k,ipole,n

    do i = 1, size(ns)

        n = ns(i)
        call mueller%initialize(gravfile,n,n,status_ok)
        call check(status_ok,'geopotential: mueller')
        call lear%initialize(gravfile,n,n,status_ok)
        call check(status_ok,'geopotential: lear')
        call pines%initialize(gravfile,n,n,status_ok)
        call check(status_ok,'geopotential: pines')
        call normalized_pines%initialize(gravfile,n,n,status_ok)
        call check(status_ok,'geopotential: normalized_pines')
        call kuga%initialize(gravfile,n,n,status_ok)
        call check(status_ok,'geopotential: kuga')

        do ipole = -1, 1, 2
            do j = 1, size(colats)
                do k = 1, size(lons)

                    r = rmag * [sin(colats(j)*deg2rad)*cos(lons(k)*deg2rad),&
                                sin(colats(j)*deg2rad)*sin(lons(k)*deg2rad),&
                                ipole*cos(colats(j)*deg2rad)]

                    call normalized_pines%get_acc(r,n,n,a_expected)
                    call kuga%get_acc(r,n,n,a)
                    call compare('geopotential: poles: kuga',a,a_expected,tol)
                    call pines%get_acc(r,n,n,a)
                    call compare('geopotential: poles: pines',a,a_expected,tol)
                    call lear%get_acc(r,n,n,a)
                    call compare('geopotential: poles: lear',a,a_expected,tol)
                    call mueller%get_acc(r,n,n,a)
                    call compare('geopotential: poles: mueller',a,a_expected,tol)

                end do
            end do
        end do

    end do

    end subroutine test_geopotential_poles
!*****************************************************************************************

!*****************************************************************************************
!>
!  Geopotential models where the order is less than the degree
!  (only some of the methods can do this).

    subroutine test_geopotential_order()

    character(len=*),parameter :: gravfile = './grav/GGM03C.GEO'
    real(wp),dimension(3),parameter :: r = [6400.0_wp,500.0_wp,300.0_wp]

    type(geopotential_model_mueller)          :: mueller,mueller_nm
    type(geopotential_model_lear)             :: lear
    type(geopotential_model_normalized_pines) :: normalized_pines
    real(wp),dimension(3) :: a,a_expected
    logical :: status_ok
    integer :: n,m

    call mueller%initialize(gravfile,10,10,status_ok)
    call check(status_ok,'geopotential: mueller')
    call lear%initialize(gravfile,10,10,status_ok)
    call check(status_ok,'geopotential: lear')
    call normalized_pines%initialize(gravfile,10,10,status_ok)
    call check(status_ok,'geopotential: normalized_pines')

    do n = 2, 10
        do m = 0, n
            call normalized_pines%get_acc(r,n,m,a_expected)
            call lear%get_acc(r,n,m,a)
            call compare('geopotential: order: lear',a,a_expected,1.0e-15_wp)
            call mueller%get_acc(r,n,m,a)
            call compare('geopotential: order: mueller',a,a_expected,1.0e-15_wp)
            if (m>0) then
                ! only read the ones we need:
                call mueller_nm%initialize(gravfile,n,m,status_ok)
                call check(status_ok,'geopotential: mueller n x m')
                call mueller_nm%get_acc(r,n,m,a)
                call compare('geopotential: order: mueller n x m',a,a_expected,1.0e-15_wp)
            end if
        end do
    end do

    end subroutine test_geopotential_order
!*****************************************************************************************

!*****************************************************************************************
!>
!  Error cases when reading the gravity files.

    subroutine test_geopotential_errors()

    character(len=*),parameter :: gravfile = './grav/GGM03C.GEO'

    type(geopotential_model_mueller) :: g
    type(geopotential_model_normalized_pines) :: gp
    logical :: status_ok
    character(len=200),dimension(8) :: lines
    integer :: i,iunit

    call g%initialize('./grav/this_file_does_not_exist.GEO',4,4,status_ok)
    call check(.not. status_ok,'geopotential: missing file')
    call g%initialize(gravfile,0,0,status_ok)
    call check(.not. status_ok,'geopotential: invalid degree')
    call g%initialize(gravfile,4,5,status_ok)
    call check(.not. status_ok,'geopotential: invalid order')

    ! read the whole file:
    call g%initialize(gravfile,360,360,status_ok)
    call check(status_ok,'geopotential: 360x360')
    call g%destroy()

    ! make a file that only has the 2x2 coefficients:
    open(newunit=iunit,file=gravfile,status='old',action='read')
    do i = 1, size(lines)
        read(iunit,'(A)') lines(i)
    end do
    close(iunit)
    call write_file(lines(1:6))
    call g%initialize('astro_tests_temp.GEO',2,2,status_ok)
    call check(status_ok,'geopotential: small file')
    call g%initialize('astro_tests_temp.GEO',3,3,status_ok)
    call check(.not. status_ok,'geopotential: not enough coefficients')
    call gp%initialize('astro_tests_temp.GEO',3,3,status_ok)
    call check(.not. status_ok,'geopotential: not enough coefficients (matrix)')

    ! only the last one is missing:
    call write_file(lines(1:5))
    call g%initialize('astro_tests_temp.GEO',2,2,status_ok)
    call check(.not. status_ok,'geopotential: one missing coefficient')

    ! a line that can't be read:
    lines(5) = repeat('x',100)
    call write_file(lines(1:6))
    call g%initialize('astro_tests_temp.GEO',2,2,status_ok)
    call check(.not. status_ok,'geopotential: invalid file')

    open(newunit=iunit,file='astro_tests_temp.GEO',status='old')
    close(iunit,status='delete')

    end subroutine test_geopotential_errors

    subroutine write_file(lines) !! write a gravity file
    character(len=*),dimension(:),intent(in) :: lines
    integer :: i,iunit
    open(newunit=iunit,file='astro_tests_temp.GEO',status='replace',action='write')
    do i = 1, size(lines)
        write(iunit,'(A)') trim(lines(i))
    end do
    close(iunit)
    end subroutine write_file
!*****************************************************************************************

!*****************************************************************************************
!>
!  The different routines in [[gooding_module]] for solving Kepler's equation.

    subroutine test_kepler_equations()

    real(wp),dimension(8),parameter :: ecc = [0.0_wp,0.01_wp,0.3_wp,0.7_wp,0.9_wp,0.99_wp,0.999999_wp,1.0_wp]
    real(wp),parameter :: tol = 1.0e-14_wp

    real(wp) :: em,ee,e,s,g1
    integer :: i,j

    do i = 1, size(ecc)
        e = ecc(i)
        do j = -20, 20
            em = 0.37_wp*j

            ! elliptical:
            ee = ekepl2(em,e)
            call compare('ekepl2',[ee-e*sin(ee)],[em],tol*max(1.0_wp,abs(em)))
            call compare('ekepl', [ekepl(em,1.0_wp-e)],[ee],1.0e-13_wp*max(1.0_wp,abs(em)))
            if (e<=0.9_wp) then
                call compare('ekepl1',[ekepl1(em,e)],[ee],1.0e-10_wp)
            end if

            ! hyperbolic. solve for s=sinh(H):
            g1 = 1.0_wp - e
            s = shkepl(em,g1)
            call compare('shkepl',[s-(1.0_wp-g1)*asinh(s)],[em],1.0e-13_wp*max(1.0_wp,abs(s)))
        end do
    end do

    ! near-parabolic, where the normal equations lose accuracy:
    do i = 1, 6
        ee = 10.0_wp**(-i)
        e = 1.0_wp - 1.0e-8_wp
        ! series for `ee - e*sin(ee)`:
        em = (1.0_wp-e)*sin(ee) + ee**3/6.0_wp*(1.0_wp-ee**2/20.0_wp*(1.0_wp-ee**2/42.0_wp*(1.0_wp-ee**2/72.0_wp)))
        call compare('emkepl: near parabolic',[emkepl(e,ee)/em],[1.0_wp],1.0e-12_wp)
        call compare('emkep: near parabolic',[emkep(1.0_wp-e,ee)/em],[1.0_wp],1.0e-12_wp)
        call compare('ekepl2: near parabolic',[ekepl2(em,e)/ee],[1.0_wp],1.0e-12_wp)
        call compare('ekepl: near parabolic',[ekepl(em,1.0_wp-e)/ee],[1.0_wp],1.0e-12_wp)
        ! series for `s - (1-g1)*asinh(s)`:
        g1 = 1.0e-8_wp
        s = ee
        em = g1*s + (1.0_wp-g1)*s**3*(1.0_wp/6.0_wp-s**2*(3.0_wp/40.0_wp-s**2*(15.0_wp/336.0_wp-&
             s**2*(105.0_wp/3456.0_wp-s**2*945.0_wp/42240.0_wp))))
        call compare('shmkep: near parabolic',[shmkep(g1,s)/em],[1.0_wp],1.0e-10_wp)
        call compare('shkepl: near parabolic',[shkepl(em,g1)/s],[1.0_wp],1.0e-10_wp)
    end do

    end subroutine test_kepler_equations
!*****************************************************************************************

!*****************************************************************************************
!>
!  Special cases for the [[gooding_module]] element conversions and propagation,
!  and for [[orbital_mechanics_module]].

    subroutine test_orbital_mechanics()

    real(wp),dimension(6) :: rv,rv2,e
    real(wp),dimension(3),parameter :: zeros = 0.0_wp
    integer :: i

    ! nothing to propagate:
    rv = 0.0_wp
    call propagate(mu_earth,rv,100.0_wp,rv2)
    call check(all(ieee_ok(rv2)),'propagate: zero state')
    call pv3els(mu_earth,rv,e)
    call compare('pv3els: zero state',e,rv,0.0_wp)
    call els3pv(mu_earth,e,rv2)
    call compare('els3pv: zero state',rv2,rv,0.0_wp)

    ! rectilinear, circular, and parabolic orbits in canonical units:
    do i = 1, 4
        select case (i)
        case(1); rv = [1.0_wp,0.5_wp,0.2_wp,0.1_wp,0.05_wp,0.02_wp]     ! rectilinear
        case(2); rv = [0.0_wp,0.0_wp,2.0_wp,0.0_wp,0.0_wp,0.1_wp]       ! along the z-axis
        case(3); rv = [1.0_wp,0.0_wp,0.0_wp,0.0_wp,1.0_wp,0.0_wp]       ! circular
        case(4); rv = [1.0_wp,0.0_wp,0.0_wp,1.0_wp,1.0_wp,0.0_wp]       ! parabolic
        end select
        call pv3els(1.0_wp,rv,e)
        call els3pv(1.0_wp,e,rv2)
        call compare('gooding elements round trip',rv2,rv,1.0e-13_wp)
        call propagate(1.0_wp,rv,0.5_wp,rv2)
        call propagate(1.0_wp,rv2,-0.5_wp,rv2)
        call compare('propagate round trip',rv2,rv,1.0e-12_wp)
    end do

    ! invalid inputs:
    call compare('sphere_of_influence: invalid',[sphere_of_influence(0.0_wp,1.0_wp,1.0_wp),&
                                                 sphere_of_influence_earth_moon(1.0_wp,1.0_wp,zeros,[1.0_wp,0.0_wp,0.0_wp])],&
                 [0.0_wp,0.0_wp],0.0_wp)

    end subroutine test_orbital_mechanics

    pure elemental function ieee_ok(x) result(ok) !! true if not a NaN
    real(wp),intent(in) :: x
    logical :: ok
    ok = abs(x)<=huge(x)
    end function ieee_ok
!*****************************************************************************************

!*****************************************************************************************
!>
!  Special cases for [[bplane_module]].

    subroutine test_bplane()

    real(wp),dimension(6),parameter :: rv_ellipse    = [7000.0_wp,0.0_wp,0.0_wp,0.0_wp,7.5_wp,1.0_wp]
    real(wp),dimension(6),parameter :: rv_degenerate = [7000.0_wp,0.0_wp,0.0_wp,12.0_wp,0.0_wp,0.0_wp]
    real(wp),dimension(6),parameter :: rv = [-15000.0_wp,15000.0_wp,21000.0_wp,-4.6_wp,-2.3_wp,1.6_wp]

    real(wp),dimension(3) :: vinfvec
    real(wp) :: bmag,theta,bdott,bdotr,e,energy,sma,vinf
    real(wp),dimension(4) :: b2
    logical :: status_ok
    integer :: istat

    call bplane(mu_earth,rv_ellipse,vinfvec,bmag,theta,bdott,bdotr,status_ok)
    call check(.not. status_ok,'bplane: not hyperbolic')
    call calculate_bplane_data(mu_earth,rv_ellipse,bdotr,bdott,bmag,theta,istat)
    call check(istat==-1,'calculate_bplane_data: not hyperbolic')
    call compare('calculate_bplane_data: not hyperbolic',[bdotr,bdott,bmag,theta],spread(0.0_wp,1,4),0.0_wp)
    call bplane(mu_earth,rv_degenerate,vinfvec,bmag,theta,bdott,bdotr,status_ok)
    call check(.not. status_ok,'bplane: degenerate')

    ! the two versions are the same:
    call bplane(mu_earth,rv,vinfvec,bmag,theta,bdott,bdotr,status_ok)
    call check(status_ok,'bplane: status_ok')
    call calculate_bplane_data(mu_earth,rv,b2(1),b2(2),b2(3),b2(4),istat)
    call check(istat==0,'calculate_bplane_data: istat')
    call compare('bplane',b2,[bdotr,bdott,bmag,theta],1.0e-8_wp)

    ! energy, and the angular momentum is `vinf * bmag`:
    energy = dot_product(rv(4:6),rv(4:6))/2.0_wp - mu_earth/norm2(rv(1:3))
    vinf = norm2(vinfvec)
    call compare('vinf_to_energy',[vinf_to_energy(vinf)],[energy],1.0e-12_wp)
    call compare('bplane: angular momentum',[vinf*bmag/norm2(cross(rv(1:3),rv(4:6)))],[1.0_wp],1.0e-13_wp)

    ! turning angle: tan(delta/2) = mu / (b * vinf**2)
    sma = -mu_earth/(2.0_wp*energy)
    e = sqrt(1.0_wp + (bmag/sma)**2)
    call compare('hyperbolic_turning_angle',[hyperbolic_turning_angle(e)],&
                 [2.0_wp*atan2(mu_earth,bmag*vinf**2)],1.0e-13_wp)

    end subroutine test_bplane
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for the [[crtbp_module]] normalizations.

    subroutine test_crtbp()

    real(wp),parameter :: mu1 = 398600.4415_wp
    real(wp),parameter :: mu2 = 4902.8_wp
    real(wp),parameter :: d12 = 384400.0_wp

    real(wp),dimension(6) :: x,xn,x2
    real(wp) :: mn,tn,m2,t2,period,mu,vcirc

    ! the normalized state of body 2 is [1-mu,0,0,0,1-mu,0], the sum
    ! of the masses is 1, and the period is 2*pi:
    mu     = compute_crtpb_parameter(mu1,mu2)
    vcirc  = sqrt((mu1+mu2)/d12)
    period = twopi*sqrt(d12**3/(mu1+mu2))
    x = [(1.0_wp-mu)*d12,0.0_wp,0.0_wp,0.0_wp,(1.0_wp-mu)*vcirc,0.0_wp]
    call normalize_variables(mu1,mu2,d12,x=x,m=(mu1+mu2)/universal_grav_constant,t=period,&
                             x_crtbp=xn,m_crtbp=mn,t_crtbp=tn)
    call compare('normalize_variables',[xn,mn,tn],&
                 [1.0_wp-mu,0.0_wp,0.0_wp,0.0_wp,1.0_wp-mu,0.0_wp,1.0_wp,twopi],1.0e-14_wp)

    call unnormalize_variables(mu1,mu2,d12,x_crtbp=xn,m_crtbp=mn,t_crtbp=tn,x=x2,m=m2,t=t2)
    call compare('unnormalize_variables: x',x2/x(1),x/x(1),1.0e-14_wp)
    call compare('unnormalize_variables: m,t',[m2*universal_grav_constant/(mu1+mu2),t2/period],[1.0_wp,1.0_wp],1.0e-14_wp)

    ! singularity:
    call check(compute_jacobi_constant(0.1_wp,[-0.1_wp,0.0_wp,0.0_wp,0.0_wp,0.0_wp,0.0_wp])==huge(1.0_wp),&
               'compute_jacobi_constant: singularity')

    end subroutine test_crtbp
!*****************************************************************************************

!*****************************************************************************************
!>
!  Transformation matrices for one of the frames in [[relative_motion_module]].

    subroutine get_frame(iframe,to_ijk,r,v,c,cdot,a)

    integer,intent(in) :: iframe !! 1=LVLH, 2=RSW, 3=VUW
    logical,intent(in) :: to_ijk !! from the frame to IJK (otherwise, IJK to the frame)
    real(wp),dimension(3),intent(in) :: r,v
    real(wp),dimension(3,3),intent(out) :: c,cdot
    real(wp),dimension(3),intent(in),optional :: a

    select case (iframe)
    case(1)
        if (to_ijk) then
            call from_lvlh_to_ijk(mu_earth,r,v,a,c,cdot)
        else
            call from_ijk_to_lvlh(mu_earth,r,v,a,c,cdot)
        end if
    case(2)
        if (to_ijk) then
            call from_rsw_to_ijk(mu_earth,r,v,a,c,cdot)
        else
            call from_ijk_to_rsw(mu_earth,r,v,a,c,cdot)
        end if
    case(3)
        if (to_ijk) then
            call from_vuw_to_ijk(mu_earth,r,v,a,c,cdot)
        else
            call from_ijk_to_vuw(mu_earth,r,v,a,c,cdot)
        end if
    end select

    end subroutine get_frame
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for the transformation matrices in [[relative_motion_module]].

    subroutine test_relative_frames()

    real(wp),dimension(6),parameter :: rv = [7000.0_wp,1000.0_wp,-2000.0_wp,-1.0_wp,6.0_wp,5.0_wp]
    real(wp),dimension(3),parameter :: zeros = 0.0_wp
    real(wp),parameter :: dt = 0.01_wp !! [sec]

    real(wp),dimension(3,3) :: c,cdot,c1,c2,dum,eye,cinv,cdotinv
    real(wp),dimension(3) :: r,v,a,rhat,vhat,hhat
    real(wp),dimension(6) :: rvp,rvm
    integer :: iframe,iacc

    eye = reshape([1.0_wp,0.0_wp,0.0_wp,0.0_wp,1.0_wp,0.0_wp,0.0_wp,0.0_wp,1.0_wp],[3,3])
    r = rv(1:3)
    v = rv(4:6)
    rhat = unit(r)
    vhat = unit(v)
    hhat = ucross(r,v)

    do iframe = 1, 3
        call get_frame(iframe,.false.,r,v,c,cdot)

        ! definitions:
        select case (iframe)
        case(1) ! LVLH
            call compare('LVLH: y',c(2,:),-hhat,1.0e-15_wp)
            call compare('LVLH: z',c(3,:),-rhat,1.0e-15_wp)
        case(2) ! RSW
            call compare('RSW: x',c(1,:),rhat,1.0e-15_wp)
            call compare('RSW: z',c(3,:),hhat,1.0e-15_wp)
        case(3) ! VUW
            call compare('VUW: x',c(1,:),vhat,1.0e-15_wp)
            call compare('VUW: z',c(3,:),hhat,1.0e-15_wp)
        end select
        call compare_matrix('relative frame: orthogonal',matmul(c,transpose(c)),eye,1.0e-15_wp)
        call compare('relative frame: right handed',cross(c(1,:),c(2,:)),c(3,:),1.0e-15_wp)

        do iacc = 1, 2
            ! iacc=1: conic motion
            ! iacc=2: there is also an acceleration normal to the orbit
            a = -mu_earth/norm2(r)**3*r
            if (iacc==2) then
                a = a + [1.0e-3_wp,2.0e-3_wp,-3.0e-3_wp]
                call get_frame(iframe,.false.,r,v,c,cdot,a)
                call get_frame(iframe,.true.,r,v,cinv,cdotinv,a)
            else
                call get_frame(iframe,.true.,r,v,cinv,cdotinv)
            end if
            ! the inverse transformation:
            call compare_matrix('relative frame: inverse',matmul(cinv,c),eye,1.0e-15_wp)
            call compare_matrix('relative frame: inverse derivative',cdotinv,transpose(cdot),0.0_wp)
            ! check the derivative using finite differences:
            rvp = [r+dt*v+0.5_wp*dt**2*a, v+dt*a]
            rvm = [r-dt*v+0.5_wp*dt**2*a, v-dt*a]
            call get_frame(iframe,.false.,rvp(1:3),rvp(4:6),c2,dum)
            call get_frame(iframe,.false.,rvm(1:3),rvm(4:6),c1,dum)
            call compare_matrix('relative frame: derivative',cdot,(c2-c1)/(2.0_wp*dt),1.0e-11_wp)
        end do

        ! the acceleration isn't necessary for conic motion:
        a = -mu_earth/norm2(r)**3*r
        call get_frame(iframe,.false.,r,v,c,cdot)
        call get_frame(iframe,.false.,r,v,c1,c2,a)
        call compare_matrix('relative frame: conic',cdot,c2,1.0e-18_wp)
    end do

    end subroutine test_relative_frames
!*****************************************************************************************

!*****************************************************************************************
!>
!  Transform a chaser state to one of the relative frames (or back).

    subroutine to_frame(iframe,rt,rv,dr,dv)
    integer,intent(in) :: iframe                        !! 1=LVLH, 2=RSW, 3=VUW
    real(wp),dimension(6),intent(in) :: rt              !! target IJK state
    real(wp),dimension(6),intent(in) :: rv              !! chaser IJK state
    real(wp),dimension(3),intent(out) :: dr             !! relative position
    real(wp),dimension(3),intent(out),optional :: dv    !! relative velocity
    select case (iframe)
    case(1); call from_ijk_to_lvlh(mu_earth,rt(1:3),rt(4:6),rv(1:3),rv(4:6),dr,dv)
    case(2); call from_ijk_to_rsw( mu_earth,rt(1:3),rt(4:6),rv(1:3),rv(4:6),dr,dv)
    case(3); call from_ijk_to_vuw( mu_earth,rt(1:3),rt(4:6),rv(1:3),rv(4:6),dr,dv)
    end select
    end subroutine to_frame

    subroutine from_frame(iframe,rt,dr,dv,r,v)
    integer,intent(in) :: iframe                        !! 1=LVLH, 2=RSW, 3=VUW
    real(wp),dimension(6),intent(in) :: rt              !! target IJK state
    real(wp),dimension(3),intent(in) :: dr              !! relative position
    real(wp),dimension(3),intent(in) :: dv              !! relative velocity
    real(wp),dimension(3),intent(out) :: r              !! chaser IJK position
    real(wp),dimension(3),intent(out),optional :: v     !! chaser IJK velocity
    select case (iframe)
    case(1); call from_lvlh_to_ijk(mu_earth,rt(1:3),rt(4:6),dr,dv,r,v)
    case(2); call from_rsw_to_ijk( mu_earth,rt(1:3),rt(4:6),dr,dv,r,v)
    case(3); call from_vuw_to_ijk( mu_earth,rt(1:3),rt(4:6),dr,dv,r,v)
    end select
    end subroutine from_frame
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for the state transformations in [[relative_motion_module]].

    subroutine test_relative_states()

    real(wp),dimension(6),parameter :: rt = [7000.0_wp,1000.0_wp,-2000.0_wp,-1.0_wp,6.0_wp,5.0_wp] !! target
    real(wp),dimension(6),parameter :: rv = rt + [30.0_wp,-50.0_wp,20.0_wp,0.1_wp,0.05_wp,-0.2_wp] !! chaser
    real(wp),parameter :: dt = 0.1_wp !! [sec]

    real(wp),dimension(6) :: rt1,rt2,rv1,rv2
    real(wp),dimension(3) :: dr,dv,dr1,dr2,dr_only,r,v,dr_lvlh,dv_lvlh,dr_rsw,dv_rsw
    integer :: iframe

    do iframe = 1, 3

        call to_frame(iframe,rt,rv,dr,dv)
        call compare('relative state: distance',[norm2(dr)],[norm2(rv(1:3)-rt(1:3))],1.0e-11_wp)

        ! only the position:
        call to_frame(iframe,rt,rv,dr_only)
        call compare('relative state: position only',dr_only,dr,0.0_wp)

        ! convert back:
        call from_frame(iframe,rt,dr,dv,r,v)
        call compare('relative state: round trip',[r,v],rv,1.0e-11_wp)
        call from_frame(iframe,rt,dr,dv,r)
        call compare('relative state: round trip (position only)',r,rv(1:3),1.0e-11_wp)

        ! the relative velocity is the derivative of the relative position:
        call propagate(mu_earth,rt, dt,rt2)
        call propagate(mu_earth,rt,-dt,rt1)
        call propagate(mu_earth,rv, dt,rv2)
        call propagate(mu_earth,rv,-dt,rv1)
        call to_frame(iframe,rt2,rv2,dr2)
        call to_frame(iframe,rt1,rv1,dr1)
        call compare('relative state: velocity',dv,(dr2-dr1)/(2.0_wp*dt),1.0e-8_wp)

        if (iframe==1) then
            dr_lvlh = dr; dv_lvlh = dv
        else if (iframe==2) then
            dr_rsw = dr; dv_rsw = dv
        end if

    end do

    ! LVLH <-> RSW:
    call from_lvlh_to_rsw(dr_lvlh,dv_lvlh,dr,dv)
    call compare('from_lvlh_to_rsw',[dr,dv],[dr_rsw,dv_rsw],1.0e-11_wp)
    call from_rsw_to_lvlh(dr_rsw,dv_rsw,dr,dv)
    call compare('from_rsw_to_lvlh',[dr,dv],[dr_lvlh,dv_lvlh],1.0e-11_wp)

    end subroutine test_relative_states
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for [[cw_propagator]].

    subroutine test_cw()

    real(wp),dimension(6),parameter :: x0 = [1.0_wp,-2.0_wp,0.5_wp,1.0e-3_wp,-2.0e-3_wp,1.0e-3_wp]
    real(wp),parameter :: n = 1.1e-3_wp !! mean motion

    real(wp),dimension(6) :: x1,x2

    x1 = cw_equations(x0,1000.0_wp,n)
    n_reports = 0
    call cw_propagator(0.0_wp,x0,300.0_wp,n,1000.0_wp,x2,report=cw_report)
    call compare('cw_propagator',x2,x1,1.0e-13_wp)
    call check(n_reports==5,'cw_propagator: number of reports')
    call compare('cw_propagator: last report',[t_last],[1000.0_wp],0.0_wp)

    ! backwards, without the report:
    call cw_propagator(1000.0_wp,x1,300.0_wp,n,0.0_wp,x2)
    call compare('cw_propagator: backwards',x2,x0,1.0e-12_wp)

    ! nothing to do:
    call cw_propagator(0.0_wp,x0,0.0_wp,n,1000.0_wp,x2)
    call compare('cw_propagator: zero step',x2,x0,0.0_wp)
    call compare('cw_equations: zero step',cw_equations(x0,0.0_wp,n),x0,0.0_wp)

    end subroutine test_cw

    subroutine cw_report(t,rv) !! report function for [[cw_propagator]]
    real(wp),intent(in)              :: t
    real(wp),dimension(6),intent(in) :: rv
    n_reports = n_reports + 1
    t_last = t
    call compare('cw_propagator: reported point',rv,&
                 cw_equations([1.0_wp,-2.0_wp,0.5_wp,1.0e-3_wp,-2.0e-3_wp,1.0e-3_wp],t,1.1e-3_wp),1.0e-13_wp)
    end subroutine cw_report
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for [[olson]], [[heikkinen]], [[great_circle_distance]], and [[geocentric_radius]].

    subroutine test_cartesian_to_geodetic()

    real(wp),parameter :: a = 6378.137_wp         !! WGS84 [km]
    real(wp),parameter :: b = 6356.7523142_wp     !! WGS84 [km]

    real(wp),dimension(4),parameter :: hs = [-5.0_wp,0.0_wp,400.0_wp,36000.0_wp]
    real(wp),dimension(3) :: r,r2
    real(wp) :: lat,lon,h,lat2,lon2,h2
    integer :: ilat,ilon,ih

    do ilat = -8, 8
        do ilon = -2, 2
            do ih = 1, size(hs)
                lat = ilat*11.0_wp*deg2rad
                lon = ilon*80.0_wp*deg2rad
                h   = hs(ih)
                call geodetic_to_cartesian(a,b,lat,lon,h,r)
                call heikkinen(r,a,b,h2,lon2,lat2)
                call compare('heikkinen',[h2,lon2,lat2],[h,lon,lat],1.0e-8_wp)
                ! this is an approximate method, accurate near the earth:
                call olson(r,a,b,h2,lon2,lat2)
                call compare('olson',[h2,lon2,lat2],[h,lon,lat],1.0e-6_wp)
                if (h==0.0_wp) call compare('geocentric_radius',[geocentric_radius(a,b,lat)],[norm2(r)],1.0e-11_wp)
            end do
        end do
    end do

    ! too close to the center of the earth:
    call olson([1.0_wp,2.0_wp,3.0_wp],a,b,h2,lon2,lat2)
    call compare('olson: invalid',[h2,lon2,lat2],[-1.0e7_wp,0.0_wp,0.0_wp],0.0_wp)

    call compare('geocentric_radius: pole and equator',[geocentric_radius(a,b,halfpi),geocentric_radius(a,b,0.0_wp)],&
                 [b,a],1.0e-11_wp)
    call compare('geocentric_radius: zero',[geocentric_radius(0.0_wp,0.0_wp,0.0_wp)],[0.0_wp],0.0_wp)

    ! great circle distance is the angle between the two vectors:
    do ilat = -8, 8
        do ilon = -4, 4
            lat = ilat*11.0_wp*deg2rad
            lon = ilon*44.0_wp*deg2rad
            r  = spherical_to_cartesian(a,lon,lat)
            r2 = spherical_to_cartesian(a,1.0_wp,0.5_wp)
            call compare('great_circle_distance',[great_circle_distance(a,lon,lat,1.0_wp,0.5_wp)],&
                         [a*angle_between_vectors(r,r2)],1.0e-10_wp)
        end do
    end do

    end subroutine test_cartesian_to_geodetic
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for [[inverse]] and [[direct]], including points that are almost antipodal.

    subroutine test_geodesics()

    real(wp),parameter :: a  = 6378137.0_wp          !! WGS84 [m]
    real(wp),parameter :: rf = 298.257223563_wp      !! WGS84

    real(wp) :: faz,baz,s,sig,lam,lat2,lon2,baz2
    integer :: it,kind,i,j

    ! known distances for points that are almost antipodal:
    call inverse(a,rf,0.0_wp,0.0_wp,0.5_wp*deg2rad,179.5_wp*deg2rad,faz,baz,s,it,sig,lam,kind)
    write(*,*) 'antipodal distances: ', kind, s
    call compare('inverse: antipodal',[s],[19936288.579_wp],1.0e-3_wp)
    call inverse(a,rf,0.0_wp,0.0_wp,0.5_wp*deg2rad,179.7_wp*deg2rad,faz,baz,s,it,sig,lam,kind)
    write(*,*) 'antipodal distances: ', kind, s
    call check(kind==2,'inverse: should be antipodal')
    call compare('inverse: antipodal',[s],[19944127.421_wp],1.0e-3_wp)

    ! the direct solution goes from the first point to the second one:
    do i = -3, 3
        do j = 0, 6
            call inverse(a,rf,0.3_wp*i,0.0_wp,0.1_wp+0.2_wp*i,0.52_wp*j+0.01_wp,faz,baz,s,it,sig,lam,kind)
            call direct(a,1.0_wp/rf,0.3_wp*i,0.0_wp,faz,s,lat2,lon2,baz2)
            call compare('inverse/direct',[lat2,wrap_angle(lon2-(0.52_wp*j+0.01_wp))],[0.1_wp+0.2_wp*i,0.0_wp],1.0e-9_wp)
        end do
    end do
    do i = -1, 1, 2
        call inverse(a,rf,0.2_wp,0.0_wp,-0.201_wp,i*3.135_wp,faz,baz,s,it,sig,lam,kind)
        write(*,*) 'kind, distance, azimuths: ', kind, s, faz, baz
        call direct(a,1.0_wp/rf,0.2_wp,0.0_wp,faz,s,lat2,lon2,baz2)
        call compare('inverse/direct: antipodal',[lat2,wrap_angle(lon2-i*3.135_wp)],[-0.201_wp,0.0_wp],1.0e-9_wp)
        call compare('inverse/direct: back azimuth',[wrap_angle(baz-baz2)],[0.0_wp],1.0e-7_wp)
    end do

    ! along the equator and a meridian:
    call inverse(a,rf,0.0_wp,0.0_wp,0.0_wp,1.0_wp,faz,baz,s,it,sig,lam,kind)
    call compare('inverse: equator',[s,faz],[a,halfpi],1.0e-6_wp)
    call direct(a,1.0_wp/rf,0.0_wp,0.0_wp,halfpi,a,lat2,lon2,baz2)
    call compare('direct: equator',[lat2,lon2],[0.0_wp,1.0_wp],1.0e-12_wp)
    call inverse(a,rf,-halfpi,0.0_wp,halfpi,0.0_wp,faz,baz,s,it,sig,lam,kind)
    call compare('inverse: pole to pole',[s],[20003931.4586_wp],1.0e-3_wp)

    end subroutine test_geodesics
!*****************************************************************************************

!*****************************************************************************************
!>
!  Special cases for the event finding in [[rk_module]].

    subroutine test_rk_event()

    type(rk8_10_class) :: s
    real(wp),dimension(1) :: xf
    real(wp) :: tf,gf
    real(wp),parameter :: tol = 1.0e-13_wp

    ! x = cos(t). the event is x=0
    call s%initialize(n=1,f=deriv,g=event)
    call s%integrate_to_event(0.0_wp,[1.0_wp],0.1_wp,10.0_wp,tol,tf,xf,gf)
    call compare('rk event',[tf,gf],[halfpi,0.0_wp],1.0e-10_wp)

    ! backward:
    call s%integrate_to_event(0.0_wp,[1.0_wp],0.1_wp,-10.0_wp,tol,tf,xf,gf)
    call compare('rk event: backward',[tf,gf],[-halfpi,0.0_wp],1.0e-10_wp)

    ! the root at the initial time is ignored:
    call s%integrate_to_event(halfpi,[0.0_wp],0.1_wp,10.0_wp,tol,tf,xf,gf)
    call compare('rk event: next event',[tf,gf],[3.0_wp*halfpi,0.0_wp],1.0e-10_wp)

    ! not found:
    call s%integrate_to_event(0.0_wp,[1.0_wp],0.3_wp,1.0_wp,tol,tf,xf,gf)
    call compare('rk event: not found',[tf,gf],[1.0_wp,cos(1.0_wp)],1.0e-9_wp)
    call s%integrate_to_event(halfpi,[0.0_wp],1.0_wp,halfpi+0.5_wp,tol,tf,xf,gf)
    call compare('rk event: not found (one step)',[tf,gf],[halfpi+0.5_wp,-sin(0.5_wp)],1.0e-9_wp)

    ! the first step goes from one root to the next one:
    call s%integrate_to_event(halfpi,[0.0_wp],pi,10.0_wp,1.0_wp,tf,xf,gf)
    call compare('rk event: first step lands on a root',[tf],[3.0_wp*halfpi],1.0e-14_wp)

    ! nothing to do:
    call s%integrate_to_event(0.5_wp,[2.0_wp],0.1_wp,0.5_wp,tol,tf,xf,gf)
    call compare('rk event: no time',[tf,xf,gf],[0.5_wp,2.0_wp,2.0_wp],0.0_wp)
    call s%integrate(0.0_wp,[1.0_wp],0.0_wp,1.0_wp,xf)
    call compare('rk integrate: zero step',xf,[1.0_wp],0.0_wp)

    end subroutine test_rk_event

    subroutine deriv(me,t,x,xdot) !! derivative function for [[test_rk_event]]
    class(rk_class),intent(inout)        :: me
    real(wp),intent(in)                  :: t
    real(wp),dimension(me%n),intent(in)  :: x
    real(wp),dimension(me%n),intent(out) :: xdot
    xdot = -sin(t)
    end subroutine deriv

    subroutine event(me,t,x,g) !! event function for [[test_rk_event]]
    class(rk_class),intent(inout)        :: me
    real(wp),intent(in)                  :: t
    real(wp),dimension(me%n),intent(in)  :: x
    real(wp),intent(out)                 :: g
    g = x(1)
    end subroutine event
!*****************************************************************************************

!*****************************************************************************************
end program astro_tests
!*****************************************************************************************
