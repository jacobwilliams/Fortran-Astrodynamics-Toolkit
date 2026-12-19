!*****************************************************************************************
!>
!  Unit tests for the lighting routines, the ephemerides, and what the
!  other routines do when there is no ephemeris data:
!
!  * [[lighting_module]]
!  * [[standish_module]]
!  * [[jpl_ephemeris_module]]
!  * [[transformation_module]]

module ephemeris_lighting_tests_module

    use fortran_astrodynamics_toolkit, wp => fat_wp

    implicit none

    real(wp),parameter :: au = 149597870.7_wp !! [km]

    type,extends(ephemeris_class) :: linear_ephemeris
        !! A simple ephemeris for the Sun and the Earth, where they move with a constant velocity.
        !! There are no other bodies. All states are w.r.t. the solar system barycenter.
        real(wp),dimension(6) :: rv_sun   = [5.0e5_wp,-3.0e5_wp,1.0e5_wp,0.0_wp,0.0_wp,0.0_wp]
        real(wp),dimension(6) :: rv_earth = [5.0e5_wp+au,-3.0e5_wp,1.0e5_wp,0.0_wp,0.0_wp,0.0_wp]
        integer :: n_calls   = 0  !! number of calls
        integer :: fail_call = 0  !! if >0, then fail on this call
    contains
        procedure :: get_rv => linear_ephemeris_rv
        procedure :: get_r  => linear_ephemeris_r
    end type linear_ephemeris

    contains

    subroutine linear_ephemeris_rv(me,et,targ,obs,rv,status_ok)
        class(linear_ephemeris),intent(inout) :: me
        real(wp),intent(in)                   :: et
        type(celestial_body),intent(in)       :: targ
        type(celestial_body),intent(in)       :: obs
        real(wp),dimension(6),intent(out)     :: rv
        logical,intent(out)                   :: status_ok
        real(wp),dimension(6) :: rv1,rv2
        logical :: ok1,ok2
        me%n_calls = me%n_calls + 1
        call get(targ,rv1,ok1)
        call get(obs,rv2,ok2)
        status_ok = ok1 .and. ok2 .and. me%n_calls/=me%fail_call
        rv = 0.0_wp
        if (status_ok) rv = rv1 - rv2
        contains
            subroutine get(b,x,ok) !! state w.r.t. the barycenter
            type(celestial_body),intent(in) :: b
            real(wp),dimension(6),intent(out) :: x
            logical,intent(out) :: ok
            ok = .true.
            x = 0.0_wp
            if (b==body_sun) then
                x = me%rv_sun
            else if (b==body_earth) then
                x = me%rv_earth
            else
                ok = b==body_ssb
            end if
            x(1:3) = x(1:3) + et*x(4:6)
            end subroutine get
    end subroutine linear_ephemeris_rv

    subroutine linear_ephemeris_r(me,et,targ,obs,r,status_ok)
        class(linear_ephemeris),intent(inout) :: me
        real(wp),intent(in)                   :: et
        type(celestial_body),intent(in)       :: targ
        type(celestial_body),intent(in)       :: obs
        real(wp),dimension(3),intent(out)     :: r
        logical,intent(out)                   :: status_ok
        real(wp),dimension(6) :: rv
        call me%get_rv(et,targ,obs,rv,status_ok)
        r = rv(1:3)
    end subroutine linear_ephemeris_r

end module ephemeris_lighting_tests_module

program ephemeris_lighting_tests

    use ephemeris_lighting_tests_module

    implicit none

    real(wp),parameter :: rs = 696000.0_wp !! radius of the sun [km]
    real(wp),parameter :: re = 6378.0_wp   !! radius of the earth [km]

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' ephemeris_lighting_tests'
    write(*,*) '---------------'
    write(*,*) ''

    call test_solar_fraction()
    call test_solar_fraction_special_cases()
    call test_cubic_shadow_model()
    call test_apparent_position()
    call test_get_sun_fraction()
    call test_standish()
    call test_jpl_ephemeris()
    call test_jpl_ephemeris_errors()
    call test_transformation_errors()

    write(*,*) ''
    write(*,*) 'all ephemeris_lighting_tests passed'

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
        error stop 'ephemeris_lighting_tests failed'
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
        error stop 'ephemeris_lighting_tests failed'
    end if

    end subroutine compare
!*****************************************************************************************

!*****************************************************************************************
!>
!  Call one of the solar fraction routines.

    subroutine get_fraction(model,d_s,r_s,d_p,r_p,fraction,info)

    integer,intent(in) :: model !! 1-3
    real(wp),dimension(3),intent(in) :: d_s,d_p !! vectors from the spacecraft to the sun and planet
    real(wp),intent(in) :: r_s,r_p !! radii
    real(wp),intent(out) :: fraction
    character(len=:),allocatable,intent(out) :: info

    real(wp) :: fraction2

    select case (model)
    case(1)
        call solar_fraction(d_s,r_s,d_p,r_p,fraction,info)
        call solar_fraction(d_s,r_s,d_p,r_p,fraction2)
    case(2)
        call solar_fraction_alt(d_s,r_s,d_p,r_p,fraction,info)
        call solar_fraction_alt(d_s,r_s,d_p,r_p,fraction2)
    case(3)
        call solar_fraction_alt2(d_s,r_s,d_p,r_p,fraction,info)
        call solar_fraction_alt2(d_s,r_s,d_p,r_p,fraction2)
    end select

    call compare('solar fraction without info',[fraction2],[fraction],0.0_wp)

    end subroutine get_fraction
!*****************************************************************************************

!*****************************************************************************************
!>
!  Fraction of a disk (of radius 1) that is not covered by another one,
!  by integrating over strips. Only for small angles.

    pure function visible_fraction(r,d) result(f)

    real(wp),intent(in) :: r !! radius of the other disk
    real(wp),intent(in) :: d !! distance between the centers
    real(wp) :: f

    integer,parameter :: n = 100000
    integer :: i
    real(wp) :: a,x,y1,y2,hidden

    hidden = 0.0_wp
    do i = 1, n
        ! (using x=sin(a), to avoid the singularities at the edge)
        a = -halfpi + (i-0.5_wp)*pi/n
        x = sin(a)
        y1 = cos(a)
        y2 = r**2 - (x-d)**2
        if (y2>0.0_wp) hidden = hidden + 2.0_wp*min(y1,sqrt(y2))*cos(a)*pi/n
    end do
    f = 1.0_wp - hidden/pi

    end function visible_fraction
!*****************************************************************************************

!*****************************************************************************************
!>
!  Go across the shadow of the Earth, and compare the three
!  models to the area of the sun that is visible.

    subroutine test_solar_fraction()

    real(wp),dimension(2),parameter :: x = [42000.0_wp,2.0e6_wp] !! distance behind the earth.
                                                                 !! (the second one is beyond the umbra)
    real(wp),dimension(3) :: d_s,d_p
    real(wp) :: theta_s,theta_p,d,fraction,expected
    character(len=:),allocatable :: info,expected_info
    integer :: i,j,model

    do i = 1, size(x)
        theta_s = asin(rs/(au+x(i)))
        theta_p = asin(re/x(i))
        do j = 0, 12
            ! angular separation of the sun and earth:
            d = (theta_s+theta_p)*j/10.0_wp
            d_s = (au+x(i))*[-1.0_wp,0.0_wp,0.0_wp]
            d_p = x(i)*[-cos(d),sin(d)*0.6_wp,sin(d)*0.8_wp]
            if (d>=theta_s+theta_p) then
                expected = 1.0_wp
                expected_info = 'full sun'
            else if (d<=theta_p-theta_s) then
                expected = 0.0_wp
                expected_info = 'umbra'
            else if (d<=theta_s-theta_p) then
                expected = 1.0_wp - (theta_p/theta_s)**2
                expected_info = 'antumbra'
            else
                expected = visible_fraction(theta_p/theta_s,d/theta_s)
                expected_info = 'penumbra'
            end if
            do model = 1, 3
                call get_fraction(model,d_s,rs,d_p,re,fraction,info)
                if (j==10) cycle ! right on the edge
                call compare('solar fraction: '//expected_info,[fraction],[expected],1.0e-4_wp)
                call check(index(info,expected_info)==1,'solar fraction: info: '//info//' /= '//expected_info)
            end do
        end do
    end do

    ! very close to the edges of the shadow. the fraction must be continuous there:
    do i = 1, size(x)
        theta_s = asin(rs/(au+x(i)))
        theta_p = asin(re/x(i))
        d_s = (au+x(i))*[-1.0_wp,0.0_wp,0.0_wp]
        do j = -2000, 2000
            do model = 1, 3
                ! outer edge:
                d = theta_s + theta_p + j*1.0e-14_wp
                d_p = x(i)*[-cos(d),sin(d)*0.6_wp,sin(d)*0.8_wp]
                call get_fraction(model,d_s,rs,d_p,re,fraction,info)
                call compare('solar fraction: outer edge',[fraction],[1.0_wp],1.0e-3_wp)
                ! inner edge (umbra or antumbra):
                d = abs(theta_s - theta_p) + j*1.0e-14_wp
                d_p = x(i)*[-cos(d),sin(d)*0.6_wp,sin(d)*0.8_wp]
                call get_fraction(model,d_s,rs,d_p,re,fraction,info)
                call compare('solar fraction: inner edge',[fraction],&
                             [max(0.0_wp,1.0_wp-(theta_p/theta_s)**2)],0.05_wp)
            end do
        end do
    end do

    end subroutine test_solar_fraction
!*****************************************************************************************

!*****************************************************************************************
!>
!  Special cases for the solar fraction models.

    subroutine test_solar_fraction_special_cases()

    real(wp) :: fraction
    character(len=:),allocatable :: info
    integer :: model

    do model = 1, 3
        ! the planet is on the other side:
        call get_fraction(model,[-au,0.0_wp,0.0_wp],rs,[1.0e5_wp,0.0_wp,0.0_wp],re,fraction,info)
        call compare('solar fraction: sunny side',[fraction],[1.0_wp],0.0_wp)
        call check(info=='full sun','solar fraction: sunny side: '//info)

        ! the planet is behind the sun:
        call get_fraction(model,[-au,0.0_wp,0.0_wp],rs,[-2.0_wp*au,0.0_wp,0.0_wp],re,fraction,info)
        call compare('solar fraction: planet behind the sun',[fraction],[1.0_wp],0.0_wp)

        ! inside one of the bodies:
        call get_fraction(model,[-rs/2.0_wp,0.0_wp,0.0_wp],rs,[-rs/4.0_wp,0.0_wp,0.0_wp],re,fraction,info)
        call compare('solar fraction: inside sun',[fraction],[1.0_wp],0.0_wp)
        call check(info=='inside Sun','solar fraction: inside sun: '//info)
        call get_fraction(model,[-au,0.0_wp,0.0_wp],rs,[-re/2.0_wp,0.0_wp,0.0_wp],re,fraction,info)
        call compare('solar fraction: inside planet',[fraction],[0.0_wp],0.0_wp)
        call check(info=='inside Planet','solar fraction: inside planet: '//info)
    end do

    ! no planet:
    call get_fraction(1,[-au,0.0_wp,0.0_wp],rs,[-1.0e5_wp,0.0_wp,0.0_wp],0.0_wp,fraction,info)
    call compare('solar fraction: no radius',[fraction],[1.0_wp],0.0_wp)

    ! the two bodies are the same size:
    call get_fraction(1,[-1000.0_wp,0.0_wp,0.0_wp],1.0_wp,[-100.0_wp,0.0_wp,0.0_wp],1.0_wp,fraction,info)
    call compare('solar fraction: same size',[fraction],[0.0_wp],0.0_wp)

    ! exactly on the apex of the shadow cone:
    call get_fraction(1,[-40.0_wp,0.0_wp,0.0_wp],10.0_wp,[-20.0_wp,0.0_wp,0.0_wp],5.0_wp,fraction,info)
    call compare('solar fraction: apex',[fraction],[0.0_wp],0.0_wp)
    call check(info=='umbra','solar fraction: apex: '//info)

    ! the planet is larger than the sun:
    call get_fraction(1,[-100.0_wp,0.0_wp,0.0_wp],1.0_wp,[-10.0_wp,0.0_wp,0.0_wp],2.0_wp,fraction,info)
    call compare('solar fraction: large planet',[fraction],[0.0_wp],0.0_wp)
    call check(info=='umbra','solar fraction: large planet: '//info)

    end subroutine test_solar_fraction_special_cases
!*****************************************************************************************

!*****************************************************************************************
!>
!  The cubic shadow model is zero on the edge of the shadow, and -1 at the center.

    subroutine test_cubic_shadow_model()

    real(wp),dimension(3) :: r_sun,r_planet
    real(wp) :: frac,frac2,fraction,d,sin_penumbra,apex,x,y
    integer :: i

    ! center line:
    call cubic_shadow_model([-au-1.0e5_wp,0.0_wp,0.0_wp],rs,[-1.0e5_wp,0.0_wp,0.0_wp],re,frac)
    call compare('cubic_shadow_model: center',[frac],[-1.0_wp],1.0e-12_wp)

    ! penumbra cone: the apex is between the bodies
    sin_penumbra = (rs+re)/au
    apex = re/sin_penumbra ! distance from the earth to the apex
    do i = 1, 5
        x = i*20000.0_wp ! distance behind the earth
        do d = -1.0_wp, 1.0_wp, 1.0_wp
            y = (apex+x)*tan(asin(sin_penumbra)) + d ! 1 km inside, on, and outside the shadow
            r_planet = -[x,y*0.6_wp,y*0.8_wp]
            r_sun    = r_planet - [au,0.0_wp,0.0_wp]
            call cubic_shadow_model(r_sun,rs,r_planet,re,frac)
            if (d==0.0_wp) then
                call compare('cubic_shadow_model: edge',[frac],[0.0_wp],1.0e-7_wp)
            else
                call check(sign(1.0_wp,frac)==d,'cubic_shadow_model: sign')
                ! it must agree with the other models:
                call solar_fraction(r_sun,rs,r_planet,re,fraction)
                call check((fraction<1.0_wp) .eqv. (d<0.0_wp),'cubic_shadow_model: solar_fraction')
            end if
            ! no bubble:
            call cubic_shadow_model(r_sun,rs,r_planet,re,frac2,0.0_wp)
            call compare('cubic_shadow_model: zero bubble',[frac2],[frac],0.0_wp)
            ! the bubble moves the point toward the center of the shadow:
            call cubic_shadow_model(r_sun,rs,r_planet,re,frac2,100.0_wp)
            call check(frac2<frac,'cubic_shadow_model: bubble')
        end do
    end do

    ! inside the body is the same as on the surface:
    call cubic_shadow_model([-au-100.0_wp,0.0_wp,0.0_wp],rs,[-100.0_wp,0.0_wp,0.0_wp],re,frac)
    call check(frac<0.0_wp,'cubic_shadow_model: inside the body (dark side)')
    call cubic_shadow_model([-au+100.0_wp,0.0_wp,0.0_wp],rs,[100.0_wp,0.0_wp,0.0_wp],re,frac)
    call check(frac>0.0_wp,'cubic_shadow_model: inside the body (sunny side)')

    end subroutine test_cubic_shadow_model
!*****************************************************************************************

!*****************************************************************************************
!>
!  Light time and stellar aberration corrections.

    subroutine test_apparent_position()

    type(linear_ephemeris) :: eph
    real(wp),dimension(6) :: rv_obs,rv_ssb
    real(wp),dimension(3) :: r,r_geo,r_lt,v
    real(wp) :: lt,phi
    logical :: status_ok
    real(wp),parameter :: et = 1000.0_wp

    ! observer and target not moving: no corrections
    rv_obs = [1.0e7_wp,2.0e7_wp,-1.0e7_wp,0.0_wp,0.0_wp,0.0_wp]
    r_geo = eph%rv_earth(1:3) - rv_obs(1:3)
    call apparent_position(eph,body_earth,et,rv_obs,r,status_ok)
    call check(status_ok,'apparent_position')
    call compare('apparent_position: no motion',r,r_geo,1.0e-7_wp)

    ! target is moving: where it was when the light left
    eph%rv_earth(4:6) = [10.0_wp,-20.0_wp,15.0_wp]
    r_geo = eph%rv_earth(1:3) + et*eph%rv_earth(4:6) - rv_obs(1:3)
    lt = norm2(r_geo)/c_light
    r_lt = r_geo - lt*eph%rv_earth(4:6)
    call apparent_position(eph,body_earth,et,rv_obs,r,status_ok)
    call check(status_ok,'apparent_position')
    call compare('apparent_position: light time',r,r_lt,1.0e-6_wp)

    ! observer is also moving: the target is displaced toward the velocity
    v = [5.0_wp,30.0_wp,10.0_wp]
    rv_obs(4:6) = v
    call apparent_position(eph,body_earth,et,rv_obs,r,status_ok)
    call check(status_ok,'apparent_position')
    call compare('apparent_position: aberration: distance',[norm2(r)],[norm2(r_lt)],1.0e-6_wp)
    phi = asin(norm2(cross(unit(r_lt),v))/c_light)
    call compare('apparent_position: aberration: angle',[angle_between_vectors(r,r_lt)],[phi],1.0e-12_wp)
    call compare('apparent_position: aberration: in plane',[dot_product(unit(r),ucross(r_lt,v))],[0.0_wp],1.0e-14_wp)
    call check(angle_between_vectors(r,v)<angle_between_vectors(r_lt,v),'apparent_position: aberration: direction')

    ! moving along the line of sight: no aberration
    rv_obs(4:6) = 30.0_wp*[1.0_wp,0.0_wp,0.0_wp]
    eph%rv_earth = [1.0e8_wp,2.0e7_wp,-1.0e7_wp,0.0_wp,0.0_wp,0.0_wp]
    call apparent_position(eph,body_earth,et,rv_obs,r,status_ok)
    call compare('apparent_position: line of sight',r,eph%rv_earth(1:3)-rv_obs(1:3),0.0_wp)

    ! spacecraft state w.r.t. the barycenter:
    eph%rv_earth(4:6) = [1.0_wp,2.0_wp,3.0_wp]
    call from_j2000body_to_j2000ssb(body_earth,eph,et,rv_obs,rv_ssb)
    call compare('from_j2000body_to_j2000ssb',rv_ssb,&
                 rv_obs+eph%rv_earth+[et*eph%rv_earth(4:6),0.0_wp,0.0_wp,0.0_wp],1.0e-7_wp)

    ! errors:
    call apparent_position(eph,body_mars,et,rv_obs,r,status_ok)
    call check(.not. status_ok,'apparent_position: no ephemeris')
    eph%n_calls = 0; eph%fail_call = 2
    call apparent_position(eph,body_earth,et,rv_obs,r,status_ok)
    call check(.not. status_ok,'apparent_position: no ephemeris for the second call')

    end subroutine test_apparent_position
!*****************************************************************************************

!*****************************************************************************************
!>
!  The high-level lighting routine.

    subroutine test_get_sun_fraction()

    type(linear_ephemeris) :: eph
    real(wp),dimension(6) :: rv
    real(wp) :: phi,phi_geo,phi_ref,y
    character(len=:),allocatable :: info
    integer :: model,i
    real(wp),parameter :: x = 42000.0_wp !! distance behind the earth [km]

    ! full sun, penumbra, and umbra:
    do i = 1, 3
        y = merge(0.0_wp,merge(re,2.0_wp*re,i==2),i==1)
        rv = [x,y,0.0_wp,0.0_wp,0.0_wp,0.0_wp]
        call solar_fraction([-au,0.0_wp,0.0_wp]-rv(1:3),rs,-rv(1:3),re,phi_ref)
        call check((i==1 .and. phi_ref==0.0_wp) .or. (i==3 .and. phi_ref==1.0_wp) .or. &
                   (i==2 .and. phi_ref>0.1_wp .and. phi_ref<0.9_wp), 'get_sun_fraction: test case')
        do model = 1, 4
            phi     = get_sun_fraction(body_earth,re,rs,eph,0.0_wp,rv,model,0.0_wp)
            phi_geo = get_sun_fraction(body_earth,re,rs,eph,0.0_wp,rv,model,0.0_wp,use_geometric=.true.)
            ! nothing is moving, so they are the same:
            call compare('get_sun_fraction: apparent/geometric',[phi],[phi_geo],1.0e-8_wp)
            if (model==1) then
                call check((phi<0.0_wp) .eqv. (phi_ref<1.0_wp),'get_sun_fraction: cubic shadow model')
            else
                call compare('get_sun_fraction',[phi],[phi_ref],1.0e-4_wp)
            end if
        end do
    end do

    phi = get_sun_fraction(body_earth,re,rs,eph,0.0_wp,rv,2,0.0_wp,use_geometric=.false.,info=info)
    call check(info=='full sun','get_sun_fraction: info')

    ! if the earth and the spacecraft are moving, then the sun is displaced by about
    ! 20 arcsec (1/90 of its radius), but not the earth relative to the spacecraft:
    eph%rv_earth(4:6) = [0.0_wp,30.0_wp,0.0_wp]
    rv = [x,re,0.0_wp,0.0_wp,0.0_wp,0.0_wp]
    phi     = get_sun_fraction(body_earth,re,rs,eph,0.0_wp,rv,2,0.0_wp)
    phi_geo = get_sun_fraction(body_earth,re,rs,eph,0.0_wp,rv,2,0.0_wp,use_geometric=.true.)
    ! the velocity is in the +y direction, so the sun is moved toward the spacecraft side of the earth:
    call check(phi>phi_geo .and. phi<phi_geo+0.05_wp,'get_sun_fraction: aberration')

    end subroutine test_get_sun_fraction
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for [[standish_ephemeris]].

    subroutine test_standish()

    type(standish_ephemeris) :: eph
    type(celestial_body),dimension(8),parameter :: planets = [body_mercury,body_venus,body_earth_moon_barycenter,&
                                                              body_mars,body_jupiter,body_saturn,body_uranus,body_neptune]
    real(wp),dimension(8),parameter :: sma = [0.387_wp,0.723_wp,1.0_wp,1.524_wp,5.203_wp,9.54_wp,19.19_wp,30.07_wp] !! [au]
    real(wp),dimension(8),parameter :: ecc = [0.206_wp,0.007_wp,0.017_wp,0.094_wp,0.049_wp,0.057_wp,0.047_wp,0.011_wp]
    real(wp),dimension(3) :: r,r1,r2
    real(wp),dimension(6) :: rv,rv2
    real(wp) :: et,d
    integer :: i,j
    logical :: status_ok
    real(wp),parameter :: dt = 3600.0_wp

    do j = 1, 3
        ! dates in both of the tables:
        et = jd_to_et(merge(2451545.0_wp,merge(2500000.0_wp,1500000.0_wp,j==2),j==1))
        do i = 1, size(planets)
            call eph%get_rv(et,planets(i),body_sun,rv,status_ok)
            call check(status_ok,'standish: status_ok')
            d = norm2(rv(1:3))/au
            call check(d>sma(i)*(1.0_wp-ecc(i)-0.02_wp) .and. d<sma(i)*(1.0_wp+ecc(i)+0.02_wp),'standish: distance')

            ! only the position:
            call eph%get_r(et,planets(i),body_sun,r,status_ok)
            call check(status_ok,'standish: status_ok')
            call compare('standish: get_r',r,rv(1:3),0.0_wp)

            ! the other direction:
            call eph%get_rv(et,body_sun,planets(i),rv2,status_ok)
            call check(status_ok,'standish: status_ok')
            call compare('standish: reversed',rv2,-rv,0.0_wp)

            ! velocity (approximate):
            call eph%get_r(et+dt,planets(i),body_sun,r2,status_ok)
            call eph%get_r(et-dt,planets(i),body_sun,r1,status_ok)
            call compare('standish: velocity',rv(4:6)/norm2(rv(4:6)),(r2-r1)/(2.0_wp*dt)/norm2(rv(4:6)),1.0e-3_wp)
        end do
    end do

    ! both of the tables give about the same answer at the end of the first one:
    call eph%get_r(jd_to_et(2470171.9999_wp),body_mars,body_jupiter,r1,status_ok)
    call eph%get_r(jd_to_et(2470172.0001_wp),body_mars,body_jupiter,r2,status_ok)
    call check(norm2(r2-r1)/norm2(r1)<1.0e-3_wp .and. norm2(r2-r1)>1000.0_wp,'standish: change of table')

    ! same body:
    call eph%get_rv(0.0_wp,body_mars,body_mars,rv,status_ok)
    call check(status_ok,'standish: same body: status_ok')
    call compare('standish: same body',rv,spread(0.0_wp,1,6),0.0_wp)
    call eph%get_r(0.0_wp,body_sun,body_sun,r,status_ok)
    call check(status_ok,'standish: same body: status_ok')
    call compare('standish: same body',r,spread(0.0_wp,1,3),0.0_wp)

    ! errors:
    call eph%get_rv(0.0_wp,body_moon,body_sun,rv,status_ok)
    call check(.not. status_ok,'standish: no data for the moon')
    call eph%get_r(0.0_wp,body_sun,body_moon,r,status_ok)
    call check(.not. status_ok,'standish: no data for the moon')
    call eph%get_rv(jd_to_et(3000000.0_wp),body_earth_moon_barycenter,body_sun,rv,status_ok)
    call check(.not. status_ok,'standish: date is out of range')

    end subroutine test_standish
!*****************************************************************************************

!*****************************************************************************************
!>
!  Tests for the nutations and librations in [[jpl_ephemeris]].

    subroutine test_jpl_ephemeris()

    use iso_fortran_env, only: real64

    type(jpl_ephemeris) :: eph
    logical :: status_ok,km
    real(real64),dimension(6) :: x,x1,x2,rv_au
    real(wp),dimension(6) :: rv,rv_km
    real(wp),dimension(3) :: r
    real(wp) :: tu !! time unit of the rates [days]
    integer :: i
    real(real64),parameter :: jd = 2451545.0_real64 !! J2000
    real(real64),parameter :: dt = 0.01_real64      !! [days]
    real(real64),parameter :: arcsec = acos(-1.0_real64)/648000.0_real64 !! [rad]

    do i = 1, 2

        km = i==1  ! use km and km/s, or au and au/day
        tu = merge(1.0_wp/86400.0_wp,1.0_wp,km)
        call eph%initialize('./eph/JPLEPH.405',km=km,status_ok=status_ok)
        call check(status_ok,'jpl ephemeris: initialize')

        ! nutation angles at J2000:
        call eph%get_state(jd,14,0,x,status_ok)
        write(*,*) 'nutations (arcsec): ', x(1:2)/arcsec
        call check(status_ok,'nutations: status_ok')
        call compare('nutations',real(x(1:2)/arcsec,wp),[-13.93_wp,-5.77_wp],0.02_wp)
        call eph%get_state(jd+dt,14,0,x2,status_ok)
        call eph%get_state(jd-dt,14,0,x1,status_ok)
        call compare('nutation rates',real(x(3:4),wp)/tu,real((x2(1:2)-x1(1:2))/(2.0_real64*dt),wp),1.0e-10_wp)

        ! lunar librations (euler angles). The rate of the last one is close to the mean motion:
        call eph%get_state(jd,15,0,x,status_ok)
        write(*,*) 'librations (rad): ', x(1:3)
        call check(status_ok,'librations: status_ok')
        call check(x(2)>0.3_real64 .and. x(2)<0.5_real64,'librations: inclination of the lunar equator')
        call compare('librations: rate',real(x(6:6),wp)/tu,[twopi/27.32_wp],0.01_wp)
        call eph%get_state(jd+dt,15,0,x2,status_ok)
        call eph%get_state(jd-dt,15,0,x1,status_ok)
        call compare('libration rates',real(x(4:6),wp)/tu,real((x2(1:3)-x1(1:3))/(2.0_real64*dt),wp),1.0e-8_wp)

        ! the ephemeris class methods are always in km and km/s:
        call eph%get_rv(jd_to_et(real(jd,wp)),body_mars,body_earth,rv,status_ok)
        call check(status_ok,'jpl ephemeris: get_rv')
        call eph%get_r(jd_to_et(real(jd,wp)),body_mars,body_earth,r,status_ok)
        call check(status_ok,'jpl ephemeris: get_r')
        call compare('jpl ephemeris: get_r',r/au,rv(1:3)/au,1.0e-14_wp)
        if (km) then
            rv_km = rv
        else
            call compare('jpl ephemeris: units (position)',rv(1:3)/au,rv_km(1:3)/au,1.0e-14_wp)
            call compare('jpl ephemeris: units (velocity)',rv(4:6),rv_km(4:6),1.0e-12_wp)
            call eph%get_state(jd,4,3,rv_au,status_ok) ! mars w.r.t. earth
            call compare('jpl ephemeris: au',real(rv_au,wp),&
                         [rv_km(1:3)/au,rv_km(4:6)/au*86400.0_wp],1.0e-9_wp)
        end if

        call eph%close()

    end do

    end subroutine test_jpl_ephemeris
!*****************************************************************************************

!*****************************************************************************************
!>
!  Error cases for [[jpl_ephemeris]].

    subroutine test_jpl_ephemeris_errors()

    use iso_fortran_env, only: real64

    type(jpl_ephemeris) :: eph,eph2
    logical :: status_ok
    real(wp),dimension(6) :: rv
    real(wp),dimension(3) :: r
    real(real64),dimension(6) :: x
    character(len=6),dimension(1000) :: names
    real(real64),dimension(1000) :: vals
    real(real64),dimension(3) :: ss
    integer :: n,iunit
    character(len=*),parameter :: temp_file = 'ephemeris_lighting_tests_temp.bin'
    type(celestial_body),parameter :: not_a_body = celestial_body(12345,'not a body',0.0_wp)

    ! not initialized:
    call eph%get_state(2451545.0_real64,3,11,x,status_ok)
    call check(.not. status_ok,'jpl ephemeris: not initialized')
    call eph%get_constants(names,vals,ss,n)
    call check(n==0,'jpl ephemeris: no constants')

    ! no file:
    call eph2%initialize('./eph/this_file_does_not_exist',status_ok=status_ok)
    call check(.not. status_ok,'jpl ephemeris: missing file')

    ! not an ephemeris file:
    open(newunit=iunit,file=temp_file,status='replace',action='write')
    write(iunit,'(A)') 'this is not an ephemeris file'
    close(iunit)
    call eph2%initialize(temp_file,status_ok=status_ok)
    call check(.not. status_ok,'jpl ephemeris: invalid file')
    call eph2%close()
    open(newunit=iunit,file=temp_file,status='old')
    close(iunit,status='delete')

    call eph%initialize('./eph/JPLEPH.405',status_ok=status_ok)
    call check(status_ok,'jpl ephemeris: initialize')

    ! no data for this body:
    call eph%get_rv(0.0_wp,not_a_body,body_sun,rv,status_ok)
    call check(.not. status_ok,'jpl ephemeris: unknown body')
    call eph%get_r(0.0_wp,body_sun,not_a_body,r,status_ok)
    call check(.not. status_ok,'jpl ephemeris: unknown body')

    ! out of range:
    call eph%get_rv(jd_to_et(1000000.0_wp),body_earth,body_sun,rv,status_ok)
    call check(.not. status_ok,'jpl ephemeris: date is out of range')
    call eph%get_r(jd_to_et(1000000.0_wp),body_earth,body_sun,r,status_ok)
    call check(.not. status_ok,'jpl ephemeris: date is out of range')
    call eph%get_state(1000000.0_real64,14,0,x,status_ok)
    call check(.not. status_ok,'jpl ephemeris: date is out of range (nutations)')
    call eph%get_state(1000000.0_real64,15,0,x,status_ok)
    call check(.not. status_ok,'jpl ephemeris: date is out of range (librations)')

    call eph%close()

    end subroutine test_jpl_ephemeris_errors
!*****************************************************************************************

!*****************************************************************************************
!>
!  The transformations must return an error if there is an ephemeris error.

    subroutine test_transformation_errors()

    type(linear_ephemeris) :: eph
    type(icrf_frame) :: f1,f2
    type(two_body_rotating_frame) :: rot
    type(two_body_rotating_pulsating_frame) :: puls
    real(wp),dimension(6),parameter :: rv = [1.0_wp,2.0_wp,3.0_wp,4.0_wp,5.0_wp,6.0_wp]
    real(wp),dimension(6) :: rv2
    real(wp),dimension(6),parameter :: zeros = 0.0_wp
    logical :: status_ok
    integer :: i,n

    eph%rv_earth(4:6) = [0.0_wp,30.0_wp,0.0_wp]
    f1   = icrf_frame(b=body_sun)
    f2   = icrf_frame(b=body_mars)
    rot  = two_body_rotating_frame(primary_body=body_sun,secondary_body=body_earth,&
                                   center=center_at_barycenter,et=0.0_wp)
    puls = two_body_rotating_pulsating_frame(primary_body=body_sun,secondary_body=body_earth,&
                                             center=center_at_secondary_body,scale=1.0_wp,et=0.0_wp)

    ! no ephemeris for mars:
    call f1%transform(rv,f2,0.0_wp,eph,rv2,status_ok)
    call check(.not. status_ok,'transform: no ephemeris')
    call compare('transform: no ephemeris',rv2,zeros,0.0_wp)

    ! count the calls for a successful transformation, then make each one of them fail:
    eph%n_calls = 0; eph%fail_call = 0
    call rot%transform(rv,f1,0.0_wp,eph,rv2,status_ok)
    call check(status_ok,'transform: rotating to inertial')
    n = eph%n_calls
    do i = 1, n
        eph%n_calls = 0; eph%fail_call = i
        call rot%transform(rv,f1,0.0_wp,eph,rv2,status_ok)
        call check(.not. status_ok,'transform: rotating to inertial: ephemeris error')
        call compare('transform: rotating to inertial: ephemeris error',rv2,zeros,0.0_wp)
    end do

    eph%n_calls = 0; eph%fail_call = 0
    call f1%transform(rv,puls,0.0_wp,eph,rv2,status_ok)
    call check(status_ok,'transform: inertial to pulsating')
    n = eph%n_calls
    do i = 1, n
        eph%n_calls = 0; eph%fail_call = i
        call f1%transform(rv,puls,0.0_wp,eph,rv2,status_ok)
        call check(.not. status_ok,'transform: inertial to pulsating: ephemeris error')
        call compare('transform: inertial to pulsating: ephemeris error',rv2,zeros,0.0_wp)
    end do

    end subroutine test_transformation_errors
!*****************************************************************************************

!*****************************************************************************************
end program ephemeris_lighting_tests
!*****************************************************************************************
