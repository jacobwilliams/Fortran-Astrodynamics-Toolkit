!*****************************************************************************************
!>
!  Tests for the accelerations from the ephemerides (the `get_rva` method of [[ephemeris_class]]):
!
!  * The default finite difference method, for a body in a circular orbit,
!    and its step size setting.
!  * The JPL ephemeris (derivative of the Chebyshev polynomials), compared to finite
!    differences of its velocity, and to the point mass gravity of the solar system bodies.
!  * The Standish ephemeris (analytic), compared to finite differences of its velocity.
!
!@note This requires the JPL DE421 ephemeris file.

module ephemeris_acceleration_test_module

    use fortran_astrodynamics_toolkit, wp => fat_wp

    implicit none

    real(wp),parameter :: omega = 2.66e-6_wp     !! angular rate of the circular orbit [rad/s]
    real(wp),parameter :: radius = 384400.0_wp   !! radius of the circular orbit [km]
    real(wp),parameter :: tilt = 0.4_wp          !! inclination of the circular orbit [rad]
    real(wp),parameter :: et_max = 1.0e9_wp      !! the circular ephemeris fails after this time [sec]

    type,extends(ephemeris_class) :: circular_ephemeris
        !! The Moon in a circular orbit around the Earth (uses the default `get_rva`).
        real(wp) :: w = omega !! angular rate of the orbit [rad/s]
    contains
        procedure :: get_rv => circular_rv
        procedure :: get_r  => circular_r
    end type circular_ephemeris

    contains

    subroutine circular_rv(me,et,targ,obs,rv,status_ok)
        class(circular_ephemeris),intent(inout) :: me
        real(wp),intent(in)                     :: et
        type(celestial_body),intent(in)         :: targ
        type(celestial_body),intent(in)         :: obs
        real(wp),dimension(6),intent(out)       :: rv
        logical,intent(out)                     :: status_ok
        real(wp) :: t
        rv = 0.0_wp
        status_ok = targ==body_moon .and. obs==body_earth .and. et<=et_max
        if (.not. status_ok) return
        t = me%w*et
        rv(1:3) = radius * [cos(t), sin(t)*cos(tilt), sin(t)*sin(tilt)]
        rv(4:6) = radius * me%w * [-sin(t), cos(t)*cos(tilt), cos(t)*sin(tilt)]
    end subroutine circular_rv

    subroutine circular_r(me,et,targ,obs,r,status_ok)
        class(circular_ephemeris),intent(inout) :: me
        real(wp),intent(in)                     :: et
        type(celestial_body),intent(in)         :: targ
        type(celestial_body),intent(in)         :: obs
        real(wp),dimension(3),intent(out)       :: r
        logical,intent(out)                     :: status_ok
        real(wp),dimension(6) :: rv
        call me%get_rv(et,targ,obs,rv,status_ok)
        r = rv(1:3)
    end subroutine circular_r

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

    function fd_acc(eph,et,targ,obs,h) result(acc)
        !! 6th order central finite differences of the velocity.
        !! (the error is about `dt/h`, where `dt` is the rounding error of the time used
        !! inside the ephemeris. For the JPL ephemeris, this is about `2e-5` sec.)
        class(ephemeris_class),intent(inout) :: eph
        real(wp),intent(in) :: et
        type(celestial_body),intent(in) :: targ,obs
        real(wp),intent(in) :: h !! step [sec]
        real(wp),dimension(3) :: acc
        real(wp),dimension(3),parameter :: coeffs = [45.0_wp,-9.0_wp,1.0_wp]/60.0_wp
        real(wp),dimension(6) :: rvp,rvm
        logical :: ok
        integer :: k
        acc = 0.0_wp
        do k = 1, 3
            call eph%get_rv(et+k*h,targ,obs,rvp,ok); call check_true('fd get_rv',ok)
            call eph%get_rv(et-k*h,targ,obs,rvm,ok); call check_true('fd get_rv',ok)
            acc = acc + coeffs(k)*(rvp(4:6)-rvm(4:6))/h
        end do
    end function fd_acc

end module ephemeris_acceleration_test_module

program ephemeris_acceleration_test

    use ephemeris_acceleration_test_module

    implicit none

    character(len=*),parameter :: ephfile = './eph/JPLEPH.421' !! JPL DE421 ephemeris file

    !> the bodies for the point mass gravity model of the solar system:
    type(celestial_body),dimension(11),parameter :: nbody = [body_sun, body_mercury, body_venus, body_earth, &
                                                             body_moon, body_mars, body_jupiter, body_saturn, &
                                                             body_uranus, body_neptune, body_pluto]

    real(wp),dimension(9) :: rva
    real(wp),dimension(6) :: rv
    real(wp) :: et
    logical :: ok

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' ephemeris_acceleration_test'
    write(*,*) '---------------'
    write(*,*) ''

    call default_tests()
    call jpl_tests()
    call standish_tests()

    write(*,'(/A/)') ' all tests passed'

    contains

    subroutine default_tests()
        !! the default finite difference method.
        type(circular_ephemeris) :: eph
        type(circular_ephemeris) :: fast !! a fast orbit
        write(*,'(/A)') 'default (finite differences):'
        et = 1.0e8_wp
        call eph%get_rva(et,body_moon,body_earth,rva,ok)
        call eph%get_rv(et,body_moon,body_earth,rv,ok)
        call check_true('default get_rva',ok)
        call check('default: state',rva(1:6),rv,0.0_wp)
        call check('default: acceleration',rva(7:9),-omega**2*rv(1:3),1.0e-10_wp)
        ! errors:
        call eph%get_rva(et,body_sun,body_earth,rva,ok)
        call check_true('default: invalid body',.not. ok .and. all(rva==0.0_wp))
        call eph%get_rva(et_max-100.0_wp,body_moon,body_earth,rva,ok) ! the finite differences go past the end
        call check_true('default: end of the ephemeris',.not. ok .and. all(rva==0.0_wp))

        ! the step size:
        call check_true('default: default step',eph%get_rva_step()==default_rva_step .and. &
                                                default_rva_step==300.0_wp)
        call eph%set_rva_step(30.0_wp)
        call check_true('default: set step',eph%get_rva_step()==30.0_wp)
        call eph%get_rva(et_max-100.0_wp,body_moon,body_earth,rva,ok) ! now the finite differences fit
        call eph%get_rv(et_max-100.0_wp,body_moon,body_earth,rv,ok)
        call check_true('default: end of the ephemeris (30 sec step)',ok)
        call check('default: acceleration (30 sec step)',rva(7:9),-omega**2*rv(1:3),1.0e-8_wp)
        call eph%set_rva_step(0.0_wp)
        call check_true('default: zero step resets',eph%get_rva_step()==default_rva_step)
        call eph%set_rva_step(30.0_wp)
        call eph%set_rva_step(-60.0_wp)
        call check_true('default: negative step resets',eph%get_rva_step()==default_rva_step)

        ! a fast orbit (low Earth orbit rate): the default step has a truncation error
        ! of about (w*h)^6/140 = 1e-5, which a smaller step fixes.
        fast%w = 1.13e-3_wp
        call fast%get_rva(et,body_moon,body_earth,rva,ok)
        call fast%get_rv(et,body_moon,body_earth,rv,ok)
        call check_true('default: fast orbit',ok)
        call check('default: fast orbit, 300 sec step',rva(7:9),-fast%w**2*rv(1:3),1.0e-4_wp)
        call check_true('default: fast orbit, 300 sec step is truncation limited', &
                        norm2(rva(7:9)+fast%w**2*rv(1:3)) > 1.0e-6_wp*fast%w**2*radius)
        call fast%set_rva_step(60.0_wp)
        call fast%get_rva(et,body_moon,body_earth,rva,ok)
        call check('default: fast orbit, 60 sec step',rva(7:9),-fast%w**2*rv(1:3),1.0e-8_wp)
        call check_true('default: steps are per object',eph%get_rva_step()==default_rva_step)
    end subroutine default_tests

    subroutine jpl_tests()
        !! the JPL ephemeris.
        type(jpl_ephemeris) :: eph, eph_au
        type(celestial_body),dimension(6),parameter :: targs = [body_moon, body_earth, body_mars, &
                                                                body_sun, body_earth_moon_barycenter, body_jupiter]
        type(celestial_body),dimension(6),parameter :: obss  = [body_earth, body_sun, body_ssb, &
                                                                body_ssb, body_earth, body_earth]
        real(wp),dimension(9) :: rva2
        real(wp),dimension(6) :: x
        real(wp),dimension(3) :: acc
        real(wp) :: jd
        integer :: i,j
        real(wp),dimension(3),parameter :: ets = [0.0_wp, 6.3e8_wp, -3.0e8_wp+1234.5_wp]

        write(*,'(/A)') 'JPL ephemeris:'
        call eph%initialize(ephfile,status_ok=ok)
        call check_true('read ephemeris file',ok)
        call eph_au%initialize(ephfile,km=.false.,status_ok=ok)
        call check_true('read ephemeris file',ok)

        do j = 1, 3
            et = ets(j)
            do i = 1, size(targs)
                call eph%get_rva(et,targs(i),obss(i),rva,ok)
                call check_true('jpl get_rva',ok)
                call eph%get_rv(et,targs(i),obss(i),rv,ok)
                call check('jpl: '//trim(targs(i)%name)//'/'//trim(obss(i)%name)//': state',rva(1:6),rv,0.0_wp)
                call check('jpl: '//trim(targs(i)%name)//'/'//trim(obss(i)%name)//': acc vs. finite diff',&
                           rva(7:9),fd_acc(eph,et,targs(i),obss(i),3600.0_wp),1.0e-7_wp)
                ! (for the Sun, this is less accurate, since the gravitational parameters of the
                !  outer planets don't include their moons, but the ephemeris is for the barycenters
                !  of these systems. For Jupiter, the difference is 2e-4.)
                call check('jpl: '//trim(targs(i)%name)//'/'//trim(obss(i)%name)//': acc vs. point masses',&
                           rva(7:9),nbody_acc(eph,et,targs(i))-nbody_acc(eph,et,obss(i)),&
                           merge(1.0e-3_wp,2.0e-6_wp,targs(i)==body_sun))
                call eph_au%get_rva(et,targs(i),obss(i),rva2,ok)
                ! (the earth-moon barycenter w.r.t. the earth is the difference of two
                !  vectors about 1 AU long, so it loses about 1e-16 AU in the conversion)
                call check('jpl: '//trim(targs(i)%name)//'/'//trim(obss(i)%name)//': au units',rva2,rva,1.0e-11_wp)
            end do
        end do

        ! the default method is not as accurate, but close
        ! (the error is from the rounding of the julian date used in the ephemeris):
        call default_get_rva(eph,et,body_moon,body_earth,rva2,ok)
        call eph%get_rva(et,body_moon,body_earth,rva,ok)
        call check('jpl vs. default method',rva2(7:9),rva(7:9),1.0e-7_wp)

        ! get_state (in AU and days):
        jd = 2451545.0_wp
        call eph_au%get_state(jd,10,3,x,ok,acc=acc)  ! moon w.r.t. earth
        call eph_au%get_state(jd,10,3,rv,ok)
        call check('get_state: state',x,rv,0.0_wp)
        call eph_au%get_rva(0.0_wp,body_moon,body_earth,rva,ok)
        call check('get_state: acc [au/day^2]',acc,rva(7:9)/eph_au%au*day2sec**2,1.0e-14_wp)

        ! errors and special cases:
        call eph%get_rva(et,body_earth,body_earth,rva,ok)
        call check_true('jpl: same body',ok .and. all(rva==0.0_wp))
        call eph%get_rva(1.0e12_wp,body_moon,body_earth,rva,ok)
        call check_true('jpl: out of range',.not. ok .and. all(rva==0.0_wp))
        call eph%get_rva(et,celestial_body(12345,'unknown',1.0_wp),body_earth,rva,ok)
        call check_true('jpl: unknown body',.not. ok .and. all(rva==0.0_wp))
        call eph%get_state(jd,14,0,x,ok,acc=acc) ! nutations
        call check_true('jpl: nutations',ok .and. all(acc==0.0_wp))

    end subroutine jpl_tests

    recursive function nbody_acc(eph,et,b) result(acc)
        !! The barycentric acceleration of a body from the point mass gravity of the
        !! solar system bodies. This isn't exactly the same as the ephemeris (it doesn't include
        !! the oblateness of the Earth, relativity, or the asteroids).
        type(jpl_ephemeris),intent(inout) :: eph
        real(wp),intent(in) :: et
        type(celestial_body),intent(in) :: b
        real(wp),dimension(3) :: acc
        real(wp),dimension(3) :: r,rb
        real(wp) :: mu_e,mu_m
        logical :: ok
        integer :: k
        acc = 0.0_wp
        if (b==body_ssb) return
        if (b==body_earth_moon_barycenter) then
            ! the mass-weighted average of the earth and moon:
            mu_e = body_earth%mu
            mu_m = body_moon%mu
            acc = (mu_e*nbody_acc(eph,et,body_earth) + mu_m*nbody_acc(eph,et,body_moon))/(mu_e+mu_m)
            return
        end if
        call eph%get_r(et,b,body_ssb,rb,ok); call check_true('nbody',ok)
        do k = 1, size(nbody)
            if (nbody(k)==b) cycle
            call eph%get_r(et,nbody(k),body_ssb,r,ok); call check_true('nbody',ok)
            acc = acc + nbody(k)%mu*(r-rb)/norm2(r-rb)**3
        end do
    end function nbody_acc

    subroutine standish_tests()
        !! the Standish ephemeris.
        type(standish_ephemeris) :: eph
        real(wp),dimension(3),parameter :: ets = [0.0_wp, 6.3e8_wp, 3.2e9_wp] !! (the last one uses table 2)
        type(celestial_body),dimension(4),parameter :: targs = [body_earth_moon_barycenter, body_mars, &
                                                                body_jupiter, body_sun]
        type(celestial_body),dimension(4),parameter :: obss  = [body_sun, body_earth_moon_barycenter, &
                                                                body_sun, body_saturn]
        real(wp),dimension(3) :: r
        integer :: i,j

        write(*,'(/A)') 'Standish ephemeris:'
        do j = 1, size(ets)
            et = ets(j)
            do i = 1, size(targs)
                call eph%get_rva(et,targs(i),obss(i),rva,ok)
                call check_true('standish get_rva',ok)
                call eph%get_rv(et,targs(i),obss(i),rv,ok)
                call check('standish: '//trim(targs(i)%name)//'/'//trim(obss(i)%name)//': state',&
                           rva(1:6),rv,0.0_wp)
                call check('standish: '//trim(targs(i)%name)//'/'//trim(obss(i)%name)//': acc vs. finite diff',&
                           rva(7:9),fd_acc(eph,et,targs(i),obss(i),86400.0_wp),1.0e-9_wp)
            end do
            ! it's close to the two-body acceleration:
            call eph%get_rva(et,body_jupiter,body_sun,rva,ok)
            r = rva(1:3)
            call check('standish: jupiter/sun: acc vs. two-body',rva(7:9),&
                       -body_sun%mu*r/norm2(r)**3,1.0e-3_wp)
        end do

        ! errors and special cases:
        call eph%get_rva(et,body_mars,body_mars,rva,ok)
        call check_true('standish: same body',ok .and. all(rva==0.0_wp))
        call eph%get_rva(1.0e12_wp,body_mars,body_sun,rva,ok)
        call check_true('standish: out of range',.not. ok .and. all(rva==0.0_wp))
        call eph%get_rva(0.0_wp,body_moon,body_sun,rva,ok)
        call check_true('standish: unknown body',.not. ok .and. all(rva==0.0_wp))

    end subroutine standish_tests

end program ephemeris_acceleration_test
