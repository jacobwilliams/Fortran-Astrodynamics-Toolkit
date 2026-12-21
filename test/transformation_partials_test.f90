!*****************************************************************************************
!>
!  Tests for the partial derivatives of the frame transformations
!  (the `jac` and `jac_et` outputs of [[transform]]).
!
!  For each pair of frames, these are compared to finite differences of the transformation:
!
!  * `jac`: w.r.t. the input state.
!  * `jac_et(:,1)`: w.r.t. the time of the transformation.
!  * `jac_et(:,2)`: w.r.t. the epoch of the `from` frame.
!  * `jac_et(:,3)`: w.r.t. the epoch of the `to` frame.
!  * `sum(jac_et,dim=2)`: w.r.t. all three epochs together.
!
!  This is done with the JPL ephemeris, where the finite differences are limited by the
!  precision of its time (about `2e-5` sec), and with an analytic ephemeris (circular
!  orbits, with the Moon's orbit plane precessing quickly), where they are much more accurate.
!
!@note This requires the JPL DE421 ephemeris file.

module transformation_partials_test_module

    use fortran_astrodynamics_toolkit, wp => fat_wp

    implicit none

    character(len=*),parameter :: ephfile = './eph/JPLEPH.421' !! JPL DE421 ephemeris file

    integer,parameter :: n_frames = 10 !! number of frames to test
    character(len=*),dimension(n_frames),parameter :: frame_names = [ &
        'icrf (earth)                        ', &
        'icrf (moon)                         ', &
        'ecliptic (sun)                      ', &
        'iau_earth                           ', &
        'iau_moon                            ', &
        'earth-moon rotating (barycenter)    ', &
        'earth-moon rotating (moon)          ', &
        'earth-moon quasi-inertial (earth)   ', &
        'earth-moon pulsating (barycenter)   ', &
        'sun-earth rotating (earth)          ']

    real(wp),parameter :: scale = 384400.0_wp !! scale factor for the pulsating frame [km]
    real(wp),parameter :: h = 300.0_wp        !! finite difference step for the epochs [sec]

    type,extends(ephemeris_class) :: analytic_ephemeris
        !! The Moon and the Sun on circular orbits around the Earth,
        !! with exact velocities and accelerations. The Moon's orbit plane precesses
        !! (much faster than the real one), so the plane of the Earth-Moon rotating frame rotates.
    contains
        procedure :: get_rv  => analytic_rv
        procedure :: get_r   => analytic_r
        procedure :: get_rva => analytic_rva
    end type analytic_ephemeris

    type(jpl_ephemeris),target      :: jpl  !! the JPL ephemeris
    type(analytic_ephemeris),target :: ana  !! the analytic ephemeris
    class(ephemeris_class),pointer  :: eph => null() !! the ephemeris being tested

    contains

    pure function circular_orbit(t,r,n,inc,raan0,raandot) result(rva)
        !! position, velocity, and acceleration on a circular orbit with a precessing node.
        real(wp),intent(in) :: t       !! time [sec]
        real(wp),intent(in) :: r       !! radius [km]
        real(wp),intent(in) :: n       !! angular rate [rad/s]
        real(wp),intent(in) :: inc     !! inclination [rad]
        real(wp),intent(in) :: raan0   !! node at `t=0` [rad]
        real(wp),intent(in) :: raandot !! node rate [rad/s]
        real(wp),dimension(9) :: rva
        real(wp) :: u,raan,co,so
        real(wp),dimension(3) :: q,qd,qdd    !! in the orbit plane (before the node rotation)
        real(wp),dimension(3,3) :: a,ad,add  !! node rotation and its derivatives
        u    = n*t
        raan = raan0 + raandot*t
        q    = r*[cos(u), sin(u)*cos(inc), sin(u)*sin(inc)]
        qd   = r*n*[-sin(u), cos(u)*cos(inc), cos(u)*sin(inc)]
        qdd  = -n**2*q
        co   = cos(raan)
        so   = sin(raan)
        a    = reshape([co,so,0.0_wp, -so,co,0.0_wp, 0.0_wp,0.0_wp,1.0_wp],[3,3])
        ad   = raandot*reshape([-so,co,0.0_wp, -co,-so,0.0_wp, 0.0_wp,0.0_wp,0.0_wp],[3,3])
        add  = -raandot**2*reshape([co,so,0.0_wp, -so,co,0.0_wp, 0.0_wp,0.0_wp,0.0_wp],[3,3])
        rva(1:3) = matmul(a,q)
        rva(4:6) = matmul(ad,q) + matmul(a,qd)
        rva(7:9) = matmul(add,q) + 2.0_wp*matmul(ad,qd) + matmul(a,qdd)
    end function circular_orbit

    subroutine body_rva(b,t,rva,ok)
        !! state and acceleration of a body w.r.t. the Earth, for the [[analytic_ephemeris]].
        type(celestial_body),intent(in) :: b
        real(wp),intent(in) :: t
        real(wp),dimension(9),intent(out) :: rva
        logical,intent(out) :: ok
        ok = .true.
        if (b==body_earth) then
            rva = 0.0_wp
        else if (b==body_moon) then
            rva = circular_orbit(t, 384400.0_wp, 2.66e-6_wp, 0.09_wp, 0.3_wp, 1.0e-7_wp)
        else if (b==body_sun) then
            rva = circular_orbit(t, 1.496e8_wp, 1.99e-7_wp, 0.41_wp, 0.0_wp, 0.0_wp)
        else
            rva = 0.0_wp
            ok = .false.
        end if
    end subroutine body_rva

    subroutine analytic_rva(me,et,targ,obs,rva,status_ok)
        class(analytic_ephemeris),intent(inout) :: me
        real(wp),intent(in)                     :: et
        type(celestial_body),intent(in)         :: targ
        type(celestial_body),intent(in)         :: obs
        real(wp),dimension(9),intent(out)       :: rva
        logical,intent(out)                     :: status_ok
        real(wp),dimension(9) :: rva_targ, rva_obs
        logical :: ok_targ, ok_obs
        call body_rva(targ,et,rva_targ,ok_targ)
        call body_rva(obs,et,rva_obs,ok_obs)
        status_ok = ok_targ .and. ok_obs
        rva = 0.0_wp
        if (status_ok) rva = rva_targ - rva_obs
    end subroutine analytic_rva

    subroutine analytic_rv(me,et,targ,obs,rv,status_ok)
        class(analytic_ephemeris),intent(inout) :: me
        real(wp),intent(in)                     :: et
        type(celestial_body),intent(in)         :: targ
        type(celestial_body),intent(in)         :: obs
        real(wp),dimension(6),intent(out)       :: rv
        logical,intent(out)                     :: status_ok
        real(wp),dimension(9) :: rva
        call me%get_rva(et,targ,obs,rva,status_ok)
        rv = rva(1:6)
    end subroutine analytic_rv

    subroutine analytic_r(me,et,targ,obs,r,status_ok)
        class(analytic_ephemeris),intent(inout) :: me
        real(wp),intent(in)                     :: et
        type(celestial_body),intent(in)         :: targ
        type(celestial_body),intent(in)         :: obs
        real(wp),dimension(3),intent(out)       :: r
        logical,intent(out)                     :: status_ok
        real(wp),dimension(9) :: rva
        call me%get_rva(et,targ,obs,rva,status_ok)
        r = rva(1:3)
    end subroutine analytic_r

    subroutine make_frame(k,et,f)
        !! create frame `k` at the epoch `et`.
        integer,intent(in)  :: k
        real(wp),intent(in) :: et
        class(reference_frame),allocatable,intent(out) :: f
        select case (k)
        case(1);  allocate(f, source=icrf_frame(body_earth))
        case(2);  allocate(f, source=icrf_frame(body_moon))
        case(3);  allocate(f, source=ecliptic_frame(body_sun))
        case(4);  allocate(f, source=iau_earth_rotating_frame(body_earth,et))
        case(5);  allocate(f, source=iau_moon_rotating_frame(body_moon,et))
        case(6);  allocate(f, source=two_body_rotating_frame(body_earth,body_moon,center_at_barycenter,et))
        case(7);  allocate(f, source=two_body_rotating_frame(body_earth,body_moon,center_at_secondary_body,et))
        case(8);  allocate(f, source=two_body_rotating_frame(body_earth,body_moon,center_at_primary_body,et,&
                                                             inertial=.true.))
        case(9);  allocate(f, source=two_body_rotating_pulsating_frame(body_earth,body_moon,&
                                                                       center_at_barycenter,scale,et))
        case(10); allocate(f, source=two_body_rotating_frame(body_sun,body_earth,center_at_secondary_body,et))
        case default; error stop 'invalid frame'
        end select
    end subroutine make_frame

    function transform_at(i,j,rv,t_from,t_to,et) result(rv_out)
        !! transform `rv` from frame `i` (at `t_from`) to frame `j` (at `t_to`) at time `et`.
        integer,intent(in) :: i,j
        real(wp),dimension(6),intent(in) :: rv
        real(wp),intent(in) :: t_from,t_to,et
        real(wp),dimension(6) :: rv_out
        class(reference_frame),allocatable :: from,to
        logical :: ok
        call make_frame(i,t_from,from)
        call make_frame(j,t_to,to)
        call from%transform(rv,to,et,eph,rv_out,ok)
        if (.not. ok) error stop 'transform failed'
    end function transform_at

    function fd_et(i,j,rv,et,mode) result(d)
        !! 6th order central finite difference w.r.t. the epochs:
        !! (1) the transformation time, (2) the `from` frame epoch,
        !! (3) the `to` frame epoch, (4) all three.
        integer,intent(in) :: i,j
        real(wp),dimension(6),intent(in) :: rv
        real(wp),intent(in) :: et
        integer,intent(in) :: mode
        real(wp),dimension(6) :: d
        real(wp),dimension(3),parameter :: coeffs = [45.0_wp,-9.0_wp,1.0_wp]/60.0_wp
        real(wp),dimension(3) :: dp, dm !! epoch offsets for [et, from, to]
        integer :: k
        d = 0.0_wp
        do k = 1, 3
            select case (mode)
            case(1); dp = [k*h, 0.0_wp, 0.0_wp]
            case(2); dp = [0.0_wp, k*h, 0.0_wp]
            case(3); dp = [0.0_wp, 0.0_wp, k*h]
            case(4); dp = k*h
            end select
            dm = -dp
            d = d + coeffs(k) * ( transform_at(i,j,rv,et+dp(2),et+dp(3),et+dp(1)) - &
                                  transform_at(i,j,rv,et+dm(2),et+dm(3),et+dm(1)) ) / h
        end do
    end function fd_et

    pure function rel_err(a,b,scale) result(err)
        !! the larger of the relative errors of the position and velocity parts
        !! (the error is absolute if both are zero).
        real(wp),dimension(6),intent(in) :: a,b
        real(wp),dimension(2),intent(in),optional :: scale !! minimum scale for the position
                                                           !! and velocity parts (for a result
                                                           !! that is a sum that cancels)
        real(wp) :: err
        real(wp),dimension(2) :: s
        s = 0.0_wp
        if (present(scale)) s = scale
        err = max(part(a(1:3),b(1:3),s(1)), part(a(4:6),b(4:6),s(2)))
    contains
        pure real(wp) function part(x,y,smin)
            real(wp),dimension(3),intent(in) :: x,y
            real(wp),intent(in) :: smin
            real(wp) :: s
            s = max(norm2(x),norm2(y),smin)
            part = norm2(x-y)
            if (s>0.0_wp) part = part/s
        end function part
    end function rel_err

    pure function rel_err_matrix(a,b) result(err)
        !! the larger of the relative errors of the position and velocity rows
        real(wp),dimension(6,6),intent(in) :: a,b
        real(wp) :: err
        err = max( norm2(a(1:3,:)-b(1:3,:))/max(norm2(a(1:3,:)),norm2(b(1:3,:))), &
                   norm2(a(4:6,:)-b(4:6,:))/max(norm2(a(4:6,:)),norm2(b(4:6,:))) )
    end function rel_err_matrix

end module transformation_partials_test_module

program transformation_partials_test

    use transformation_partials_test_module

    implicit none

    real(wp),parameter :: et = 1.0e8_wp  !! epoch of the transformation and the frames [sec]
    real(wp),parameter :: tol_jac = 1.0e-9_wp  !! tolerance for `jac` (the transformation is linear in `rv`)
    real(wp),parameter :: tol_et_jpl = 1.0e-6_wp  !! tolerance for `jac_et` with the JPL ephemeris
                                                  !! (limited by its time precision, about 2e-5 sec,
                                                  !! over the step `h`)
    real(wp),parameter :: tol_et_analytic = 1.0e-8_wp !! tolerance for `jac_et` with the analytic ephemeris
                                                      !! (the finite differences lose digits when the
                                                      !! frame centers come from large vectors that cancel,
                                                      !! such as the Earth w.r.t. the Sun when going from
                                                      !! the Earth-Moon barycenter to the Earth)
    real(wp),dimension(6),parameter :: rv = [7000.0_wp, -1200.0_wp, 300.0_wp, 1.1_wp, 7.3_wp, -0.6_wp]

    class(reference_frame),allocatable :: from,to
    real(wp),dimension(6) :: rv_out, rv_out2, d
    real(wp),dimension(6,6) :: jac, jac_fd
    real(wp),dimension(6,3) :: jac_et
    real(wp),dimension(5) :: errs  !! errors for: jac, jac_et(:,1:3), and the total
    real(wp),dimension(5) :: max_errs
    real(wp),dimension(2) :: noise !! minimum scales for the position and velocity
                                   !! parts of the epoch partials, from the roundoff
    logical :: ok
    integer :: i,j,k,m
    type(celestial_body) :: unknown_body

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' transformation_partials_test'
    write(*,*) '---------------'
    write(*,*) ''

    call jpl%initialize(filename=ephfile,status_ok=ok)
    if (.not. ok) error stop 'Error initializing DE421 ephemeris.'

    eph => ana
    call check_all_pairs('analytic ephemeris',tol_et_analytic)
    eph => jpl
    call check_all_pairs('JPL ephemeris',tol_et_jpl)

    ! inertial frames don't depend on their epochs:
    call make_frame(1,et,from)
    call make_frame(3,et,to)
    call from%transform(rv,to,et,eph,rv_out,ok,jac_et=jac_et)
    if (.not. ok .or. any(jac_et(:,2:3)/=0.0_wp)) error stop 'test failed: inertial frame epochs'

    ! errors:
    write(*,'(/A)') 'these should print error messages:'
    unknown_body = celestial_body(12345,'unknown',1.0_wp)
    call make_frame(1,et,from)
    deallocate(to)
    allocate(to, source=two_body_rotating_frame(body_earth,unknown_body,center_at_barycenter,et))
    call from%transform(rv,to,et,eph,rv_out,ok,jac=jac,jac_et=jac_et)
    if (ok .or. any(jac/=0.0_wp) .or. any(jac_et/=0.0_wp) .or. any(rv_out/=0.0_wp)) &
        error stop 'test failed: unknown body'
    call make_frame(2,et,from)
    call make_frame(4,et,to)
    call from%transform(rv,to,1.0e12_wp,eph,rv_out,ok,jac=jac,jac_et=jac_et) ! out of the ephemeris range
    if (ok .or. any(jac/=0.0_wp) .or. any(jac_et/=0.0_wp) .or. any(rv_out/=0.0_wp)) &
        error stop 'test failed: out of range'

    call jpl%close()

    write(*,'(/A/)') ' all tests passed'

    contains

    subroutine check_all_pairs(label,tol_et)
    !! check the partials for each pair of frames.
    character(len=*),intent(in) :: label
    real(wp),intent(in) :: tol_et !! tolerance for `jac_et`

    write(*,'(/A/)') label//':'
    write(*,'(2(A36,1X),5(A10,1X))') 'from','to','jac','et','from et','to et','total'
    max_errs = 0.0_wp
    do i = 1, n_frames
        do j = 1, n_frames

            call make_frame(i,et,from)
            call make_frame(j,et,to)
            call from%transform(rv,to,et,eph,rv_out,ok,jac=jac,jac_et=jac_et)
            if (.not. ok) error stop 'transform failed'

            ! the partials don't change the result:
            rv_out2 = transform_at(i,j,rv,et,et,et)
            if (.not. rel_err(rv_out,rv_out2) <= 1.0e-15_wp) &
                error stop 'test failed: the result changed when the partials were requested'

            ! w.r.t. the state (the transformation is linear, so this is exact
            ! except for roundoff, and a large step reduces that):
            do k = 1, 6
                d = 0.0_wp
                d(k) = 1000.0_wp
                jac_fd(:,k) = (transform_at(i,j,rv+d,et,et,et) - transform_at(i,j,rv-d,et,et,et)) / 2000.0_wp
            end do
            errs(1) = rel_err_matrix(jac,jac_fd)

            ! w.r.t. the epochs. The finite differences have a roundoff error of about
            ! `eps*|rv_out|/h`, which matters when a derivative is much smaller than the state
            ! (for example, a frame center that is almost fixed in a rotating frame), so a
            ! difference that is below 100 times that is also accepted:
            noise = 100.0_wp * epsilon(1.0_wp) * [norm2(rv_out(1:3)),norm2(rv_out(4:6))] / h / tol_et
            do m = 1, 3
                errs(m+1) = rel_err(jac_et(:,m),fd_et(i,j,rv,et,m),scale=noise)
            end do
            ! (the columns can cancel, for example, for the same frame on both sides):
            errs(5) = rel_err(sum(jac_et,dim=2),fd_et(i,j,rv,et,4),&
                              scale=max(noise,[maxval(norm2(jac_et(1:3,:),dim=1)),&
                                               maxval(norm2(jac_et(4:6,:),dim=1))]))

            write(*,'(2(A36,1X),5(ES10.2,1X))') frame_names(i),frame_names(j),errs
            max_errs = max(max_errs,errs)

            if (.not. errs(1) <= tol_jac) error stop 'test failed: jac'
            if (.not. all(errs(2:5) <= tol_et)) error stop 'test failed: jac_et'

        end do
    end do
    write(*,'(/A,5(ES10.2,1X))') 'max errors: ',max_errs

    end subroutine check_all_pairs

end program transformation_partials_test
