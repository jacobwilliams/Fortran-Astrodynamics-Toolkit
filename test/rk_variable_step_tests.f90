!*****************************************************************************************
!>
!  Unit tests for the [[rk_module_variable_step]] integrators.
!
!  All of the methods are checked using problems with a known solution:
!
!  * A time-dependent, nonlinear problem. It is used to check the order of
!    the methods, and the error estimates.
!  * An inclined, eccentric two-body orbit, compared to [[propagate]].

program rk_variable_step_tests

    use fortran_astrodynamics_toolkit, wp => fat_wp

    implicit none

    integer,parameter :: n_methods = 6
    character(len=*),dimension(n_methods),parameter :: names = &
        [character(len=8) :: 'rkf78','rkf89','rkv89','rkf108','rkf1210','rkf1412']
    integer,dimension(n_methods),parameter :: orders = [8,8,8,10,12,14]
        !! order of the solution that is propagated by each method
    integer,dimension(n_methods),parameter :: err_orders = [8,9,9,9,11,13]
        !! the error estimate is proportional to `h` to this power

    ! orbit for the two-body tests (canonical units):
    real(wp),parameter :: mu = 1.0_wp
    real(wp),dimension(6),parameter :: x0_orbit = [0.8_wp, 0.1_wp, 0.2_wp, &
                                                   -0.1_wp, 1.0_wp, 0.5_wp]

    integer :: n_fevals = 0   !! number of function evaluations
    integer :: n_reports = 0  !! number of times the report function was called
    real(wp) :: t_last = 0.0_wp   !! last time sent to the report function
    real(wp) :: t_dir = 1.0_wp    !! direction of the integration
    real(wp) :: time_scale = 1.0_wp !! to change the time units of [[time_dependent]]
    real(wp) :: max_step = 0.0_wp !! largest step sent to the report function

    class(rk_variable_step_class),allocatable :: s
    integer :: i

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' rk_variable_step_tests'
    write(*,*) '---------------'
    write(*,*) ''

    do i = 1, n_methods
        write(*,'(A)') names(i)
        call create(i,s)
        call test_order(i,s)
        call test_error_estimate(i)
        call test_orbit(i,s)
        call test_initial_step(i,s)
        call test_large_initial_step(i,s)
        call test_event(i,s)
        call test_zero_step(i)
    end do

    call test_stepsize_options()
    call test_integrate_errors()
    call test_event_errors()
    call test_stepsize_class()

    write(*,*) ''
    write(*,*) 'all rk_variable_step_tests passed'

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
        error stop 'rk_variable_step_tests failed'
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
        error stop 'rk_variable_step_tests failed'
    end if

    end subroutine compare
!*****************************************************************************************

!*****************************************************************************************
!>
!  Allocate one of the integrators.

    subroutine create(method,s)

    integer,intent(in) :: method
    class(rk_variable_step_class),allocatable,intent(out) :: s

    select case (method)
    case(1); allocate(rkf78_class   :: s)
    case(2); allocate(rkf89_class   :: s)
    case(3); allocate(rkv89_class   :: s)
    case(4); allocate(rkf108_class  :: s)
    case(5); allocate(rkf1210_class :: s)
    case(6); allocate(rkf1412_class :: s)
    end select

    end subroutine create
!*****************************************************************************************

!*****************************************************************************************
!>
!  A nonlinear problem where the derivative also depends on the time.
!  See [[time_dependent_solution]].

    subroutine time_dependent(me,t,x,xdot)

    class(rk_variable_step_class),intent(inout) :: me
    real(wp),intent(in)               :: t
    real(wp),dimension(:),intent(in)  :: x
    real(wp),dimension(:),intent(out) :: xdot

    real(wp) :: ts !! scaled time

    n_fevals = n_fevals + 1
    ts = t / time_scale
    xdot(1) = 2.0_wp * ts * x(2)**0.2_wp * x(4)
    xdot(2) = 10.0_wp * ts * exp(5.0_wp*(x(3)-1.0_wp)) * x(4)
    xdot(3) = 2.0_wp * ts * x(4)
    xdot(4) = -2.0_wp * ts * log(x(1))
    xdot = xdot / time_scale

    end subroutine time_dependent
!*****************************************************************************************

!*****************************************************************************************
!>
!  The solution of [[time_dependent]].

    pure function time_dependent_solution(t) result(x)

    real(wp),intent(in) :: t
    real(wp),dimension(4) :: x

    x = [exp(sin(t*t)), exp(5.0_wp*sin(t*t)), sin(t*t)+1.0_wp, cos(t*t)]

    end function time_dependent_solution
!*****************************************************************************************

!*****************************************************************************************
!>
!  Two-body equations of motion.

    subroutine twobody(me,t,x,xdot)

    class(rk_variable_step_class),intent(inout) :: me
    real(wp),intent(in)               :: t
    real(wp),dimension(:),intent(in)  :: x
    real(wp),dimension(:),intent(out) :: xdot

    n_fevals = n_fevals + 1
    xdot(1:3) = x(4:6)
    xdot(4:6) = -mu * x(1:3) / norm2(x(1:3))**3

    end subroutine twobody
!*****************************************************************************************

!*****************************************************************************************
!>
!  Event function: the z=0 plane.

    subroutine z_plane(me,t,x,g)

    class(rk_variable_step_class),intent(inout) :: me
    real(wp),intent(in)              :: t
    real(wp),dimension(:),intent(in) :: x
    real(wp),intent(out)             :: g

    g = x(3)

    end subroutine z_plane
!*****************************************************************************************

!*****************************************************************************************
!>
!  Event function that depends only on the time.

    subroutine time_event(me,t,x,g)

    class(rk_variable_step_class),intent(inout) :: me
    real(wp),intent(in)              :: t
    real(wp),dimension(:),intent(in) :: x
    real(wp),intent(out)             :: g

    g = t - 1.25_wp

    end subroutine time_event
!*****************************************************************************************

!*****************************************************************************************
!>
!  Event function that is never zero.

    subroutine no_event(me,t,x,g)

    class(rk_variable_step_class),intent(inout) :: me
    real(wp),intent(in)              :: t
    real(wp),dimension(:),intent(in) :: x
    real(wp),intent(out)             :: g

    g = 1.0_wp + dot_product(x(1:3),x(1:3))

    end subroutine no_event
!*****************************************************************************************

!*****************************************************************************************
!>
!  Report function. The times must always be in order.

    subroutine report(me,t,x)

    class(rk_variable_step_class),intent(inout) :: me
    real(wp),intent(in)              :: t
    real(wp),dimension(:),intent(in) :: x

    if (n_reports>0) then
        call check((t-t_last)*t_dir > 0.0_wp, 'reported times are not in order')
        max_step = max(max_step,abs(t-t_last))
    end if
    n_reports = n_reports + 1
    t_last = t

    end subroutine report
!*****************************************************************************************

!*****************************************************************************************
!>
!  Reset the counters.

    subroutine reset(dir)

    real(wp),intent(in) :: dir !! direction of the integration

    n_fevals  = 0
    n_reports = 0
    max_step  = 0.0_wp
    t_last    = 0.0_wp
    t_dir     = dir

    end subroutine reset
!*****************************************************************************************

!*****************************************************************************************
!>
!  Two-body solution at time `t`.

    function orbit(t) result(x)

    real(wp),intent(in) :: t
    real(wp),dimension(6) :: x

    call propagate(mu,x0_orbit,t,x)

    end function orbit
!*****************************************************************************************

!*****************************************************************************************
!>
!  Use fixed steps (by allowing any error), and check that the
!  error decreases with the expected power of the step size.

    subroutine test_order(method,s)

    integer,intent(in) :: method
    class(rk_variable_step_class),intent(inout) :: s

    real(wp),parameter :: t0 = 0.5_wp
    real(wp),parameter :: tf = 1.5_wp

    type(stepsize_class) :: sz
    real(wp),dimension(4) :: xf
    real(wp),dimension(2) :: err
    real(wp) :: h, rate
    integer :: i, ierr, nsteps

    do i = 1, 2
        nsteps = merge(8,4,method<=3) * i ! fewer for the higher-order ones
        h = (tf - t0) / nsteps
        call sz%initialize(hmin=h,hmax=h,hfactor_accept=1.0_wp)
        call s%initialize(n=4,f=time_dependent,rtol=[0.0_wp],atol=[1.0e+30_wp],&
                          stepsize_method=sz,report=report)
        call reset(1.0_wp)
        call s%integrate(t0,time_dependent_solution(t0),h,tf,xf,ierr)
        call check(ierr==0, names(method)//'test_order: ierr')
        call check(n_reports==nsteps+1, names(method)//'test_order: number of steps')
        err(i) = maxval(abs(xf - time_dependent_solution(tf)))
    end do

    rate = log(err(1)/err(2)) / log(2.0_wp)
    write(*,'(4X,A,F6.2,2(1X,ES9.2))') 'order:          ', rate, err
    call check(rate > orders(method)-1.5_wp, names(method)//'order is too low')

    end subroutine test_order
!*****************************************************************************************

!*****************************************************************************************
!>
!  Check the error estimate for one step. It must decrease
!  with the expected power of the step size, and must not depend on the time
!  units (since it is the error of the state, and not of the derivative).

    subroutine test_error_estimate(method)

    integer,intent(in) :: method

    ! starting times and step sizes that are small enough for the order to be
    ! seen, but not so small that the estimate is only roundoff:
    real(wp),dimension(n_methods),parameter :: t0s = [0.3_wp,1.0_wp,1.0_wp,1.0_wp,1.0_wp,1.0_wp]
    real(wp),dimension(n_methods),parameter :: hs  = [0.05_wp,0.1_wp,0.1_wp,0.1_wp,0.2_wp,0.2_wp]

    type(stepsize_class) :: sz
    type(rkf78_class)    :: s1
    type(rkf89_class)    :: s2
    type(rkv89_class)    :: s3
    type(rkf108_class)   :: s4
    type(rkf1210_class)  :: s5
    type(rkf1412_class)  :: s6
    real(wp),dimension(4) :: x0,xf,terr
    real(wp),dimension(3) :: est
    real(wp) :: t0, h, rate
    integer :: i

    t0 = t0s(method)
    h  = hs(method)
    x0 = time_dependent_solution(t0)

    do i = 1, 3
        if (i==3) then
            ! the first one again, with different time units
            ! (a power of 2, so there are no roundoff differences):
            time_scale = 1024.0_wp
            t0 = t0s(method) * time_scale
            h  = hs(method) * time_scale
        end if
        select case (method)
        case(1)
            call s1%initialize(4,time_dependent,[1.0_wp],[1.0_wp],sz); call s1%step(t0,x0,h,xf,terr)
        case(2)
            call s2%initialize(4,time_dependent,[1.0_wp],[1.0_wp],sz); call s2%step(t0,x0,h,xf,terr)
        case(3)
            call s3%initialize(4,time_dependent,[1.0_wp],[1.0_wp],sz); call s3%step(t0,x0,h,xf,terr)
        case(4)
            call s4%initialize(4,time_dependent,[1.0_wp],[1.0_wp],sz); call s4%step(t0,x0,h,xf,terr)
        case(5)
            call s5%initialize(4,time_dependent,[1.0_wp],[1.0_wp],sz); call s5%step(t0,x0,h,xf,terr)
        case(6)
            call s6%initialize(4,time_dependent,[1.0_wp],[1.0_wp],sz); call s6%step(t0,x0,h,xf,terr)
        end select
        est(i) = maxval(abs(terr))
        h = h / 2.0_wp
    end do
    time_scale = 1.0_wp

    rate = log(est(1)/est(2)) / log(2.0_wp)
    write(*,'(4X,A,F6.2,2(1X,ES9.2))') 'estimate order: ', rate, est(1:2)
    call check(abs(rate-err_orders(method)) < 0.8_wp, names(method)//'order of the error estimate')
    call compare(names(method)//'error estimate: time units',[est(3)],[est(1)],1.0e-12_wp*est(1))

    end subroutine test_error_estimate
!*****************************************************************************************

!*****************************************************************************************
!>
!  Integrate an orbit forward and backward, and compare with the two-body solution.

    subroutine test_orbit(method,s)

    integer,intent(in) :: method
    class(rk_variable_step_class),intent(inout) :: s

    real(wp),parameter :: tf = 20.0_wp  !! about 3 revs

    type(stepsize_class) :: sz
    real(wp),dimension(6) :: xf,x02
    integer :: ierr

    call sz%initialize(hmin=1.0e-8_wp,hmax=10.0_wp,accept_mode=2)
    call s%initialize(n=6,f=twobody,rtol=[1.0e-13_wp],atol=[1.0e-13_wp],&
                      stepsize_method=sz,report=report)

    call reset(1.0_wp)
    call s%integrate(0.0_wp,x0_orbit,0.1_wp,tf,xf,ierr)
    write(*,'(4X,A,2(1X,I6),1X,ES9.2)') 'orbit: steps, fevals, error: ', n_reports-1, n_fevals, &
                                        maxval(abs(xf-orbit(tf)))
    call check(ierr==0, names(method)//'forward: ierr')
    call compare(names(method)//'forward',xf,orbit(tf),1.0e-9_wp)
    call check(t_last==tf, names(method)//'forward: last time reported')

    call reset(-1.0_wp)
    call s%integrate(tf,xf,0.1_wp,0.0_wp,x02,ierr)
    call check(ierr==0, names(method)//'backward: ierr')
    call compare(names(method)//'backward',x02,x0_orbit,1.0e-9_wp)
    call check(t_last==0.0_wp, names(method)//'backward: last time reported')

    end subroutine test_orbit
!*****************************************************************************************

!*****************************************************************************************
!>
!  Automatically compute the initial step size.

    subroutine test_initial_step(method,s)

    integer,intent(in) :: method
    class(rk_variable_step_class),intent(inout) :: s

    type(stepsize_class) :: sz
    real(wp),dimension(6) :: xf
    real(wp) :: tf
    integer :: ierr, im, idir, n_good

    call sz%initialize(hmin=1.0e-8_wp,hmax=10.0_wp,accept_mode=2)

    do idir = 1, -1, -2
        tf = idir * 20.0_wp

        call s%initialize(n=6,f=twobody,rtol=[1.0e-13_wp],atol=[1.0e-13_wp],stepsize_method=sz)
        call reset(1.0_wp*idir)
        call s%integrate(0.0_wp,x0_orbit,0.1_wp,tf,xf,ierr)
        n_good = n_fevals ! when starting with a good step size

        do im = 1, 2
            call s%initialize(n=6,f=twobody,rtol=[1.0e-13_wp],atol=[1.0e-13_wp],&
                              stepsize_method=sz,hinit_method=im,report=report)
            call reset(1.0_wp*idir)
            call s%integrate(0.0_wp,x0_orbit,0.0_wp,tf,xf,ierr)
            call check(ierr==0, names(method)//'initial step: ierr')
            call compare(names(method)//'initial step',xf,orbit(tf),1.0e-9_wp)
            ! the initial step should be reasonable:
            write(*,'(4X,A,I2,2(1X,I6))') 'initial step: method, fevals: ', im, n_fevals, n_good
            call check(n_fevals<=nint(1.5_wp*n_good), names(method)//'initial step is not efficient')
        end do
    end do

    end subroutine test_initial_step
!*****************************************************************************************

!*****************************************************************************************
!>
!  Start with a step that is much too large, so it has to be rejected.
!  The step is also past the final time.

    subroutine test_large_initial_step(method,s)

    integer,intent(in) :: method
    class(rk_variable_step_class),intent(inout) :: s

    real(wp),parameter :: tf = 3.0_wp
    real(wp),parameter :: tol = 1.0e-12_wp

    type(stepsize_class) :: sz
    real(wp),dimension(6) :: xf
    real(wp) :: t,gf
    integer :: ierr, idir, ih
    real(wp),dimension(3),parameter :: h = [2.9_wp, 3.0_wp, 100.0_wp]

    call sz%initialize(hmin=1.0e-8_wp,hmax=10.0_wp,accept_mode=2)
    call s%initialize(n=6,f=twobody,rtol=[1.0e-13_wp],atol=[1.0e-13_wp],&
                      stepsize_method=sz,report=report,g=no_event)

    do idir = 1, -1, -2
        do ih = 1, size(h)
            call reset(1.0_wp*idir)
            call s%integrate(0.0_wp,x0_orbit,h(ih),idir*tf,xf,ierr)
            call check(ierr==0, names(method)//'large initial step: ierr')
            call compare(names(method)//'large initial step',xf,orbit(idir*tf),1.0e-10_wp)
            call check(n_reports>2,  names(method)//'large initial step: step was not reduced')

            call reset(1.0_wp*idir)
            call s%integrate_to_event(0.0_wp,x0_orbit,h(ih),idir*tf,tol,t,xf,gf,ierr)
            call check(ierr==0, names(method)//'large initial step (event): ierr')
            call compare(names(method)//'large initial step (event): time',[t],[idir*tf],0.0_wp)
            call compare(names(method)//'large initial step (event)',xf,orbit(idir*tf),1.0e-10_wp)
        end do
    end do

    end subroutine test_large_initial_step
!*****************************************************************************************

!*****************************************************************************************
!>
!  Event finding.

    subroutine test_event(method,s)

    integer,intent(in) :: method
    class(rk_variable_step_class),intent(inout) :: s

    real(wp),parameter :: tol = 1.0e-13_wp

    type(stepsize_class) :: sz
    real(wp),dimension(6) :: xf,xf2
    real(wp) :: t,t2,gf,tmax,h,period
    integer :: ierr, idir, im, ih

    call sz%initialize(hmin=1.0e-8_wp,hmax=10.0_wp,accept_mode=2)
    period = 2.0_wp * acos(-1.0_wp) * &
             sqrt((1.0_wp/(2.0_wp/norm2(x0_orbit(1:3)) - dot_product(x0_orbit(4:6),x0_orbit(4:6))))**3)

    do im = 1, 2
        call s%initialize(n=6,f=twobody,rtol=[1.0e-13_wp],atol=[1.0e-13_wp],&
                          stepsize_method=sz,hinit_method=im,report=report,g=z_plane)
        do idir = 1, -1, -2
            do ih = 0, 10 ! different step sizes, so that the root is in different places in the step
                h = 0.05_wp * ih
                tmax = idir * 10.0_wp
                call reset(1.0_wp*idir)
                call s%integrate_to_event(0.0_wp,x0_orbit,h,tmax,tol,t,xf,gf,ierr)
                call check(ierr==0, names(method)//'event: ierr')
                call compare(names(method)//'event: g',[gf,xf(3)],[0.0_wp,0.0_wp],1.0e-11_wp)
                call compare(names(method)//'event: state',xf,orbit(t),1.0e-9_wp)
                call check(t*idir>0.0_wp .and. t*idir<period/2.0_wp+0.5_wp, names(method)//'event: time')
                call check(t_last==t, names(method)//'event: last time reported')
                ! there is only one crossing in this direction before this:
                call check(xf(6)*idir<0.0_wp, names(method)//'event: not the first crossing')
            end do

            ! continue to the next event (the root at the initial point is ignored):
            call reset(1.0_wp*idir)
            call s%integrate_to_event(t,xf,0.1_wp,t+tmax,1.0e-11_wp,t2,xf2,gf,ierr)
            call check(ierr==0, names(method)//'next event: ierr')
            call compare(names(method)//'next event: g',[gf,xf2(3)],[0.0_wp,0.0_wp],1.0e-11_wp)
            call compare(names(method)//'next event: state',xf2,orbit(t2),1.0e-9_wp)
            call check(abs(t2-t)>0.5_wp .and. abs(t2-t)<period, names(method)//'next event: time')
            call check(xf2(6)*idir>0.0_wp, names(method)//'next event: not the next crossing')
        end do
    end do

    ! event at a known time:
    call s%initialize(n=6,f=twobody,rtol=[1.0e-13_wp],atol=[1.0e-13_wp],&
                      stepsize_method=sz,g=time_event)
    do ih = 1, 10
        call s%integrate_to_event(0.0_wp,x0_orbit,0.1_wp*ih,10.0_wp,tol,t,xf,gf,ierr)
        call check(ierr==0, names(method)//'time event: ierr')
        call compare(names(method)//'time event: time',[t],[1.25_wp],1.0e-12_wp)
        call compare(names(method)//'time event: state',xf,orbit(1.25_wp),1.0e-10_wp)
    end do

    ! event is not found:
    call s%integrate_to_event(0.0_wp,x0_orbit,0.1_wp,1.0_wp,tol,t,xf,gf,ierr)
    call check(ierr==0, names(method)//'no event: ierr')
    call compare(names(method)//'no event: time',[t,gf],[1.0_wp,-0.25_wp],1.0e-15_wp)
    call compare(names(method)//'no event: state',xf,orbit(1.0_wp),1.0e-10_wp)

    ! nothing to do:
    call s%integrate_to_event(0.0_wp,x0_orbit,0.1_wp,0.0_wp,tol,t,xf,gf,ierr)
    call check(ierr==0, names(method)//'no time: ierr')
    call compare(names(method)//'no time: time',[t,gf],[0.0_wp,-1.25_wp],0.0_wp)
    call compare(names(method)//'no time: state',xf,x0_orbit,0.0_wp)

    end subroutine test_event
!*****************************************************************************************

!*****************************************************************************************
!>
!  A step of zero does nothing.

    subroutine test_zero_step(method)

    integer,intent(in) :: method

    type(stepsize_class) :: sz
    type(rkf78_class)    :: s1
    type(rkf89_class)    :: s2
    type(rkf108_class)   :: s4
    type(rkf1210_class)  :: s5
    type(rkf1412_class)  :: s6
    real(wp),dimension(6) :: xf,terr

    xf = 1.0_wp
    terr = 1.0_wp
    select case (method)
    case(1)
        call s1%initialize(6,twobody,[1.0_wp],[1.0_wp],sz); call s1%step(0.0_wp,x0_orbit,0.0_wp,xf,terr)
    case(2)
        call s2%initialize(6,twobody,[1.0_wp],[1.0_wp],sz); call s2%step(0.0_wp,x0_orbit,0.0_wp,xf,terr)
    case(4)
        call s4%initialize(6,twobody,[1.0_wp],[1.0_wp],sz); call s4%step(0.0_wp,x0_orbit,0.0_wp,xf,terr)
    case(5)
        call s5%initialize(6,twobody,[1.0_wp],[1.0_wp],sz); call s5%step(0.0_wp,x0_orbit,0.0_wp,xf,terr)
    case(6)
        call s6%initialize(6,twobody,[1.0_wp],[1.0_wp],sz); call s6%step(0.0_wp,x0_orbit,0.0_wp,xf,terr)
    case default
        return
    end select
    call compare(names(method)//'zero step: state',xf,x0_orbit,0.0_wp)
    call compare(names(method)//'zero step: error',terr,[0.0_wp,0.0_wp,0.0_wp,0.0_wp,0.0_wp,0.0_wp],0.0_wp)

    end subroutine test_zero_step
!*****************************************************************************************

!*****************************************************************************************
!>
!  The different options for the step size method.

    subroutine test_stepsize_options()

    type(rkf89_class) :: s
    type(stepsize_class) :: sz
    real(wp),dimension(6) :: xf
    integer :: ierr, mode, offset, irel
    real(wp),parameter :: tf = 5.0_wp
    real(wp),dimension(6),parameter :: tol = 1.0e-13_wp

    do mode = 1, 2
        do offset = 0, 1
            do irel = 0, 1
                call sz%initialize(hmin=1.0e-8_wp,hmax=0.5_wp,hfactor_reject=0.1_wp,hfactor_accept=4.0_wp,&
                                   norm=norm2_func,accept_mode=mode,relative_err=irel==1,&
                                   safety_factor=0.8_wp,p_exponent_offset=offset,max_attempts=20)
                ! use a tolerance for each variable:
                call s%initialize(n=6,f=twobody,rtol=tol,atol=tol,stepsize_method=sz,report=report)
                call reset(1.0_wp)
                call s%integrate(0.0_wp,x0_orbit,0.3_wp,tf,xf,ierr)
                call check(ierr==0, 'stepsize options: ierr')
                call compare('stepsize options',xf,orbit(tf),1.0e-10_wp)
                call check(max_step<=0.5_wp*(1.0_wp+10.0_wp*epsilon(1.0_wp)), 'stepsize options: hmax')
            end do
        end do
    end do

    end subroutine test_stepsize_options
!*****************************************************************************************

!*****************************************************************************************
!>
!  Error cases for `integrate`.

    subroutine test_integrate_errors()

    type(rkf78_class) :: s
    type(stepsize_class) :: sz
    real(wp),dimension(6) :: xf
    integer :: ierr

    call s%integrate(0.0_wp,x0_orbit,0.1_wp,1.0_wp,xf,ierr)
    call check(ierr==-1, 'integrate: not initialized')

    call sz%initialize(hmin=1.0e-8_wp)
    call s%initialize(n=6,f=twobody,rtol=[1.0e-12_wp],atol=[1.0e-12_wp],stepsize_method=sz,hinit_method=3)
    call s%integrate(0.0_wp,x0_orbit,0.0_wp,1.0_wp,xf,ierr)
    call check(ierr==-2, 'integrate: invalid hinit_method')

    call s%integrate(1.0_wp,x0_orbit,0.0_wp,1.0_wp,xf,ierr) ! nothing to do
    call check(ierr==0, 'integrate: no time: ierr')
    call compare('integrate: no time',xf,x0_orbit,0.0_wp)

    call sz%initialize(hmin=1.0e-8_wp,hfactor_reject=0.9_wp,max_attempts=2)
    call s%initialize(n=6,f=twobody,rtol=[1.0e-14_wp],atol=[1.0e-14_wp],stepsize_method=sz)
    call s%integrate(0.0_wp,x0_orbit,2.0_wp,10.0_wp,xf,ierr)
    call check(ierr==-3, 'integrate: too many attempts')

    call sz%initialize(hmin=1.0_wp,hfactor_reject=0.01_wp,max_attempts=100)
    call s%initialize(n=6,f=twobody,rtol=[1.0e-14_wp],atol=[1.0e-14_wp],stepsize_method=sz)
    call s%integrate(0.0_wp,x0_orbit,2.0_wp,10.0_wp,xf,ierr)
    call check(ierr==-4, 'integrate: minimum step')

    end subroutine test_integrate_errors
!*****************************************************************************************

!*****************************************************************************************
!>
!  Error cases for `integrate_to_event`.

    subroutine test_event_errors()

    type(rkf78_class) :: s
    type(stepsize_class) :: sz
    real(wp),dimension(6) :: xf
    real(wp) :: t,gf
    integer :: ierr
    real(wp),parameter :: tol = 1.0e-12_wp

    call sz%initialize(hmin=1.0e-8_wp)
    call s%initialize(n=6,f=twobody,rtol=[1.0e-12_wp],atol=[1.0e-12_wp],stepsize_method=sz)
    call s%integrate_to_event(0.0_wp,x0_orbit,0.1_wp,1.0_wp,tol,t,xf,gf,ierr)
    call check(ierr==-2, 'integrate_to_event: no event function')

    call s%initialize(n=6,f=twobody,rtol=[1.0e-12_wp],atol=[1.0e-12_wp],stepsize_method=sz,&
                      hinit_method=3,g=z_plane)
    call s%integrate_to_event(0.0_wp,x0_orbit,0.0_wp,1.0_wp,tol,t,xf,gf,ierr)
    call check(ierr==-3, 'integrate_to_event: invalid hinit_method')

    call sz%initialize(hmin=1.0e-8_wp,hfactor_reject=0.9_wp,max_attempts=2)
    call s%initialize(n=6,f=twobody,rtol=[1.0e-14_wp],atol=[1.0e-14_wp],stepsize_method=sz,g=z_plane)
    call s%integrate_to_event(0.0_wp,x0_orbit,2.0_wp,10.0_wp,tol,t,xf,gf,ierr)
    call check(ierr==-4, 'integrate_to_event: too many attempts')

    call sz%initialize(hmin=1.0_wp,hfactor_reject=0.01_wp,max_attempts=100)
    call s%initialize(n=6,f=twobody,rtol=[1.0e-14_wp],atol=[1.0e-14_wp],stepsize_method=sz,g=z_plane)
    call s%integrate_to_event(0.0_wp,x0_orbit,2.0_wp,10.0_wp,tol,t,xf,gf,ierr)
    call check(ierr==-5, 'integrate_to_event: minimum step')

    call s%destroy()
    call s%integrate_to_event(0.0_wp,[real(wp) ::],2.0_wp,10.0_wp,tol,t,xf(1:0),gf,ierr)
    call check(ierr==-1, 'integrate_to_event: not initialized')

    end subroutine test_event_errors
!*****************************************************************************************

!*****************************************************************************************
!>
!  Check the step sizes computed by [[stepsize_class]], and the norm functions.

    subroutine test_stepsize_class()

    type(stepsize_class) :: sz
    real(wp) :: hnew
    logical :: accept
    integer,parameter :: p = 4

    call compare('norm2_func', [norm2_func([3.0_wp,-4.0_wp])],  [5.0_wp], 1.0e-14_wp)
    call compare('maxval_func',[maxval_func([3.0_wp,-4.0_wp])], [4.0_wp], 0.0_wp)

    call sz%initialize(safety_factor=0.9_wp,accept_mode=1)
    call sz%compute_stepsize(10.0_wp,1.0e-9_wp,1.0e-7_wp,p,hnew,accept)
    call check(.not. accept, 'compute_stepsize: should be rejected')
    call compare('compute_stepsize: rejected',[hnew],[10.0_wp*0.9_wp*0.01_wp**0.25_wp],1.0e-12_wp)

    call sz%compute_stepsize(-10.0_wp,1.0e-7_wp,1.0e-9_wp,p,hnew,accept)
    call check(accept, 'compute_stepsize: should be accepted')
    call compare('compute_stepsize: accepted',[hnew],[-10.0_wp*0.9_wp*100.0_wp**0.25_wp],1.0e-12_wp)

    ! the tolerance is per unit step, and the exponent is 1/(p+1):
    call sz%initialize(relative_err=.true.,p_exponent_offset=1)
    call sz%compute_stepsize(10.0_wp,1.0e-9_wp,1.0e-7_wp,p,hnew,accept)
    call check(.not. accept, 'compute_stepsize: should be rejected')
    call compare('compute_stepsize: relative',[hnew],[10.0_wp*0.9_wp*0.1_wp**0.2_wp],1.0e-12_wp)

    ! limits:
    call sz%destroy()
    call sz%initialize(hmin=1.0_wp,hmax=15.0_wp,hfactor_reject=0.5_wp,hfactor_accept=2.0_wp)
    call sz%compute_stepsize(10.0_wp,1.0e-9_wp,1.0_wp,p,hnew,accept)
    call check(.not. accept, 'compute_stepsize: should be rejected')
    call compare('compute_stepsize: hfactor_reject',[hnew],[5.0_wp],1.0e-12_wp)
    call sz%compute_stepsize(5.0_wp,1.0_wp,1.0e-9_wp,p,hnew,accept)
    call check(accept, 'compute_stepsize: should be accepted')
    call compare('compute_stepsize: hfactor_accept',[hnew],[10.0_wp],1.0e-12_wp)
    call sz%compute_stepsize(10.0_wp,1.0_wp,0.0_wp,p,hnew,accept) ! no error
    call check(accept, 'compute_stepsize: should be accepted')
    call compare('compute_stepsize: hmax',[hnew],[15.0_wp],1.0e-12_wp)
    call sz%compute_stepsize(-1.5_wp,1.0e-9_wp,1.0_wp,p,hnew,accept)
    call check(.not. accept, 'compute_stepsize: should be rejected')
    call compare('compute_stepsize: hmin',[hnew],[-1.0_wp],1.0e-12_wp)

    end subroutine test_stepsize_class
!*****************************************************************************************

!*****************************************************************************************
end program rk_variable_step_tests
!*****************************************************************************************
