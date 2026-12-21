!*****************************************************************************************
!>
!  Abstract class for celestial body ephemerides.

    module ephemeris_module

    use kind_module
    use celestial_body_module

    implicit none

    private

    real(wp),parameter,public :: default_rva_step = 300.0_wp !! the default step size for the finite
                                                             !! difference accelerations in
                                                             !! [[default_get_rva]] [sec]

    type,abstract,public :: ephemeris_class
        !! abstract class for interfacing with ephemeris systems.
        private
        real(wp) :: rva_step = default_rva_step !! the step size for the finite difference
                                                !! accelerations in [[default_get_rva]] [sec]
    contains
        private
        procedure(rv_func),deferred,public :: get_rv  !! get the state of one body w.r.t. another body.
        procedure(r_func),deferred,public :: get_r  !! get the position of one body w.r.t. another body.
        procedure,public :: get_rva => default_get_rva !! get the position, velocity, and acceleration
                                                       !! of one body w.r.t. another body.
        procedure,public :: set_rva_step !! set the finite difference step size for [[default_get_rva]].
        procedure,public :: get_rva_step !! get the finite difference step size for [[default_get_rva]].
    end type ephemeris_class

    public :: default_get_rva

    abstract interface
        subroutine rv_func(me,et,targ,obs,rv,status_ok)
        !! function to return the state of the `targ` body relative to
        !! the `obs` body, in the inertial frame [ICRF].
        import :: wp,ephemeris_class,celestial_body
        implicit none
        class(ephemeris_class),intent(inout) :: me
        real(wp),intent(in)                  :: et         !! ephemeris time [sec]
        type(celestial_body),intent(in)      :: targ       !! target body
        type(celestial_body),intent(in)      :: obs        !! observer body
        real(wp),dimension(6),intent(out)    :: rv         !! state of targ w.r.t. obs
        logical,intent(out)                  :: status_ok  !! true if there were no problems
        end subroutine rv_func
        subroutine r_func(me,et,targ,obs,r,status_ok)
        !! function to return the position of the `targ` body relative to
        !! the `obs` body, in the inertial frame [ICRF].
        import :: wp,ephemeris_class,celestial_body
        implicit none
        class(ephemeris_class),intent(inout) :: me
        real(wp),intent(in)                  :: et         !! ephemeris time [sec]
        type(celestial_body),intent(in)      :: targ       !! target body
        type(celestial_body),intent(in)      :: obs        !! observer body
        real(wp),dimension(3),intent(out)    :: r          !! position vector of targ w.r.t. obs
        logical,intent(out)                  :: status_ok  !! true if there were no problems
        end subroutine r_func
    end interface

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  Return the state and acceleration of the `targ` body relative to
!  the `obs` body, in the inertial frame [ICRF].
!
!  This default computes the acceleration with 6th order central finite differences
!  of the velocities from `get_rv`, with a step \( h \) set by [[set_rva_step]]
!  (300 seconds by default). It requires the ephemeris to be available for \( 3h \)
!  before and after `et` (900 seconds for the default).
!
!  The relative error is about \( \delta t / h \), where \( \delta t \) is the rounding
!  error of the time used inside the ephemeris and \( h \) is the step.
!  For example, for an ephemeris that uses the Julian date, \( \delta t \) is about `2e-5`
!  seconds, so this is about `1e-8`. For a body with a fast orbit, there is also the
!  truncation error, which is about \( (\omega h)^6/140 \) for an angular rate \( \omega \)
!  (`1e-9` for Phobos with the default step, but `1e-5` for a spacecraft in low Earth
!  orbit, which needs a smaller step such as 60 seconds).
!
!  An ephemeris that can compute the acceleration directly can override this
!  (see [[jpl_ephemeris]] and [[standish_ephemeris]]).

    subroutine default_get_rva(me,et,targ,obs,rva,status_ok)

    implicit none

    class(ephemeris_class),intent(inout) :: me
    real(wp),intent(in)                  :: et         !! ephemeris time [sec]
    type(celestial_body),intent(in)      :: targ       !! target body
    type(celestial_body),intent(in)      :: obs        !! observer body
    real(wp),dimension(9),intent(out)    :: rva        !! position, velocity, and acceleration of
                                                       !! `targ` w.r.t. `obs` [km, km/s, km/s^2]
    logical,intent(out)                  :: status_ok  !! true if there were no problems

    real(wp),dimension(3),parameter :: coeffs = [45.0_wp,-9.0_wp,1.0_wp]/60.0_wp !! the finite difference weights
    real(wp),dimension(6) :: rvp !! state at `et + k*h`
    real(wp),dimension(6) :: rvm !! state at `et - k*h`
    real(wp) :: h !! the step size [sec]
    integer :: k !! counter

    h = me%rva_step

    rva = 0.0_wp
    call me%get_rv(et,targ,obs,rva(1:6),status_ok)
    if (.not. status_ok) then
        rva = 0.0_wp
        return
    end if

    do k = 1, 3
        call me%get_rv(et+k*h,targ,obs,rvp,status_ok)
        if (status_ok) call me%get_rv(et-k*h,targ,obs,rvm,status_ok)
        if (.not. status_ok) then
            rva = 0.0_wp
            return
        end if
        rva(7:9) = rva(7:9) + coeffs(k) * (rvp(4:6) - rvm(4:6)) / h
    end do

    end subroutine default_get_rva
!*****************************************************************************************

!*****************************************************************************************
!>
!  Set the step size for the finite difference accelerations in [[default_get_rva]].
!  A value that is not positive resets it to the default (300 seconds).
!
!  This has no effect on an ephemeris that computes the acceleration directly
!  (such as [[jpl_ephemeris]] and [[standish_ephemeris]]).

    subroutine set_rva_step(me,h)

    implicit none

    class(ephemeris_class),intent(inout) :: me
    real(wp),intent(in)                  :: h  !! the step size [sec]

    if (h>0.0_wp) then
        me%rva_step = h
    else
        me%rva_step = default_rva_step
    end if

    end subroutine set_rva_step
!*****************************************************************************************

!*****************************************************************************************
!>
!  Get the step size for the finite difference accelerations in [[default_get_rva]].

    pure function get_rva_step(me) result(h)

    implicit none

    class(ephemeris_class),intent(in) :: me
    real(wp)                          :: h  !! the step size [sec]

    h = me%rva_step

    end function get_rva_step
!*****************************************************************************************

!*****************************************************************************************
    end module ephemeris_module
!*****************************************************************************************
