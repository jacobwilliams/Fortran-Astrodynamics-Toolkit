!*****************************************************************************************
!>
!  Abstract class for celestial body ephemerides.

    module ephemeris_module

    use kind_module
    use celestial_body_module

    implicit none

    private

    type,abstract,public :: ephemeris_class
        !! abstract class for interfacing with ephemeris systems.
        private
    contains
        private
        procedure(rv_func),deferred,public :: get_rv  !! get the state of one body w.r.t. another body.
        procedure(r_func),deferred,public :: get_r  !! get the position of one body w.r.t. another body.
        procedure,public :: get_rva => default_get_rva !! get the position, velocity, and acceleration
                                                       !! of one body w.r.t. another body.
    end type ephemeris_class

    public :: default_get_rva

    real(wp),parameter :: rva_step = 300.0_wp !! the step size for the finite difference
                                             !! accelerations in [[default_get_rva]] [sec]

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
!  of the velocities from `get_rv`, with a step of 300 seconds. It requires the
!  ephemeris to be available for 900 seconds before and after `et`.
!
!  The relative error is about \( \delta t / h \), where \( \delta t \) is the rounding
!  error of the time used inside the ephemeris and \( h \) is the step.
!  For example, for an ephemeris that uses the Julian date, \( \delta t \) is about `2e-5`
!  seconds, so this is about `1e-8`. For a body with a fast orbit, there is also the
!  truncation error, which is about \( (\omega h)^6/140 \) for an angular rate \( \omega \)
!  (`1e-9` for Phobos).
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
    real(wp),dimension(6) :: rvp !! state at `et + k*rva_step`
    real(wp),dimension(6) :: rvm !! state at `et - k*rva_step`
    integer :: k !! counter

    rva = 0.0_wp
    call me%get_rv(et,targ,obs,rva(1:6),status_ok)
    if (.not. status_ok) then
        rva = 0.0_wp
        return
    end if

    do k = 1, 3
        call me%get_rv(et+k*rva_step,targ,obs,rvp,status_ok)
        if (status_ok) call me%get_rv(et-k*rva_step,targ,obs,rvm,status_ok)
        if (.not. status_ok) then
            rva = 0.0_wp
            return
        end if
        rva(7:9) = rva(7:9) + coeffs(k) * (rvp(4:6) - rvm(4:6)) / rva_step
    end do

    end subroutine default_get_rva
!*****************************************************************************************

!*****************************************************************************************
    end module ephemeris_module
!*****************************************************************************************
