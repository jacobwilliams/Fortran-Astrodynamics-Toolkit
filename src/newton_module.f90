!*******************************************************************************
!>
!  Basic Newton solvers.

    module newton_module

    use kind_module,    only: wp
    use numbers_module

    implicit none

    private

    public :: newton
    public :: newton_bounded

    abstract interface
        subroutine func(x,f)
        !! interface for the function and derivative
        import :: wp
        implicit none
        real(wp),intent(in)  :: x
        real(wp),intent(out) :: f
        end subroutine func
    end interface

    contains
!*******************************************************************************

!*******************************************************************************
!>
!  Newton's method for root finding of scalar function f(x)

    subroutine newton(x,f,dfdx,ftol,xtol,max_iter,xs,fx,iflag)

    implicit none

    real(wp),intent(in)    :: x         !! initial point (initial guess)
    procedure(func)        :: f         !! function f(x)
    procedure(func)        :: dfdx      !! first derivative function f'(x)
    real(wp),intent(in)    :: ftol      !! convergence tolerance for f(x)
    real(wp),intent(in)    :: xtol      !! convergence tolerance for x
    integer,intent(in)     :: max_iter  !! the maximum number of iterations
    real(wp),intent(out)   :: xs        !! the value where f(x) is zero
    real(wp),intent(out)   :: fx        !! the value of f(x) at the root xs
    integer,intent(out)    :: iflag     !! status flag:
                                        !!  0 : absolute convergence in f
                                        !!  1 : relative convergence in x
                                        !! -1 : Error: derivative is zero
                                        !! -2 : Error: max iterations exceeded

    real(wp)  :: f1,df1,x1,x1_prev
    integer   :: iter
    real(wp),parameter :: alpha = one !! step factor

    x1 = x

    do iter = 1,max_iter

        call f(x1, f1)
        if (abs(f1)<=ftol) then
            iflag = 0
            exit
        end if

        call dfdx(x1, df1)
        if (df1==zero) then
            iflag = -1
            exit
        end if

        x1_prev = x1
        x1 = x1 - alpha * ( f1 / df1 )

        if (abs(x1_prev-x1)<=xtol) then
            iflag = 1
            exit
        end if

    end do

    ! max iterations exceeded
    if (iter>max_iter) iflag = -2

    !return results:
    xs  = x1
    fx  = f1

    end subroutine newton
!*******************************************************************************

!*******************************************************************************
!>
!  Newton's method for root finding of scalar function f(x), where the root is
!  known to be in an interval. A bisection step is used if the Newton step is
!  outside the interval, or if it is not converging fast enough. So, unlike
!  [[newton]], it can not diverge.
!
!@note `f(xlow)` and `f(xhigh)` must have opposite signs (this is not checked).

    subroutine newton_bounded(x,f,dfdx,xlow,xhigh,ftol,xtol,max_iter,xs,fx,iflag)

    implicit none

    real(wp),intent(in)    :: x         !! initial point (initial guess)
    procedure(func)        :: f         !! function f(x)
    procedure(func)        :: dfdx      !! first derivative function f'(x)
    real(wp),intent(in)    :: xlow      !! lower bound of the interval
    real(wp),intent(in)    :: xhigh     !! upper bound of the interval
    real(wp),intent(in)    :: ftol      !! convergence tolerance for f(x)
    real(wp),intent(in)    :: xtol      !! convergence tolerance for x
    integer,intent(in)     :: max_iter  !! the maximum number of iterations
    real(wp),intent(out)   :: xs        !! the value where f(x) is zero
    real(wp),intent(out)   :: fx        !! the value of f(x) at the last iteration
    integer,intent(out)    :: iflag     !! status flag:
                                        !!  0 : absolute convergence in f
                                        !!  1 : absolute convergence in x
                                        !! -2 : Error: max iterations exceeded

    real(wp) :: xl,xu    !! current interval
    real(wp) :: fl       !! function at the lower bound
    real(wp) :: x1,f1,df1,xnew
    real(wp) :: dx       !! last step size
    real(wp) :: dx_prev  !! the one before that
    integer  :: iter     !! counter

    xl = xlow
    xu = xhigh
    call f(xl, fl)

    x1 = min(max(x,xl),xu)
    dx = xu - xl
    dx_prev = dx
    iflag = -2

    do iter = 1,max_iter

        call f(x1, f1)
        if (abs(f1)<=ftol) then
            iflag = 0
            exit
        end if

        ! update the interval:
        if ((f1<zero) .eqv. (fl<zero)) then
            xl = x1
        else
            xu = x1
        end if

        ! (the tests are written so that bisection is used if `xnew` is a NaN)
        call dfdx(x1, df1)
        xnew = x1 - f1 / sign(max(abs(df1),tiny(one)),df1)
        ! (`xnew` can be equal to a bound, since `x1` is now one of them, and
        ! the step is zero if it has converged to the roundoff level)
        if (.not. (xnew>=xl .and. xnew<=xu .and. abs(xnew-x1)<=abs(dx_prev)/two)) &
            xnew = xl + (xu-xl)/two

        dx_prev = dx
        dx = xnew - x1
        x1 = xnew

        if (abs(dx)<=xtol) then
            iflag = 1
            exit
        end if

    end do

    !return results:
    xs  = x1
    fx  = f1

    end subroutine newton_bounded
!*******************************************************************************

!*******************************************************************************
    end module newton_module
!*******************************************************************************
