!*****************************************************************************************
!> author: Jacob Williams
!
!  This module contains the Izzo, Gooding, Arora/Russell, and McElreath algorithms for
!  solving Lambert's problem, and the partial derivatives of the solution.

    module lambert_module

    use kind_module,      only: wp
    use numbers_module
    use vector_module,    only: cross, unit, ucross, outer_product

    implicit none

    private

    !constants:
    real(wp),parameter :: log2       = log(two)
    real(wp),parameter :: two_third  = two/three
    real(wp),parameter :: four_third = four/three
    real(wp),parameter :: five_half  = five/two
    real(wp),parameter :: three_half = three/two

    abstract interface
        function func(t) result(f)  !! interface to the [[zeroin]] input function
        import :: wp
        implicit none
        real(wp),intent(in)  :: t  !! Independant variable for the function.
        real(wp)             :: f  !! The function evaluated at `t`.
        end function func
    end interface

    !public routines:
    public :: solve_lambert_izzo
    public :: solve_lambert_gooding
    public :: solve_lambert_arorarussell
    public :: solve_lambert_mcelreath
    public :: lambert_partials

    public :: lambert_test

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  Solve Lambert's problem using Izzo's method.
!
!# References
!
!  1. D. Izzo, [Revisiting Lambert's Problem](http://arxiv-web3.library.cornell.edu/abs/1403.2705)
!     [v2] Tue, 24 Jun 2014 13:08:37 GMT (606kb,D)
!  2. [PyKEP](https://github.com/esa/pykep)
!  3. R. A. Battin, "An Introduction to the Mathematics and Methods of
!     Astrodynamics (Revised Edition)", AIAA Education Series, 1999.

    subroutine solve_lambert_izzo(r1,r2,tof,mu,long_way,multi_revs,v1,v2,status_ok)

    implicit none

    real(wp),dimension(3),intent(in)                :: r1            !! first cartesian position [km]
    real(wp),dimension(3),intent(in)                :: r2            !! second cartesian position [km]
    real(wp),intent(in)                             :: tof           !! time of flight [sec]
    real(wp),intent(in)                             :: mu            !! gravity parameter [km^3/s^2]
    logical,intent(in)                              :: long_way      !! when true, do "long way" (>pi) transfers
    integer,intent(in)                              :: multi_revs    !! maximum number of multi-rev solutions to compute
    real(wp),dimension(:,:),allocatable,intent(out) :: v1            !! vector containing 3d arrays with the cartesian components of the velocities at r1
    real(wp),dimension(:,:),allocatable,intent(out) :: v2            !! vector containing 3d arrays with the cartesian components of the velocities at r2
    logical,intent(out)                             :: status_ok     !! true if everything is OK

    !local variables:
    real(wp),dimension(:),allocatable :: x
    real(wp),dimension(3) :: r1_hat,r2_hat,h_hat,it1,it2,c
    real(wp) :: s,cmag,lambda2,lambda3,lambda5,t,t00,t0,t1,r1mag,r2mag,&
                d3t,d2t,dt,err,t_min,x_old,x_new,term,lambda,&
                gamma,rho,sigma,vr1,vt1,vr2,vt2,y,vt,ly
    integer :: n_solutions,it,m_nmax,i,iter

    !tolerances are from [2]
    integer,parameter   :: max_halley_iters = 12         !! for halley iterations
    real(wp),parameter  :: halley_tol       = 1e-13_wp   !! for halley iterations
    real(wp),parameter  :: htol_singlerev   = 1e-5_wp    !! for householder iterations
    real(wp),parameter  :: htol_multirev    = 1e-8_wp    !! for householder iterations

    real(wp),parameter  :: battin = 0.01_wp !! use the battin series if `abs(x-1)` is less than this

    !======= Begin Algorithm 1 in [1] =======

    r1mag = norm2(r1)
    r2mag = norm2(r2)

    !check for valid inputs:
    if (.not. (all([r1mag,r2mag,mu,tof]>zero) .and. all([r1mag,r2mag,mu,tof]<=huge(one)))) then ! (also if NaN)
        write(*,*) 'Error in solve_lambert_izzo: invalid input'
        status_ok = .false.
        return
    end if

    status_ok = .true.

    c       = r2 - r1
    cmag    = norm2(c)
    s       = (cmag + r1mag + r2mag) / two
    t       = sqrt(two*mu/(s*s*s)) * tof
    r1_hat  = unit(r1)
    r2_hat  = unit(r2)
    h_hat   = ucross(r1_hat,r2_hat)
    lambda2 = one - cmag/s
    lambda  = sqrt(lambda2)

    if ( all(h_hat == zero) ) then
        write(*,*) 'Warning: pi transfer in solve_lambert_izzo'
        !arbitrarily choose the transfer plane:
        h_hat = [zero,zero,one]
    end if

    it1 = ucross(h_hat,r1_hat)
    it2 = ucross(h_hat,r2_hat)
    if (long_way) then
        lambda = -lambda
        it1 = -it1
        it2 = -it2
    end if

    lambda3 = lambda*lambda2
    lambda5 = lambda2*lambda3
    t1 = two_third * (one - lambda3)

    !======= Begin Algorithm 2 in [1] =======
    ![xlist, ylist] = findxy(lambda, tof)

    ! maximum number of revolutions for which a solution exists:
    m_nmax = floor(t/pi)

    t00 = acos(lambda) + lambda*sqrt(one-lambda2)
    t0 = t00 + m_nmax*pi

    if (t < t0 .and. m_nmax > 0) then    ! Compute xm and tm using Halley

        dt = zero
        d2t = zero
        d3t = zero
        it = 0
        err = one
        t_min = t0
        x_old = zero
        x_new = zero

        do

            call dtdx(dt,d2t,d3t,x_old,m_nmax,t_min)
            if (dt /= zero) x_new = x_old - dt*d2t/(d2t * d2t - dt * d3t / two)
            err = abs(x_old-x_new)
            if ( (err<halley_tol) .or. (it>max_halley_iters) ) exit
            call compute_tof(x_new,m_nmax,t_min)
            x_old = x_new
            it = it + 1

        end do

        if (t_min > t) m_nmax = m_nmax - 1

    end if
    !======= End Algorithm 2 =======

    !mmax is the maximum number of revolutions.
    !Truncate to user-input multi_revs value if it is larger.
    m_nmax = min(multi_revs,m_nmax)

    !the number of solutions to the problem:
    n_solutions = m_nmax*2 + 1

    !allocate output arrays:
    allocate(v1(3,n_solutions))
    allocate(v2(3,n_solutions))
    allocate(x(n_solutions))

    ! Find the x value for each solution:

    ! initial guess for 0 rev solution:

    if (t>=t00) then

        x(1) = -(t-t00)/(t-t00+four)                        !from [2]

    elseif (t<=t1) then

        x(1) = five_half * (t1*(t1-t))/(t*(one-lambda5)) + one

    else

        x(1) = (t/t00) ** ( log2 / log(t1/t00) ) - one      !from [2]

    end if

    ! 0 rev solution:

    iter = householder(t, x(1), 0, htol_singlerev)

    ! multi-rev solutions:

    do i = 1,m_nmax

        !Eqn 31:

        ! left solution:
        term     = ((i*pi+pi)/(eight*t)) ** two_third
        x(2*i)   = (term-one)/(term+one)
        iter     = householder(t, x(2*i), i, htol_multirev)

        ! right solution:
        term     = ((eight*t)/(i*pi)) ** two_third
        x(2*i+1) = (term-one)/(term+one)
        iter     = householder(t, x(2*i+1), i, htol_multirev)

    end do

    ! construct terminal velocity vectors using each x:

    gamma = sqrt(mu*s/two)
    rho   = (r1mag-r2mag) / cmag
    sigma = sqrt(r1mag*r2mag)*norm2(r1_hat-r2_hat)/cmag  ! = sqrt(1-rho^2), but accurate for small
                                                         ! angles (where rho^2 can be > 1 due to rounding)

    do i=1,n_solutions

        y   = sqrt(one - lambda2 + lambda2*x(i)*x(i))
        ly  = lambda*y
        vr1 = gamma*((ly-x(i))-rho*(ly+x(i)))/r1mag
        vr2 = -gamma*((ly-x(i))+rho*(ly+x(i)))/r2mag
        vt  = gamma*sigma*(y+lambda*x(i))
        vt1 = vt/r1mag
        vt2 = vt/r2mag

        v1(:,i) = vr1*r1_hat + vt1*it1   !terminal velocity vectors
        v2(:,i) = vr2*r2_hat + vt2*it2   !

    end do

    deallocate(x)

    ! make sure all the solutions are valid (no NaN or Infinity):
    status_ok = all(abs(v1)<=huge(one)) .and. all(abs(v2)<=huge(one))

    contains
!*****************************************************************************************

    !*************************************************************************************
        function householder(t,x,n,eps) result(it)

        !! Householder root solver for x.

        implicit none

        integer                 :: it
        real(wp),intent(in)     :: t
        real(wp),intent(inout)  :: x    !! input is initial guess
        integer,intent(in)      :: n
        real(wp),intent(in)     :: eps

        real(wp) :: xnew,tof,delta,dt,d2t,d3t,dt2,term

        integer,parameter :: max_iters = 15

        do it = 1, max_iters

            call compute_tof(x,n,tof)
            call dtdx(dt,d2t,d3t,x,n,tof)

            delta = tof-t
            dt2   = dt*dt
            term  = delta*(dt2-delta*d2t/two)/&
                    (dt*(dt2-delta*d2t)+d3t*delta*delta/six)
            xnew  = x - term    ! Ref. [1], p. 12.
            x     = xnew

            if (abs(term)<=eps) exit

        end do

        end function householder
    !*************************************************************************************

    !*************************************************************************************
        subroutine dtdx(dt,d2t,d3t,x,n,t)

        !! Compute 1st-3rd derivatives for the Householder iterations.

        implicit none

        real(wp),intent(out)  :: dt
        real(wp),intent(out)  :: d2t
        real(wp),intent(out)  :: d3t
        real(wp),intent(in)   :: x
        integer,intent(in)    :: n
        real(wp),intent(in)   :: t

        real(wp) :: umx2,y,y2,y3,y5,umx2_inv
        real(wp) :: eta,e,de,b,db,f,df,d2f

        umx2     = one-x*x
        y        = sqrt(one-lambda2*umx2)    !Ref [1], p. 6
        y2       = y*y
        y3       = y2*y
        y5       = y3*y2

        if (n==0 .and. abs(x-one)<battin) then

            ! the equations below are singular for a parabola (x=1), so
            ! differentiate the battin series instead (Ref. [1], Eqn. 20).

            if (lambda*x>=zero) then
                eta = (one-lambda2)/(y + lambda*x)
            else
                eta = y - lambda*x
            end if
            call battin_series((one - lambda - x*eta)/two,f,df,d2f)

            e   = eta/y
            de  = -lambda*eta*(y + lambda*x)/y3
            b   = two*lambda*eta**2*f + eta**4*df/three + two*lambda2
            db  = -e*(four*lambda2*eta*f + seven/three*lambda*eta**3*df + eta**5*d2f/six)
            dt  = -e*b
            d2t = -(de*b + e*db)
            ! this one is only exact at x=1, but it has
            ! a very small effect on the householder step:
            d3t = -(15.0_wp*d2t - six*(one-lambda2)*lambda5*(one-five*lambda2*x*x/y2)/y5)/(nine*x)
            return

        end if

        umx2_inv = one/umx2

        !Ref [1], Eqn. 22:

        dt       = umx2_inv * (three*t*x - two + two*lambda3*x/y)
        d2t      = umx2_inv * (three*t + five*x*dt + two*(one-lambda2)*lambda3/y3)
        d3t      = umx2_inv * (seven*x*d2t + eight*dt - six*(one-lambda2)*lambda5*x/y5)

        end subroutine dtdx
    !*************************************************************************************

    !*************************************************************************************
        subroutine compute_tof(x,n,tof)

        !!  Compute time of flight from x

        implicit none

        real(wp),intent(in)   :: x
        integer,intent(in)    :: n
        real(wp),intent(out)  :: tof

        real(wp),parameter :: lagrange = 0.2_wp

        real(wp) :: dist,k,e,rho,z,eta,s1,q,y,g,d,l,f,df,d2f,a,alpha,beta

        dist = abs(x-one)

        if (dist < lagrange .and. dist > battin) then    !use lagrange tof expression

            !See Ref. [1], Eqn. 9

            a = one / (one-x*x)

            if (a>zero) then   !ellipse

                alpha = two * acos(x)
                beta = two * asin(sqrt(lambda2/a))
                if (lambda<zero) beta = -beta
                tof = ((a*sqrt(a)*((alpha-sin(alpha))-(beta-sin(beta))+two*pi*n))/two)

            else   !hyperbola

                alpha = two * acosh(x)
                beta = two * asinh(sqrt(-lambda2/a))
                if (lambda<zero) beta = -beta
                tof = (-a*sqrt(-a)*((beta-sinh(beta))-(alpha-sinh(alpha)))/two)

            end if

        else

            k    = lambda2
            e    = x*x - one
            rho  = abs(e)
            z    = sqrt(one+k*e)

            if (dist < battin) then  ! use battin series tof expression

                !Equation 20 in [1]:
                !
                !See also: Ref. [3], Eqn. 7.30, p. 304.

                eta = z - lambda*x
                s1  = (one - lambda - x*eta)/two
                call battin_series(s1,f,df,d2f)
                q   = four_third*f
                tof = (eta*eta*eta*q + four*lambda*eta)/two
                if (n>0) tof = tof + n*pi / (rho**three_half)  ! (rho is zero for a parabola)

            else  ! use lancaster tof expresion

                y = sqrt(rho)
                g = x*z - lambda*e
                d = zero
                if (e < zero) then
                    l = acos(g)
                    d = n*pi+l
                else
                    f = y*(z-lambda*x)
                    d = log(f+g)
                end if
                tof = (x-lambda*z-d/y)/e

            end if

        end if

        end subroutine compute_tof
    !*************************************************************************************

    end subroutine solve_lambert_izzo
!*****************************************************************************************

!*****************************************************************************************
!>
!  Solve Lambert's problem using Gooding's method.
!
!# References
!
!  1. R. H, Gooding. "[A procedure for the solution of Lambert's orbital
!     boundary-value problem](http://adsabs.harvard.edu/abs/1990CeMDA..48..145G)"
!     Celestial Mechanics and Dynamical Astronomy,
!     vol. 48, no. 2, 1990, p. 145-165.
!  2. A. Klumpp, "Performance Comparision of Lambert and Kepler Algorithms",
!     JPL Interoffice Memorandum, 314.1-0426-ARK, Jan 2, 1991.
!     [Zip](http://derastrodynamics.com/docs/lambert_papers_v1.zip)

    subroutine solve_lambert_gooding(r1,r2,tof,mu,long_way,multi_revs,v1,v2,status_ok)

    implicit none

    real(wp),dimension(3),intent(in)                :: r1         !! first cartesian position [km]
    real(wp),dimension(3),intent(in)                :: r2         !! second cartesian position [km]
    real(wp),intent(in)                             :: tof        !! time of flight [sec]
    real(wp),intent(in)                             :: mu         !! gravity parameter [km^3/s^2]
    logical,intent(in)                              :: long_way   !! when true, do "long way" (>pi) transfers
    integer,intent(in)                              :: multi_revs !! maximum number of multi-rev solutions to compute
    real(wp),dimension(:,:),allocatable,intent(out) :: v1         !! vector containing 3d arrays with the cartesian components of the velocities at r1
    real(wp),dimension(:,:),allocatable,intent(out) :: v2         !! vector containing 3d arrays with the cartesian components of the velocities at r2
    logical,intent(out)                             :: status_ok  !! true if everything is OK

    integer                 :: i,j,k,n,n_solutions
    real(wp)                :: pa,sin_half,cos_half,r1mag,r2mag,dr,r1r2
    real(wp),dimension(3,2) :: vt1,vt2
    real(wp),dimension(3)   :: r1hat,r2hat,r1xr2,rho,r1xr2_hat,etai,etaf
    real(wp),dimension(2)   :: vri,vti,vrf,vtf

    !temp arrays to hold all the solutions:
    ! they will be packed into the output arrays
    logical,dimension(2*multi_revs+1) :: solution_exists
    real(wp),dimension(3,1+2*multi_revs) :: all_vt1, all_vt2

    r1mag = norm2(r1)
    r2mag = norm2(r2)

    if (.not. (all([r1mag,r2mag,mu,tof]>zero) .and. all([r1mag,r2mag,mu,tof]<=huge(one)))) then ! (also if NaN)
        write(*,*) 'Error in solve_lambert_gooding: invalid input'
        status_ok = .false.
        return
    end if

    !initialize:
    solution_exists = .false.
    status_ok = .true.

    dr       = r1mag - r2mag
    r1r2     = r1mag*r2mag
    r1hat    = r1/r1mag
    r2hat    = r2/r2mag
    r1xr2    = cross(r1,r2)
    pa       = atan2(norm2(r1xr2),dot_product(r1,r2))   ! angle between the vectors. note: acos is
                                                        ! not accurate near 0 and pi
    sin_half = sin(pa/2.0_wp)
    if (all(r1xr2==0.0_wp)) then    !the vectors are parallel,
                                    ! so the transfer plane is undefined
        write(*,*) 'Warning: pi transfer in solve_lambert_gooding'
        r1xr2 = [0.0_wp,0.0_wp,1.0_wp]    !degenerate conic...choose the x-y plane
    end if
    r1xr2_hat = unit(r1xr2)

    do i=0,multi_revs

        !half of the transfer angle (not including complete revs) and normal vector:
        if (long_way) then ! transfer angle is 2*pi - pa
            cos_half = -cos(pa/2.0_wp)
            rho      = -r1xr2_hat
        else ! transfer angle is pa
            cos_half = cos(pa/2.0_wp)
            rho      = r1xr2_hat
        end if

        etai = cross(rho,r1hat)
        etaf = cross(rho,r2hat)

        !Gooding routine:
        call vlamb(mu,r1mag,r2mag,i,sin_half,cos_half,tof,n,vri,vti,vrf,vtf)

        select case (n)    !number of solutions

        case(1)

            vt1(:,1) = vri(1)*r1hat + vti(1)*etai
            vt2(:,1) = vrf(1)*r2hat + vtf(1)*etaf

        case(2)

            vt1(:,1) = vri(1)*r1hat + vti(1)*etai
            vt2(:,1) = vrf(1)*r2hat + vtf(1)*etaf

            vt1(:,2) = vri(2)*r1hat + vti(2)*etai
            vt2(:,2) = vrf(2)*r2hat + vtf(2)*etaf

        end select

        if (i==0 .and. n==1) then    !there can be only one solution
            all_vt1(:,1) = vt1(:,1)
            all_vt2(:,1) = vt2(:,1)
            solution_exists(1) = .true.
        else
            select case(n)
            case(1)
                all_vt1(:,2*i)         = vt1(:,1)
                all_vt2(:,2*i)         = vt2(:,1)
                solution_exists(2*i)   = .true.
            case(2)
                all_vt1(:,2*i)         = vt1(:,1)
                all_vt2(:,2*i)         = vt2(:,1)
                solution_exists(2*i)   = .true.
                all_vt1(:,2*i+1)       = vt1(:,2)
                all_vt2(:,2*i+1)       = vt2(:,2)
                solution_exists(2*i+1) = .true.
            end select
        end if

    end do

    !return all the solutions:
    n_solutions = count(solution_exists)

    allocate(v1(3,n_solutions))
    allocate(v2(3,n_solutions))

    k=0
    do i=1,size(solution_exists)
        if (solution_exists(i)) then
            k=k+1
            v1(:,k) = all_vt1(:,i)
            v2(:,k) = all_vt2(:,i)
        end if
    end do

    ! make sure all the solutions are valid (no NaN or Infinity):
    status_ok = all(abs(v1)<=huge(one)) .and. all(abs(v2)<=huge(one))

    contains
!*****************************************************************************************

    !*************************************************************************************
        subroutine vlamb(gm,r1,r2,m,sin_half,cos_half,tdelt,n,vri,vti,vrf,vtf)

        !!  Gooding support routine
        !!  Note: this contains the modification from [2]
        !!
        !!  Note: the original routine had the total transfer angle as an input, but
        !!  the number of revs can't be computed from that if it is near a multiple of 2*pi.

        implicit none

        real(wp),intent(in) :: gm
        real(wp),intent(in) :: r1
        real(wp),intent(in) :: r2
        integer,intent(in)  :: m        !! number of complete revs
        real(wp),intent(in) :: sin_half !! sin of half the transfer angle (not including complete revs)
        real(wp),intent(in) :: cos_half !! cos of half the transfer angle (not including complete revs)
        real(wp),intent(in) :: tdelt
        integer,intent(out) :: n
        real(wp),dimension(2),intent(out) :: vri
        real(wp),dimension(2),intent(out) :: vti
        real(wp),dimension(2),intent(out) :: vrf
        real(wp),dimension(2),intent(out) :: vtf

        integer :: i
        real(wp) :: r1r2th,csq,c,s,gms,qsqfm1,q,rho,sig,t,x1,x2,x,unused,&
                    qzminx,qzplx,zplqx,vt2,vr1,vt1,vr2

        !note: dr and r1r2 are computed in the calling routine

        r1r2th = 4.0_wp*r1r2*sin_half**2
        csq    = dr*dr + r1r2th
        c      = sqrt(csq)
        s      = (r1 + r2 + c)/2.0_wp
        gms    = sqrt(gm*s/2.0_wp)
        qsqfm1 = c/s
        q      = sqrt(r1r2)*cos_half/s

        if (c/=0.0_wp) then
            rho = dr/c
            sig = r1r2th/csq
        else
            rho = 0.0_wp
            sig = 1.0_wp
        end if

        t = 4.0_wp*gms*tdelt/s**2

        call xlamb(m,q,qsqfm1,t,n,x1,x2)

        !proceed for single solution, or a pair

        do i=1,n

            if (i==1) then
                x = x1
            else
                x = x2
            end if

            call tlamb(m,q,qsqfm1,x,-1,unused,qzminx,qzplx,zplqx)

            vt2 = gms*zplqx*sqrt(sig)
            vr1 = gms*(qzminx - qzplx*rho)/r1
            vt1 = vt2/r1
            vr2 = -gms*(qzminx + qzplx*rho)/r2
            vt2 = vt2/r2

            vri(i) = vr1
            vti(i) = vt1
            vrf(i) = vr2
            vtf(i) = vt2

        end do

        end subroutine vlamb
    !*************************************************************************************

    !*************************************************************************************
        subroutine tlamb(m,q,qsqfm1,x,n,t,dt,d2t,d3t)

        !!  Gooding support routine

          implicit none

          real(wp),intent(in)  :: q
          real(wp),intent(in)  :: qsqfm1
          real(wp),intent(in)  :: x
          integer,intent(in)   :: n
          real(wp),intent(out) :: t
          real(wp),intent(out) :: dt
          real(wp),intent(out) :: d2t
          real(wp),intent(out) :: d3t

          integer   :: m,i
          real(wp)  :: qsq,xsq,u,y,z,&
                        qx,a,b,aa,bb,g,f,fg1,term,fg1sq,twoi1,&
                        told,qz,qz2,u0i,u1i,u2i,u3i,tq,tqsum,&
                        ttmold,p,tterm,tqterm
          logical   :: lm1, l1, l2, l3

          real(wp), parameter :: sw  = 0.4_wp

          lm1 = n==-1
          l1 = n>=1
          l2 = n>=2
          l3 = n==3
          qsq = q*q
          xsq = x*x
          u = (1.0_wp - x)*(1.0_wp + x)
          if (.not.lm1) then
            !(needed if series, and otherwise useful when z = 0)
            dt = 0.0_wp
            d2t = 0.0_wp
            d3t = 0.0_wp
          end if
          if (lm1 .or. m>0 .or. x<0.0_wp .or. abs(u)>sw) then
            !direct computation (not series)
            y = sqrt(abs(u))
            z = sqrt(qsqfm1 + qsq*xsq)
            qx = q*x
            if (qx<=0.0_wp) then
              a = z - qx
              b = q*z - x
            end if
            if (qx<0.0_wp .and. lm1) then
              aa = qsqfm1/a
              bb = qsqfm1*(qsq*u - xsq)/b
            end if
            if (qx==0.0_wp.and.lm1 .or. qx>0.0_wp) then
              aa = z + qx
              bb = q*z + x
            end if
            if (qx>0.0_wp) then
              a = qsqfm1/aa
              b = qsqfm1*(qsq*u - xsq)/bb
            end if
            if (.not.lm1) then
              if (qx*u>=0.0_wp) then
                g = x*z + q*u
               else
                g = (xsq - qsq*u)/(x*z - q*u)
              end if
              f = a*y
              if (x<=1.0_wp) then
                t = m*pi + atan2(f, g)
               else
                if (f>sw) then
                  t = log(f + g)
                 else
                  fg1 = f/(g + 1.0_wp)
                  term = 2.0_wp*fg1
                  fg1sq = fg1*fg1
                  t = term
                  twoi1 = 1.0_wp
                  do
                      twoi1 = twoi1 + 2.0_wp
                      term = term*fg1sq
                      told = t
                      t = t + term/twoi1
                      if (.not. abs(t-told)>0.0_wp) exit  ! converged (or NaN)
                  end do    !(continue looping for inverse tanh)
                end if
              end if
              t = 2.0_wp*(t/y + b)/u
              if (l1 .and. z/=0.0_wp) then
                qz = q/z
                qz2 = qz*qz
                qz = qz*qz2
                dt = (3.0_wp*x*t - 4.0_wp*(a + qx*qsqfm1)/z)/u
                if (l2) d2t = (3.0_wp*t + 5.0_wp*x*dt + 4.0_wp*qz*qsqfm1)/u
                if (l3) d3t = (8.0_wp*dt + 7.0_wp*x*d2t - 12.0_wp*qz*qz2*x*qsqfm1)/u
              end if
             else
              dt = b
              d2t = bb
              d3t = aa
            end if
           else
            !compute by series
            u0i = 1.0_wp
            if (l1) u1i = 1.0_wp
            if (l2) u2i = 1.0_wp
            if (l3) u3i = 1.0_wp
            term = 4.0_wp
            tq = q*qsqfm1
            i = 0
            if (q<0.5_wp) tqsum = 1.0_wp - q*qsq
            if (q>=0.5_wp) tqsum = (1.0_wp/(1.0_wp + q) + q)*qsqfm1
            ttmold = term/3.0_wp
            t = ttmold*tqsum

            do
                i = i + 1
                p = i
                u0i = u0i*u
                if (l1 .and. i>1) u1i = u1i*u
                if (l2 .and. i>2) u2i = u2i*u
                if (l3 .and. i>3) u3i = u3i*u
                term = term*(p - 0.5_wp)/p
                tq = tq*qsq
                tqsum = tqsum + tq
                told = t
                tterm = term/(2.0_wp*p + 3.0_wp)
                tqterm = tterm*tqsum
                t = t - u0i*((1.5_wp*p + 0.25_wp)*tqterm/(p*p - 0.25_wp)-ttmold*tq)
                ttmold = tterm
                tqterm = tqterm*p
                if (l1) dt = dt + tqterm*u1i
                if (l2) d2t = d2t + tqterm*u2i*(p - 1.0_wp)
                if (l3) d3t = d3t + tqterm*u3i*(p - 1.0_wp)*(p - 2.0_wp)
                if (i>=n .and. .not. abs(t-told)>0.0_wp) exit  ! converged (or NaN)
            end do

            if (l3) d3t = 8.0_wp*x*(1.5_wp*d2t - xsq*d3t)
            if (l2) d2t = 2.0_wp*(2.0_wp*xsq*d2t - dt)
            if (l1) dt = -2.0_wp*x*dt
            t = t/xsq
          end if

        end subroutine tlamb
    !*************************************************************************************

    !*************************************************************************************
        pure function d8rt(x)

        !!  8th root function, used by xlamb

        implicit none

        real(wp) :: d8rt
        real(wp),intent(in) :: x

        d8rt = sqrt(sqrt(sqrt(x)))

        end function d8rt
    !*************************************************************************************

    !*************************************************************************************
        subroutine xlamb(m,q,qsqfm1,tin,n,x,xpl)

        !!  Gooding support routine

        implicit none

        integer,intent(in)   :: m
        real(wp),intent(in)  :: q
        real(wp),intent(in)  :: qsqfm1
        real(wp),intent(in)  :: tin
        integer,intent(out)  :: n
        real(wp),intent(out) :: x
        real(wp),intent(out) :: xpl

        integer  :: i,ij
        real(wp) :: thr2,t0,dt,d2t,d3t,tdiff,w,xm,tmin,&
                    xmold,xtest,tdiffm,d2t2,t,tdiff0

        real(wp),parameter :: tol = 3.0e-7_wp
        real(wp),parameter :: c0  = 1.7_wp
        real(wp),parameter :: c1  = 0.5_wp
        real(wp),parameter :: c2  = 0.03_wp
        real(wp),parameter :: c3  = 0.15_wp
        real(wp),parameter :: c41 = 1.0_wp
        real(wp),parameter :: c42 = 0.24_wp

        thr2 = atan2(qsqfm1, 2.0_wp*q)/pi

        if (m==0) then

            !single-rev starter from t (at x = 0) & bilinear (usually)

            n = 1
            call tlamb(m,q,qsqfm1,0.0_wp,0,t0,dt,d2t,d3t)
            tdiff = tin - t0
            if (tdiff<=0.0_wp) then
                x = t0*tdiff/(-4.0_wp*tin)
                !(-4 is the value of dt, for x = 0)
            else
                x = -tdiff/(tdiff + 4.0_wp)
                w = x + c0*sqrt(2.0_wp*(1.0_wp - thr2))
                if (w<0.0_wp) x = x - sqrt(d8rt(-w))*(x + sqrt(tdiff/(tdiff + 1.5_wp*t0)))
                w = 4.0_wp/(4.0_wp + tdiff)
                x = x*(1.0_wp + x*(c1*w - c2*x*sqrt(w)))
            end if

        else

            !with multirevs, first get t(min) as basis for starter

            xm = 1.0_wp/(1.5_wp*(m + 0.5_wp)*pi)
            if (thr2<0.5_wp) xm = d8rt(2.0_wp*thr2)*xm
            if (thr2>0.5_wp) xm = (2.0_wp - d8rt(2.0_wp - 2.0_wp*thr2))*xm
            !(starter for tmin)

            do i=1,12
                call tlamb(m,q,qsqfm1,xm,3,tmin,dt,d2t,d3t)
                if (d2t==0.0_wp) exit
                xmold = xm
                xm = xm - dt*d2t/(d2t*d2t - dt*d3t/2.0_wp)
                xtest = abs(xmold/xm - 1.0_wp)
                if (xtest<=tol) exit
            end do

            if (i>12) then
                !(break off & exit if tmin not located - should never happen)
                !now proceed from t(min) to full starter
                n = -1
                return
            end if

            tdiffm = tin - tmin
            if (tdiffm<0.0_wp) then

                n = 0
                return
                !(exit if no solution with this m)

            else if (tdiffm==0.0_wp) then

                x = xm
                n = 1
                return
                !(exit if unique solution already from x(tmin))

            else

                n = 3
                if (d2t==0.0_wp) d2t = 6.0_wp*m*pi
                x = sqrt(tdiffm/(d2t/2.0_wp + tdiffm/(1.0_wp - xm)**2))
                w = xm + x
                w = w*4.0_wp/(4.0_wp + tdiffm) + (1.0_wp - w)**2
                x = x*(1.0_wp - (1.0_wp + m + c41*(thr2 - 0.5_wp))/&
                    (1.0_wp + c3*m)*x*(c1*w + c2*x*sqrt(w))) + xm
                d2t2 = d2t/2.0_wp
                if (x>=1.0_wp) then
                    n = 1
                    goto 3
                end if
                !(no finite solution with x > xm)

            end if

        end if

    !(now have a starter, so proceed by halley)

    5    continue

            do i=1,3
                call tlamb(m,q,qsqfm1,x,2,t,dt,d2t,d3t)
                t = tin - t
                if (dt/=0.0_wp) x = x + t*dt/(dt*dt + t*d2t/2.0_wp)
            end do
            if (n/=3) return
            !(exit if only one solution, normally when m = 0)

            n = 2
            xpl = x
            !(second multi-rev starter)
        3   call tlamb(m,q,qsqfm1,0.0_wp,0,t0,dt,d2t,d3t)
            tdiff0 = t0 - tmin
            tdiff = tin - t0
            if (tdiff<=0) then
                x = xm - sqrt(tdiffm/(d2t2 - tdiffm*(d2t2/tdiff0 - 1.0_wp/xm**2)))
            else
                x = -tdiff/(tdiff + 4.0_wp)
                ij = 200
                w = x + c0*sqrt(2.0_wp*(1.0_wp - thr2))
                if (w<0.0_wp) x = x - sqrt(d8rt(-w))*(x + sqrt(tdiff/(tdiff+1.5_wp*t0)))
                w = 4.0_wp/(4.0_wp + tdiff)
                x = x*(1.0_wp + (1.0_wp + m + c42*(thr2 - 0.5_wp))/&
                    (1.0_wp + c3*m)*x*(c1*w - c2*x*sqrt(w)))
                if (x<=-1.0_wp) then
                    n = n - 1
                    !(no finite solution with x < xm)
                    if (n==1) x = xpl
                end if
            end if

        goto 5

        end subroutine xlamb
    !*************************************************************************************

    end subroutine solve_lambert_gooding
!*****************************************************************************************

!*****************************************************************************************
!>
!  Solve Lambert's problem using the Arora/Russell method.
!
!### Reference
! * Arora and Russell, "A fast and robust multiple revolution lambert algorithm
!   using a cosine transformation", AAS Hilton Head 2013, AAS 13-728.
!   [see also the journal article]
! * `Lambert_AroraRussell.cpp` from [EMTG](https://sourceforge.net/projects/emtg/).

    subroutine solve_lambert_arorarussell(r1,r2,tofin,mu,lu,nrev,long_way,&
                                            shortperiod,tolerance,&
                                            max_iterations,v1,v2)

    implicit none

    real(wp),dimension(3),intent(in)  :: r1
    real(wp),dimension(3),intent(in)  :: r2
    real(wp),intent(in)               :: tofin
    real(wp),intent(in)               :: mu
    real(wp),intent(in)               :: lu  !! scale factor in km
    integer,intent(in)                :: nrev
    logical,intent(in)                :: long_way
    logical,intent(in)                :: shortperiod
    real(wp),intent(in)               :: tolerance
    integer,intent(in)                :: max_iterations
    real(wp),dimension(3),intent(out) :: v1
    real(wp),dimension(3),intent(out) :: v2

    !integer,parameter  :: max_iterations_bisection = 50         ! original
    !real(wp),parameter :: bisection_error_tolerance = 1e-8_wp
    integer,parameter  :: max_iterations_bisection = 100         !! modified from original - better match for izzo and gooding
    real(wp),parameter :: bisection_error_tolerance = 1e-14_wp   !! modified from original - better match for izzo and gooding
    real(wp),parameter :: sq2 = sqrt(two)

    logical,parameter :: use_zeroin = .false.   !! jw test

    ! precomputed values for for dele_bi0 for first 20 revs
    ! (deltae_b point where tau crosses zero from arora eqn 55)
    real(wp),dimension(0:19),parameter :: dele_bi0 = [ &
        2.848574_wp, 2.969742_wp, 3.019580_wp, 3.046927_wp,&
        3.064234_wp, 3.076182_wp, 3.084929_wp, 3.091610_wp,&
        3.096880_wp, 3.101145_wp, 3.104666_wp, 3.107623_wp,&
        3.110142_wp, 3.112312_wp, 3.114203_wp, 3.115864_wp,&
        3.117335_wp, 3.118646_wp, 3.119824_wp, 3.120886_wp ]

    real(wp) :: cos_transfer_angle,error
    real(wp) :: k,k_n,k_m,deltak,r1mag,r2mag,tu,r1mag_n,r2mag_n,tof,mu_n
    real(wp) :: theta,s,eps,d,tau,r_buff,t_parabolic,m_k,w_k
    real(wp) :: k_i, z, alpha, f_0, f_1, f_i, f_star
    real(wp) :: tof20,tof100,m_i,w_ki,x_star,w,t0,t1,sgn_tau
    real(wp) :: var2,var1,dele_biguess,var3,sgn_var3,k_biguess
    real(wp) :: m_kbiguess,w_kbiguess,t_biguess,k_bi,t_bi,m_bi,w_bi
    real(wp) :: w_km1,w_kmp5,w_k0,w_kp5,w_k1,tof_km1,tof_kmp5,tof_k0,tof_kp5,tof_k1
    real(wp) :: m_ki,tof_ki,w_km1p41,w_km1p38,w_k1dsq2
    real(wp) :: tof_km1p41,tof_km1p38,tof_k1dsq2
    real(wp) :: c_1,c_2,c_3,c_4,f_n,gamma_1,gamma_2,gamma_3
    real(wp) :: k_initialguess,m
    real(wp) :: dw, ddw
    real(wp) :: v,vv,v3,v4,v5,v6,v7
    real(wp) :: tofc,c,sqrtctau,dtofc,ddtofc
    real(wp) :: low_k,high_k,middle_k,tof_low_k,tof_high_k,tof_middle_k,l_low_k,l_high_k
    real(wp) :: l_middle_k
    real(wp) :: f,g,gdot
    real(wp) :: lu3,luptu
    real(wp) :: r1mag_n_plus_r2mag_n,r1mag_n_times_r2mag_n,omkt
    integer :: sgn_l_middle_k,sgn_l_low_k
    integer :: iterations,iterations_bisection,iflag
    real(wp),dimension(3) :: r1_n,r2_n,v1_n,v2_n

    lu3     = lu*lu*lu
    k       = -one                  ! iteration variable, initialized to -1. it gets overwritten soon but this prevents an annoying compiler warning.
    k_n     = -sq2                  ! lower bound for iteration variable k (will be overwritten based on transfer type)
    k_m     = huge(one)             ! upper bound for iteration variable k (will be overwritten based on transfer type)
    deltak  = huge(one)             ! error in current solution for k
    r1mag   = norm2(r1)             ! magnitude of initial position
    r2mag   = norm2(r2)             ! magnitude of initial position
    tu      = sqrt((one / mu)*lu3)  ! time unit set so that mu = 1
    luptu   = lu / tu

    ! normalize r1, r2, and mu
    r1_n    = r1 / lu
    r2_n    = r2 / lu
    r1mag_n = r1mag / lu
    r2mag_n = r2mag / lu
    tof     = tofin / tu
    mu_n    = mu*(tu*tu) / lu3

    r1mag_n_plus_r2mag_n  = r1mag_n + r2mag_n
    r1mag_n_times_r2mag_n = r1mag_n * r2mag_n

    ! define transfer angle based on long_way flag
    cos_transfer_angle = dot_product(r1_n, r2_n) / r1mag_n_times_r2mag_n !cosine of the transfer angle
    theta = safe_acos(cos_transfer_angle) !transfer angle
    if (long_way) then  !long_way == 1
        theta = twopi - theta
    else
        theta = theta
    end if

    ! calculate s and tau
    s = sqrt(r1mag_n_plus_r2mag_n**3 / mu_n) !semi-perimeter
    iterations = 0 !iterations counter
    eps = 2.0e-2_wp !to prevent singularity at k = sqrt(2)

    !d = theta <= pi ? one : -one
    if (theta<=pi) then
        d = one
    else
        d = -one
    end if

    tau = d * sqrt(r1mag_n_times_r2mag_n*(one + cos_transfer_angle)) / &
                   r1mag_n_plus_r2mag_n !lambert geometry parameter
    r_buff = 0.2_wp  !user-defined parameter to determine when to skip k_bi root solve

    !step 1: generate appropriate initial guess
    !declare some variables that will be used in the initial guess

    !step 1.1 compare the desired time of flight to the parabolic time of flight
    t_parabolic = s * sqrt(one - sq2*tau) * (tau + sq2) / three

    if (tof <= t_parabolic) then !a hyperbolic trajectory is desired

        if (d <= zero) then ! these are only used for the long way (where tau<=0)
            tof20  = s * sqrt(one - 20.0_wp * tau)  * (tau + 0.04940968903_wp * (one - 20.0_wp * tau))
            tof100 = s * sqrt(one - 100.0_wp * tau) * (tau + 0.00999209404_wp * (one - 100.0_wp * tau))
        end if
        if (d > zero) then
            k_n    = sq2
            k_m    = one / tau
            k_i    = (k_n + k_m) / two
            z      = one / sq2
            alpha  = 0.5_wp
            f_0    = t_parabolic
            f_1    = zero
            m_i    = two - k_i * k_i
            w_ki   = compute_w(k_i, m_i, nrev)
            f_i    = s * sqrt(one - k_i*tau) * (tau + (one - k_i*tau) * w_ki)
            f_star = tof
            x_star = pow((z * (f_0 - f_star)*(f_1 - f_i)) / &
                     ((f_i - f_star)*(f_1 - f_0)*z + (f_0 - f_i)*(f_1 - f_star)), &
                     one / alpha)
            k = k_n + (k_m - k_n) * x_star
        else if (tof > tof20) then !arora's "h1" region
            k_n    = sq2
            k_m    = 20.0_wp
            k_i    = (two * k_n + k_m) / three
            z      = one / three
            alpha  = one
            f_0    = t_parabolic
            f_1    = tof20
            m_i    = two - k_i * k_i
            w      = compute_w(k_i, m_i, nrev)
            f_i    = s * sqrt(one - k_i*tau) * (tau + (one - k_i*tau) * w)
            f_star = tof
            x_star = pow((z * (f_0 - f_star)*(f_1 - f_i)) / &
                     ((f_i - f_star)*(f_1 - f_0)*z + (f_0 - f_i)*(f_1 - f_star)), &
                     one / alpha)
            k = k_n + (k_m - k_n) * x_star
        else !arora's "h2" region
            k_n = 20.0_wp
            k_m = huge(1.0_wp)
            t0  = tof20
            t1  = tof100
            k = ((t1*(t0 - tof)*10.0_wp - &
                  t0*sqrt(20.0_wp)*(t1 - tof)) / (tof*(t0 - t1))) * &
                  ((t1*(t0 - tof)*10.0_wp - &
                  t0*sqrt(20.0_wp)*(t1 - tof)) / (tof*(t0 - t1)))
        end if

    else if (nrev >= 1) then !a multi-revolution elliptical orbit is desired

        m_k = two - k*k
        w_k = compute_w(k, m_k, nrev)
        error = tof - compute_tof(k, s, tau, w_k)

        ! calculate estimate for k_bi (k_biguess)
        !sgn_tau = tau >= 0 ? one : -one
        sgn_tau = sign(one,tau)

        var2 = dele_bi0(nrev - 1) ! dummy variable 2
        var1 = eight*abs(tau) / (var2*(sq2 - two*abs(tau))) ! dummy variable 1
        dele_biguess = var2*(one - sgn_tau) + var2*sgn_tau*pow((one / (one + var1)), 0.25_wp)
        var3 = pi - dele_biguess
        !sgn_var3 = var3 >= 0 ? one : -one
        sgn_var3 = sign(one,var3)

        k_biguess = sgn_var3*sqrt(cos(dele_biguess) + one)

        ! calculate t_biguess
        m_kbiguess = two - k_biguess*k_biguess ! m based on k_biguess
        w_kbiguess = compute_w(k_biguess, m_kbiguess, nrev)
        t_biguess  = s*sqrt(one - k_biguess*tau)*(tau + (one - k_biguess*tau)*w_kbiguess)

        ! root solve to find k_bi and t_bi
        if ( (abs(tof - t_biguess) > (r_buff*tof)) .and. (tof > t_biguess)) then
            !do not need to root solve
            k_bi = k_biguess
            t_bi = t_biguess
        else ! find k_bi using newton raphson
            k_bi = compute_kb(k_biguess, tau, s, nrev, &
                              tolerance, max_iterations, sq2, eps)  ! solve via newton raphson
            m_bi = two - k_bi*k_bi
            w_bi = compute_w(k_bi, m_bi, nrev)
            t_bi = s*sqrt(one - k_bi*tau)*(tau + (one - k_bi*tau)*w_bi)
        end if

        if (tof < t_bi) then
            !return - no solution for this nrev
            write(*,*) 'no solution for this nrev'
            return
        end if

        w_km1    = 5.71238898_wp + two * pi*nrev
        w_kmp5   = 1.95494660_wp + 2.71408094_wp*nrev
        w_k0     = sq2 / four*(pi + two * pi*nrev)
        w_kp5    = 0.75913433_wp + 2.71408094_wp*nrev
        w_k1     = 0.57079632_wp + two * pi*nrev
        tof_km1  = compute_tof(-one,    s, tau, w_km1)   ! (k,s,tau,w)
        tof_kmp5 = compute_tof(-0.5_wp, s, tau, w_kmp5)  ! (k,s,tau,w)
        tof_k0   = compute_tof(zero,    s, tau, w_k0)    ! (k,s,tau,w)
        tof_kp5  = compute_tof(0.5_wp,  s, tau, w_kp5)   ! (k,s,tau,w)
        tof_k1   = compute_tof(one,     s, tau, w_k1)    ! (k,s,tau,w)

        ! generate initial guess for k (k_star) for long period and short
        ! period solutions for a given nrev
        if (k_bi >= zero) then

            if (.not. shortperiod) then ! long period solution

                if ((tof >= tof_k1) .and. (k_bi >= one)) then ! use first row of table 5

                    ! compute intial guess for k
                    k_n    = k_bi
                    k_m    = sq2
                    k_i    = (k_bi + sq2)*0.5_wp
                    z      = 0.25_wp
                    alpha  = two
                    f_0    = one / t_bi
                    f_1    = zero
                    m_ki   = two - k_i*k_i
                    w_ki   = compute_w(k_i, m_ki, nrev)
                    tof_ki = compute_tof(k_i, s, tau, w_ki)
                    f_i    = one / tof_ki
                    f_star = one / tof
                    x_star = pow((z * (f_0 - f_star)*(f_1 - f_i)) / &
                                ((f_i - f_star)*(f_1 - f_0)*z + (f_0 - f_i)*(f_1 - f_star)), &
                                one / alpha)
                    k = k_n + (k_m - k_n) * x_star

                else if ((tof >= tof_k1) .and. (k_bi <= one)) then ! use second row of table 5

                    ! compute intial guess for k
                    k_n    = one
                    k_m    = sq2
                    k_i    = (one + two*sq2) / three
                    z      = 4.0_wp / 9.0_wp
                    alpha  = two
                    f_0    = one / tof_k1
                    f_1    = zero
                    m_ki   = two - k_i*k_i
                    w_ki   = compute_w(k_i, m_ki, nrev)
                    tof_ki = compute_tof(k_i, s, tau, w_ki)
                    f_i    = one / tof_ki
                    f_star = one / tof
                    x_star = pow((z * (f_0 - f_star)*(f_1 - f_i)) / &
                                ((f_i - f_star)*(f_1 - f_0)*z + (f_0 - f_i)*(f_1 - f_star)), &
                                one / alpha)
                    k = k_n + (k_m - k_n) * x_star

                else !((tof < tof_k1) .and. (k_bi <= one)) ! use third row of table 5

                    ! compute intial guess for k
                    k_n    = k_bi
                    k_m    = one
                    k_i    = (one + k_bi)*0.5_wp
                    z      = 0.25_wp
                    alpha  = two
                    f_0    = t_bi
                    f_1    = tof_k1
                    m_ki   = two - k_i*k_i
                    w_ki   = compute_w(k_i, m_ki, nrev)
                    tof_ki = compute_tof(k_i, s, tau, w_ki)
                    f_i    = tof_ki
                    f_star = tof
                    x_star = pow((z * (f_0 - f_star)*(f_1 - f_i)) / &
                                ((f_i - f_star)*(f_1 - f_0)*z + &
                                (f_0 - f_i)*(f_1 - f_star)), &
                                one / alpha)
                    k = k_n + (k_m - k_n) * x_star

                end if

            else ! long period solution

                if (tof < tof_k0) then ! use fourth row of table 5

                    ! compute intial guess for k
                    k_n    = zero
                    k_m    = k_bi
                    k_i    = k_bi*0.5_wp
                    z      = 0.5_wp ** ( 6.0_wp / 5.0_wp)
                    alpha  = 6.0_wp / 5.0_wp
                    f_0    = tof_k0
                    f_1    = t_bi
                    m_ki   = two - k_i*k_i
                    w_ki   = compute_w(k_i, m_ki, nrev)
                    tof_ki = compute_tof(k_i, s, tau, w_ki)
                    f_i    = tof_ki
                    f_star = tof
                    x_star = pow((z * (f_0 - f_star)*(f_1 - f_i)) / &
                                ((f_i - f_star)*(f_1 - f_0)*z + (f_0 - f_i)*(f_1 - f_star)), &
                                one / alpha)
                    k = k_n + (k_m - k_n) * x_star

                else if ((tof > tof_k0) .and. (tof < tof_km1)) then ! use fifth row of table 5

                    ! compute intial guess for k
                    k_n    = -one
                    k_m    = zero
                    k_i    = -0.5_wp
                    z      = 0.5_wp
                    alpha  = one
                    f_0    = tof_km1
                    f_1    = tof_k0
                    f_i    = tof_kmp5
                    f_star = tof
                    x_star = pow((z * (f_0 - f_star)*(f_1 - f_i)) / &
                                ((f_i - f_star)*(f_1 - f_0)*z + (f_0 - f_i)*(f_1 - f_star)), &
                                one / alpha)
                    k = k_n + (k_m - k_n) * x_star

                else !(tof > tof_km1) ! use sixth row of table 5

                    ! compute intial guess for k
                    k_n    = -one
                    k_m    = -one*sq2
                    k_i    = (-one - two * sq2) / three
                    z      = 4.0_wp / 9.0_wp
                    alpha  = two
                    f_0    = one / tof_km1
                    f_1    = zero
                    m_ki   = two - k_i*k_i
                    w_ki   = compute_w(k_i, m_ki, nrev)
                    tof_ki = compute_tof(k_i, s, tau, w_ki)
                    f_i    = one / tof_ki
                    f_star = one / tof
                    x_star = pow((z * (f_0 - f_star)*(f_1 - f_i)) / &
                            ((f_i - f_star)*(f_1 - f_0)*z + (f_0 - f_i)*(f_1 - f_star)), &
                            one / alpha)
                    k = k_n + (k_m - k_n) * x_star

                end if

            end if

        else ! k_bi < 0

            if (shortperiod) then ! short period solution

                if ((tof >= tof_km1) .and. (k_bi <= -one)) then ! use first row of table 6

                    ! compute intial guess for k
                    k_n    = k_bi
                    k_m    = -one*sq2
                    k_i    = (k_bi - sq2)*0.5_wp
                    z      = 0.25_wp
                    alpha  = two
                    f_0    = one / t_bi
                    f_1    = zero
                    m_ki   = two - k_i*k_i
                    w_ki   = compute_w(k_i, m_ki, nrev)
                    tof_ki = compute_tof(k_i, s, tau, w_ki)
                    f_i    = one / tof_ki
                    f_star = one / tof
                    x_star = pow((z * (f_0 - f_star)*(f_1 - f_i)) / &
                            ((f_i - f_star)*(f_1 - f_0)*z + (f_0 - f_i)*(f_1 - f_star)), &
                            one / alpha)
                    k = k_n + (k_m - k_n) * x_star

                else if ((tof >= tof_km1) .and. (k_bi >= -one)) then ! use second row of table 6

                    ! compute intial guess for k
                    k_n    = -one
                    k_m    = -sq2
                    k_i    = (-one - two*sq2) / three
                    z      = 4.0_wp / 9.0_wp
                    alpha  = two
                    f_0    = one / tof_km1
                    f_1    = zero
                    m_ki   = two - k_i*k_i
                    w_ki   = compute_w(k_i, m_ki, nrev)
                    tof_ki = compute_tof(k_i, s, tau, w_ki)
                    f_i    = one / tof_ki
                    f_star = one / tof
                    x_star = pow((z * (f_0 - f_star)*(f_1 - f_i)) / &
                            ((f_i - f_star)*(f_1 - f_0)*z + (f_0 - f_i)*(f_1 - f_star)), &
                            one / alpha)
                    k = k_n + (k_m - k_n) * x_star

                else ! ((tof <= tof_km1) .and. (k_bi >= -one)) ! use third row of table 6

                    ! compute intial guess for k
                    k_n    = k_bi
                    k_m    = -one
                    k_i    = (-one + k_bi)*0.5_wp
                    z      = 0.25_wp
                    alpha  = two
                    f_0    = t_bi
                    f_1    = tof_km1
                    m_ki   = two - k_i*k_i
                    w_ki   = compute_w(k_i, m_ki, nrev)
                    tof_ki = compute_tof(k_i, s, tau, w_ki)
                    f_i    = tof_ki
                    f_star = tof
                    x_star = pow((z * (f_0 - f_star)*(f_1 - f_i)) / &
                            ((f_i - f_star)*(f_1 - f_0)*z + (f_0 - f_i)*(f_1 - f_star)), &
                            one / alpha)
                    k = k_n + (k_m - k_n) * x_star

                end if

            else ! long period solution

                if (tof <= tof_k0) then ! use fourth row of table 6

                    ! compute intial guess for k
                    k_n    = k_bi
                    k_m    = zero
                    k_i    = k_bi*0.5_wp
                    z      = 0.25_wp
                    alpha  = two
                    f_0    = t_bi
                    f_1    = tof_k0
                    m_ki   = two - k_i*k_i
                    w_ki   = compute_w(k_i, m_ki, nrev)
                    tof_ki = compute_tof(k_i, s, tau, w_ki)
                    f_i    = tof_ki
                    f_star = tof
                    x_star = pow((z * (f_0 - f_star)*(f_1 - f_i)) / &
                            ((f_i - f_star)*(f_1 - f_0)*z + (f_0 - f_i)*(f_1 - f_star)), &
                            one / alpha)
                    k = k_n + (k_m - k_n) * x_star

                else if ((tof > tof_k0) .and. (tof < tof_k1)) then ! use fifth row of table 6

                    ! compute intial guess for k
                    k_n    = zero
                    k_m    = one
                    k_i    = 0.5_wp
                    z      = 0.5_wp ** (6.0_wp / 5.0_wp)
                    alpha  = 6.0_wp / 5.0_wp
                    f_0    = tof_k0
                    f_1    = tof_k1
                    f_i    = tof_kp5
                    f_star = tof
                    x_star = pow((z * (f_0 - f_star)*(f_1 - f_i)) / &
                            ((f_i - f_star)*(f_1 - f_0)*z + (f_0 - f_i)*(f_1 - f_star)), &
                            one / alpha)
                    k = k_n + (k_m - k_n) * x_star

                else !(tof > tof_k1) ! use sixth row of table 6

                    ! compute intial guess for k
                    k_n    = one
                    k_m    = sq2
                    k_i    = (one + two*sq2) / three
                    z      = 4.0_wp / 9.0_wp
                    alpha  = two
                    f_0    = one / tof_k1
                    f_1    = zero
                    m_ki   = two - k_i*k_i
                    w_ki   = compute_w(k_i, m_ki, nrev)
                    tof_ki = compute_tof(k_i, s, tau, w_ki)
                    f_i    = one / tof_ki
                    f_star = one / tof
                    x_star = pow((z * (f_0 - f_star)*(f_1 - f_i)) / &
                            ((f_i - f_star)*(f_1 - f_0)*z + (f_0 - f_i)*(f_1 - f_star)), &
                            one / alpha)
                    k = k_n + (k_m - k_n) * x_star

                end if

            end if

        end if

    else if (nrev < 1) then ! a single-revolution elliptical orbit is desired

        !determine elliptical region by comparing actual tof (i.e., tstar) with tof(k) function value
        w_km1      = 5.712388981_wp    ! w calculated at k=-1
        w_km1p41   = 4839.684497246_wp ! w calculated at k=-1.41
        w_km1p38   = 212.087279879_wp  ! w calculated at k=-1.38
        w_kmp5     = 1.954946607_wp    ! w calculated at k=-0.5
        w_k1dsq2   = 0.6686397730_wp   ! w calculate at k=a/sqrt(2)
        tof_km1p41 = s*sqrt(one + 1.41_wp*tau)*(tau + (one + 1.41_wp*tau)*w_km1p41)
        tof_km1p38 = s*sqrt(one + 1.38_wp*tau)*(tau + (one + 1.38_wp*tau)*w_km1p38)
        tof_km1    = s*sqrt(one + tau)*(tau + (one + tau)*w_km1)
        tof_k0     = s*(sq2 / 4.0_wp * pi + tau)
        tof_k1dsq2 = s*sqrt(one - one / sq2*tau)*(tau + (one - one / sq2*tau)*w_k1dsq2)
        tof_kmp5   = s*sqrt(one + 0.5_wp*tau)*(tau + (one + 0.5_wp*tau)*w_kmp5)

        if (tof >= tof_km1p38) then ! use region e4 for guess

            k_n     = -1.38_wp
            k_m     = -sq2
            k_i     = -1.41_wp
            c_1     = 49267.0_wp / 27059.0_wp
            c_2     = 67286.0_wp / 17897.0_wp
            c_3     = 2813.0_wp / 287443.0_wp
            c_4     = 4439.0_wp / 3156.0_wp
            alpha   = 243.0_wp
            f_n     = 1.0_wp / tof_km1p38
            f_i     = 1.0_wp / tof_km1p41
            f_star  = 1.0_wp / tof
            gamma_1 = f_i*(f_star - f_n)
            gamma_2 = f_star*(f_n - f_i)
            gamma_3 = f_n*(f_star - f_i)
            k = -c_4*pow(((gamma_1*c_1 - c_3*gamma_3)*c_2 + c_3*c_1*gamma_2) / &
                (gamma_3*c_1 - gamma_1*c_3 - gamma_2*c_2), (one / alpha))

        else if ((tof_km1p38 >= tof) .and. (tof >= tof_km1)) then ! use region e3 for guess

            k_n     = -one
            k_m     = -one*sq2
            k_i     = -1.38_wp
            c_1     = 540649.0_wp / 3125.0_wp
            c_2     = 256.0_wp
            c_3     = one
            c_4     = one
            alpha   = 16.0_wp
            f_n     = 1.0_wp / tof_km1
            f_i     = 1.0_wp / tof_km1p38
            f_star  = 1.0_wp / tof
            gamma_1 = f_i*(f_star - f_n)
            gamma_2 = f_star*(f_n - f_i)
            gamma_3 = f_n*(f_star - f_i)
            k = -c_4*pow(((gamma_1*c_1 - c_3*gamma_3)*c_2 + c_3*c_1*gamma_2) / &
                (gamma_3*c_1 - gamma_1*c_3 - gamma_2*c_2), &
                (one / alpha))

        else if ((tof_km1 >= tof) .and. (tof >= tof_k0)) then ! use region e2 for guess

            k_n    = zero
            k_m    = -one
            k_i    = -0.5_wp
            z      = 0.5_wp
            alpha  = one
            f_0    = tof_k0
            f_1    = tof_km1
            f_i    = tof_kmp5
            f_star = tof
            x_star = (z * (f_0 - f_star)*(f_1 - f_i)) / &
                    ((f_i - f_star)*(f_1 - f_0)*z + &
                    (f_0 - f_i)*(f_1 - f_star))
            k = k_n + (k_m - k_n) * x_star

        else ! use region e1 for guess

            k_n    = zero
            k_m    = sq2
            k_i    = 1.0_wp / sq2
            z      = 0.5_wp
            alpha  = one
            f_0    = tof_k0
            f_1    = t_parabolic
            f_i    = tof_k1dsq2
            f_star = tof
            x_star = (z * (f_0 - f_star)*(f_1 - f_i)) / &
                    ((f_i - f_star)*(f_1 - f_0)*z + &
                    (f_0 - f_i)*(f_1 - f_star))
            k = k_n + (k_m - k_n) * x_star

        end if

    end if

    !step 2: iterate to find k
    k_initialguess = k
    do while (abs(deltak) > tolerance .and. iterations < max_iterations)

        !step 2.1 increment the iterations counter
        iterations = iterations + 1

        !step 2.2 compute w, dw, ddw
        m = two - k*k
        !double sgnk = k >= 0 ? one : -one  ! JW : unnecessary
        w = compute_w(k, m, nrev)

        !dw and ddw
        if ((k < sq2 - eps) .or. (k > sq2 + eps)) then
            dw = (-two + three * w * k) / m
            ddw = (five * dw * k + three * w) / m
        else
            v = k - sq2
            vv = v*v
            v3 = v*vv
            v4 = v3*v
            v5 = v4*v
            v6 = v5*v
            v7 = v6*v
            dw = -one / five &
                + sq2 * v * (four / 35.0_wp) - vv * (6.0_wp / 63.0_wp) &
                + sq2 * v3 * (eight / 231.0_wp) - v4 * (10.0_wp / 429.0_wp) &
                + sq2 * v5 * (48.0_wp / 6435.0_wp) - v6 * (56.0_wp / 12155.0_wp) &
                + sq2 * v7 * (64.0_wp / 46189.0_wp)
            ddw = sq2 * (four / 35.0_wp) - v * (12.0_wp / 63.0_wp) &
                + sq2 * vv * (24.0_wp / 231.0_wp) - v3 * (40.0_wp / 429.0_wp) &
                + sq2 * v4 * (240.0_wp / 6435.0_wp) - v5 * (336.0_wp / 12155.0_wp) &
                + sq2 * v6 * (448.0_wp / 46189.0_wp)
        end if

        omkt = one - k*tau

        !step 2.3 compute tofc, dtofc, ddtofc
        tofc = s * sqrt(omkt) * (tau + (omkt) * w)
        if (abs(tof - tofc) < tolerance) exit

        c = (one - k * tau) / tau
        sqrtctau = sqrt(omkt)
        dtofc = -tofc / (two * c) + s * tau * sqrtctau * (dw * c - w)
        ddtofc = -tofc / (four * c*c) + s * tau * sqrtctau * (w / c + c*ddw - three*dw)

        !step 2.4 compute deltak
        deltak = -(tofc - tof) / (dtofc - (tofc - tof) * ddtofc / (two * dtofc))

        !step 2.5 update k from deltak
        k = k + deltak

        ! step 2.6 bound k
        ! ensure k is not less than -sqrt(2)
        if (k < -sq2) k = -sq2 + 1e-12_wp

        ! ensure k doesn't bleed into to elliptic area when hyperbolic
        if ((tof < t_parabolic) .and. (k < sq2)) k = sq2 + 1e-12_wp

        ! ensure k doesn't bleed into to hyperbolic area when elliptic
        if ((tof > t_parabolic) .and. (k > sq2)) k = sq2 - 1e-12_wp

        ! ensure tof doesn't become indeterminate when d=1
        if ((tof < t_parabolic) .and. (d > zero) .and. &
           ((one - tau*k) < zero)) k = one / tau - 1e-5_wp

    end do

    m_k = two - k*k
    w_k = compute_w(k, m_k, nrev)
    error = tof - compute_tof(k, s, tau, w_k)

    ! step 3: if error is too large from halley's method, try bisection method
    if (abs(error) > 1.0e-4_wp) then

        iterations_bisection = 0

        ! set initial low and high bounds for bisection method based on k_n and k_m
        low_k = k_n + 1.0e-14_wp
        high_k = k_m - 1.0e-14_wp

        ! calculate initial low value of tof(k) and l(k)
        m = two - low_k*low_k
        w = compute_w(low_k, m, nrev)
        tof_low_k = s * sqrt(one - low_k*tau) * (tau + (one - low_k*tau) * w)
        l_low_k = tof_low_k - tof

        ! calculate initial high value of tof(k) and l(k)
        m = two - high_k*high_k
        w = compute_w(high_k, m, nrev)
        tof_high_k = s * sqrt(one - high_k*tau) * (tau + (one - high_k*tau) * w)
        l_high_k = tof_high_k - tof

        if (use_zeroin) then !!!!!!!! test: use ZEROIN for the rootfinder rather than bisection

            call zeroin(l_func,low_k,high_k,l_low_k,l_high_k,&
                        bisection_error_tolerance,k,l_middle_k,iflag)
            error = abs(l_middle_k)

        else !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! ORIGINAL bisection

            ! iterate using bisection method until within tolerance or maximum number iterations
            do while (iterations_bisection < max_iterations_bisection)
                middle_k = (low_k + high_k)/two
                m = two - middle_k*middle_k
                w = compute_w(middle_k, m, nrev)
                tof_middle_k = s * sqrt(one - middle_k*tau) * (tau + (one - middle_k*tau) * w)
                l_middle_k = tof_middle_k - tof  !! function for root solve: l(k) = tof(k) - t*

                if (abs(l_middle_k) < bisection_error_tolerance) exit

                !sgn_l_middle_k = l_middle_k >= 0 ? 1 : -1
                !sgn_l_low_k = l_low_k >= 0 ? 1 : -1
                sgn_l_middle_k = sign(one,l_middle_k)
                sgn_l_low_k    = sign(one,l_low_k)
                if (sgn_l_middle_k == sgn_l_low_k) then
                    low_k = middle_k
                    tof_low_k = tof_middle_k
                    l_low_k = l_middle_k
                else
                    high_k = middle_k
                    tof_high_k = tof_middle_k
                    l_high_k = l_middle_k
                end if
                iterations_bisection = iterations_bisection + 1
            end do

            k = middle_k
            error = abs(l_middle_k)
            iterations = iterations + iterations_bisection

        end if

    end if ! end bisection method error catch

    ! step 3: calculate f & g (typos in arora-russell 2013 aas paper, fixed in journal paper)
    omkt = one - k*tau
    f    = one - omkt*r1mag_n_plus_r2mag_n/r1mag_n
    g    = s*tau*sqrt(omkt*mu_n)
    gdot = one - omkt*r1mag_n_plus_r2mag_n/r2mag_n

    ! step 4: calculate v1 and v2
    v1_n = (r2_n - f * r1_n ) / g
    v2_n = (gdot*r2_n - r1_n) / g

    !step 5: transform to input length and time units (final output)
    v1 = v1_n * luptu
    v2 = v2_n * luptu

    contains

    !***************************************************************************
        function l_func(k) result(lk)

        !! function for root solve: `l(k) = tof(k) - t*`
        !! interface to the [[zeroin]] input function

        implicit none

        real(wp),intent(in)  :: k
        real(wp)             :: lk

        real(wp) :: tof_k,omkt

        omkt = one - k*tau

        m     = two - k*k
        w     = compute_w(k, m, nrev)
        tof_k = s * sqrt(omkt) * (tau + omkt * w)
        lk    = tof_k - tof

        end function l_func
    !***************************************************************************

    !***************************************************************************
        pure elemental real(wp) function acoshar(b)

            !! fast computation of acosh

            implicit none

            real(wp),intent(in) :: b

            acoshar = log(b + sqrt(b*b - one))

        end function acoshar
    !***************************************************************************

    !***************************************************************************
        pure function compute_kb(k_bguess,tau,s,nrev,tolerance,max_iterations,sq2,eps) result(k)

            !! newton's method to find k_bi given tau, s, nrev, and initial guess for k_bi

            implicit none

            real(wp),intent(in) :: k_bguess
            real(wp),intent(in) :: tau
            real(wp),intent(in) :: s
            integer,intent(in)  :: nrev
            real(wp),intent(in) :: tolerance
            integer,intent(in)  :: max_iterations  !note: was double in original (typo?)
            real(wp),intent(in) :: sq2
            real(wp),intent(in) :: eps
            real(wp)            :: k

            integer :: iterations
            real(wp) :: deltak,m,w,dw,ddw,tofc,c,sqrtctau,dtofc,ddtofc,omkt !,sgnk

            ! initialize
            iterations = 0
            deltak = 1.0e+10_wp
            k = k_bguess

            ! perform iteration loop
            do while (iterations < max_iterations)

                !step 1.1 increment the iterations counter
                iterations = iterations + 1

                ! step 1.2 bound k
                ! ensure k is not less than -sqrt(2)
                if (k < -sq2) k = -sq2 + 0.00001_wp
                if (k > sq2)  k = sq2 - 0.00001_wp

                !step 1.3 compute w, dw, ddw
                m = two - k*k
                !sgnk = k >= 0 ? one : -one  ! JW : unnecessary

                w   = compute_w(k, m, nrev)
                dw  = (-two + three * w * k) / m
                ddw = (five * dw * k + three * w) / m

                !step 2.3 compute tofc, dtofc, ddtofc
                omkt = one - k*tau
                tofc = s * sqrt(omkt) * (tau + omkt * w)
                c = (one - k * tau) / tau
                sqrtctau = sqrt(omkt)
                dtofc = -tofc / (two * c) + s * tau * sqrtctau * (dw * c - w)

                ! check for convergence
                if (abs(dtofc) < tolerance) exit

                ddtofc = -tofc / (four * c*c) + s * tau * sqrtctau * (w / c + c*ddw - three*dw)

                !step 2.4 compute deltak
                deltak = -one*dtofc / ddtofc

                !step 2.5 update k from deltak
                k = k + deltak

            end do

        end function compute_kb
    !***************************************************************************

    !***************************************************************************
        pure function compute_tof(k,s,tau,w) result(tofc)

            !! calculate tof function for a given k, tau,

            implicit none

            real(wp),intent(in) :: k
            real(wp),intent(in) :: s
            real(wp),intent(in) :: tau
            real(wp),intent(in) :: w
            real(wp)            :: tofc

            real(wp) :: omkt

            omkt = one - k*tau
            tofc = s*sqrt(omkt)*(tau + omkt*w)

        end function compute_tof
    !***************************************************************************

    !***************************************************************************
        pure elemental real(wp) function acosar(x)

            !! fast, rough computation of acos()

            implicit none

            real(wp),intent(in) :: x

            real(wp) :: coeff,fx,sgnx

            fx = abs(x)
            !sgnx = x >= zero ? one : -one
            if (x >= zero) then
                sgnx = one
            else
                sgnx = -one
            end if

            if (fx <= 0.6_wp) then
                coeff = (0.000014773722_wp + (1.1782782_wp - 0.52020038_wp * fx) * fx) / &
                        (1.1793469_wp + (-0.53277664_wp - 0.14454764_wp * fx) * fx)
            else if (fx <= 0.97_wp) then
                coeff = (0.011101554_wp + (8.9810074_wp + (-14.816468_wp + 5.9249913_wp * fx) * fx) * fx) / &
                        (9.2299851_wp + (-16.001036_wp + 6.8381053_wp * fx) * fx)
            else if (fx <= 0.99_wp) then
                coeff = (-35.750586_wp + (107.24325_wp - 70.780244_wp * fx) * fx) / &
                        (27.105764_wp - 26.638535_wp * fx)
            else
                coeff = safe_asin(fx)
            end if

            acosar = pi/two - sgnx * coeff

        end function acosar
    !***************************************************************************

    !***************************************************************************
        pure function compute_w(k,m,nrev) result(w)
            !! function to compute the parameter w

            implicit none

            real(wp),intent(in) :: k
            real(wp),intent(in) :: m
            integer,intent(in)  :: nrev
            real(wp)            :: w

            real(wp),parameter :: sq2 = sqrt(two)
            real(wp),parameter :: eps = 2.0e-2_wp

            real(wp) :: sgnk,v,v2,v3,v4,v5,v6,v7,v8

            !sgnk = k < zero ? -one : one
            sgnk = sign(one,k)

            if (-sq2 <= k .and. k < sq2 - eps) then !elliptical orbit case
                w = ((one - sgnk) * pi + sgnk*acos(one - m) + two * pi*nrev) / sqrt(m*m*m) - k / m
            else if (k < sq2 .and. nrev > 0) then
                w = ((one - sgnk) * pi + sgnk*acos(one - m) + two * pi*nrev) / sqrt(m*m*m) - k / m
            else if (k > sq2 + eps) then !hyperbolic orbits
                w = -one*acoshar(one - m) / sqrt(-m*m*m) - k / m
            else if (sq2 - eps <= k .and. k <= sq2 + eps) then !nrev = 0 case
                v = k - sq2
                v2 = v*v
                v3 = v*v2
                v4 = v3*v
                v5 = v4*v
                v6 = v5*v
                v7 = v6*v
                v8 = v7*v
                w = sq2 / three - v / five &
                    + sq2 * v2 * (two / 35.0_wp) - v3 * (two / 63.0_wp) &
                    + sq2 * v4 * (two / 231.0_wp) - v5 * (two / 429.0_wp) &
                    + sq2 * v6 * (eight / 6435.0_wp) - v7 * (eight / 12155.0_wp) &
                    + sq2 * v8 * (eight / 46189.0_wp)
            else
                !write(*,*) 'error on w compute *************************', k    !!! this needs to set status_ok = .false.
                w = huge(1.0_wp)
            end if

        end function compute_w
    !***************************************************************************

    !***************************************************************************
        pure elemental real(wp) function safe_acos(x)

            !! return x > one ? zero : (x < -one ? pi : acos(x))

            implicit none

            real(wp),intent(in) :: x

            if (x>one) then
                safe_acos = zero
            else
                if (x<-one) then
                    safe_acos = pi
                else
                    safe_acos = acos(x)
                end if
            end if

        end function safe_acos
    !***************************************************************************

    !***************************************************************************
        pure elemental real(wp) function safe_asin(x)

            !! safe_asin = x > one ? -piover2 : (x < -one ? piover2 : asin(x))

            implicit none

            real(wp),intent(in) :: x

            real(wp),parameter :: piover2 = pi/two

            if (x > one) then
                safe_asin = -piover2
            else
                if (x < -one) then
                    safe_asin = piover2
                else
                    safe_asin = asin(x)
                end if
            end if

        end function safe_asin
    !***************************************************************************

    !***************************************************************************
        pure elemental real(wp) function pow(x,y)

            !! return x**y

            implicit none

            real(wp),intent(in) :: x
            real(wp),intent(in) :: y

            pow = x ** y

        end function pow
    !***************************************************************************

    !*****************************************************************************************
    !>
    !  Find a zero of the function \( f(x) \) in the given interval
    !  \( [a_x,b_x] \) to within a tolerance \( 4 \epsilon |x| + tol \),
    !  where \( \epsilon \) is the relative machine precision defined as
    !  the smallest representable number such that \( 1.0 + \epsilon > 1.0 \).
    !
    !  It is assumed that \( f(a_x) \) and \( f(b_x) \) have opposite signs.
    !
    !#References
    !  * R. P. Brent, "[An algorithm with guaranteed convergence for
    !    finding a zero of a function](http://maths-people.anu.edu.au/~brent/pd/rpb005.pdf)",
    !    The Computer Journal, Vol 14, No. 4., 1971.
    !  * R. P. Brent, "[Algorithms for minimization without derivatives](http://maths-people.anu.edu.au/~brent/pub/pub011.html)",
    !    Prentice-Hall, Inc., 1973.
    !
    !# See also
    !  1. [zeroin.f](http://www.netlib.org/go/zeroin.f) from Netlib

        subroutine zeroin(f,ax,bx,fax,fbx,tol,xzero,fzero,iflag)

        use iso_fortran_env, only: error_unit

        implicit none

        procedure(func)       :: f       !! the function to find the root of
        real(wp),intent(in)   :: ax      !! left endpoint of initial interval
        real(wp),intent(in)   :: bx      !! right endpoint of initial interval
        real(wp),intent(in)   :: fax     !! `f(ax)` for endpoint
        real(wp),intent(in)   :: fbx     !! `f(ax)` for endpoint
        real(wp),intent(in)   :: tol     !! desired length of the interval of
                                         !! uncertainty of the final result (>=0)
        real(wp),intent(out)  :: xzero   !! abscissa approximating a zero of `f`
                                         !! in the interval `ax`,`bx`
        real(wp),intent(out)  :: fzero   !! value of `f` at the root (`f(xzero)`)
        integer,intent(out)   :: iflag   !! status flag (`-1`=error, `0`=root found)

        real(wp) :: a,b,c,d,e,fa,fb,fc,tol1,xm,p,q,r,s

        real(wp),parameter :: eps = epsilon(one)

        tol1 = eps+one

        a=ax
        b=bx
        fa = fax
        fb = fbx

        !check trivial cases first:
        if (fa==zero) then

            iflag = 0
            xzero = a
            fzero = fa

        elseif (fb==zero) then

            iflag = 0
            xzero = b
            fzero = fb

        elseif (fa*(fb/abs(fb))<zero) then  ! check that f(ax) and f(bx) have different signs

            c=a
            fc=fa
            d=b-a
            e=d

            do

                if (abs(fc)<abs(fb)) then
                    a=b
                    b=c
                    c=a
                    fa=fb
                    fb=fc
                    fc=fa
                end if

                tol1=two*eps*abs(b)+0.5_wp*tol
                xm = 0.5_wp*(c-b)
                if ((abs(xm)<=tol1).or.(fb==zero)) exit

                ! see if a bisection is forced
                if ((abs(e)>=tol1).and.(abs(fa)>abs(fb))) then
                    s=fb/fa
                    if (a/=c) then
                        ! inverse quadratic interpolation
                        q=fa/fc
                        r=fb/fc
                        p=s*(two*xm*q*(q-r)-(b-a)*(r-one))
                        q=(q-one)*(r-one)*(s-one)
                    else
                        ! linear interpolation
                        p=two*xm*s
                        q=one-s
                    end if
                    if (p<=zero) then
                        p=-p
                    else
                        q=-q
                    end if
                    s=e
                    e=d
                    if (((two*p)>=(three*xm*q-abs(tol1*q))) .or. &
                        (p>=abs(0.5_wp*s*q))) then
                        d=xm
                        e=d
                    else
                        d=p/q
                    end if
                else
                    d=xm
                    e=d
                end if

                a=b
                fa=fb
                if (abs(d)<=tol1) then
                    if (xm<=zero) then
                        b=b-tol1
                    else
                        b=b+tol1
                    end if
                else
                    b=b+d
                end if
                fb=f(b)
                if ((fb*(fc/abs(fc)))>zero) then
                    c=a
                    fc=fa
                    d=b-a
                    e=d
                end if

            end do

            iflag = 0
            xzero = b
            fzero = fb

        else

            iflag = -1
            write(error_unit,'(A)')&
                'Error in zeroin: f(ax) and f(bx) do not have different signs.'

        end if

        end subroutine zeroin
    !*****************************************************************************************

    end subroutine solve_lambert_arorarussell
!*****************************************************************************************

!*****************************************************************************************
!>
!  Solve Lambert's problem using the universal method of McElreath, Down, and Majji.
!
!  The time of flight equation is written in terms of a universal variable \( x \)
!  (from the Sundman transformation), using trigonometric functions for elliptic
!  transfers and hyperbolic functions (of \( x_h \), where \( x = j x_h \)) for
!  hyperbolic ones. The inverse semi-major axis is a function of \( x \):
!  $$ \alpha = \frac{1 - U_0}{r_0 + r_f - 2 m U_0^*} $$
!  where \( m = (-1)^N \sqrt{r_0 r_f} \cos(\theta/2) \). For an \( N \)-rev elliptic
!  transfer, \( x \) is in \( (2 \pi N, 2 \pi (N+1)) \), so there is no explicit
!  multi-revolution term in the time equation. The root is found by a 3rd-order
!  Householder iteration (with Halley, Newton, and bisection fallbacks if a step
!  leaves the valid interval).
!
!  This routine returns one solution per call (as [[solve_lambert_arorarussell]] does).
!  For `nrev>0` there are two solutions, selected by `low_path`.
!
!### Notes
!
!  * `McElreathSolver` from [Lambert.jl](https://github.com/HAMMERHEAD-Space/Lambert.jl) 
!    Unlike that version, the problem is nondimensionalized here (lengths by \( |\mathbf{r}_1| \)), 
!    so that the fixed thresholds in the algorithm do not depend on the units.
!  * The transfer angle must not be 0 or \( \pi \) (the velocities are computed from
!    \( 1/\sin\theta \)).
!
!### Reference
!
!  * J. McElreath, I. M. Down, M. Majji, "A universal approach for solving the
!    multi-revolution Lambert's problem", Celestial Mechanics and Dynamical Astronomy,
!    137, 22 (2025). [DOI: 10.1007/s10569-025-10251-5](https://doi.org/10.1007/s10569-025-10251-5)

    subroutine solve_lambert_mcelreath(r1,r2,tof,mu,nrev,long_way,low_path,v1,v2,status_ok,&
                                       tolerance,max_iterations,iterations)

    implicit none

    real(wp),dimension(3),intent(in)  :: r1             !! first cartesian position [km]
    real(wp),dimension(3),intent(in)  :: r2             !! second cartesian position [km]
    real(wp),intent(in)               :: tof            !! time of flight [sec]
    real(wp),intent(in)               :: mu             !! gravity parameter [km^3/s^2]
    integer,intent(in)                :: nrev           !! number of complete revolutions (>=0)
    logical,intent(in)                :: long_way       !! when true, do "long way" (>pi) transfers
    logical,intent(in)                :: low_path       !! for `nrev>0`: which of the two solutions
                                                        !! to return (the `low_path` option of the
                                                        !! original). Not used if `nrev=0`.
    real(wp),dimension(3),intent(out) :: v1             !! velocity at `r1` [km/s]
    real(wp),dimension(3),intent(out) :: v2             !! velocity at `r2` [km/s]
    logical,intent(out)               :: status_ok      !! true if a solution was found
    real(wp),intent(in),optional      :: tolerance      !! relative convergence tolerance on the
                                                        !! universal variable (default: `1e-10`)
    integer,intent(in),optional       :: max_iterations !! maximum number of iterations (default: 50)
    integer,intent(out),optional      :: iterations     !! number of iterations used

    real(wp),parameter :: small = 1.0e-30_wp !! "zero" denominator
    real(wp),parameter :: eps15 = 1.0e-15_wp

    real(wp) :: rtol         !! relative tolerance
    integer  :: maxiter      !! maximum iterations
    integer  :: numiter      !! iterations used
    real(wp) :: r0, rf       !! dimensional position magnitudes [km]
    real(wp) :: lu           !! length unit for nondimensionalization [km]
    real(wp) :: r0n, rfn     !! nondimensional position magnitudes
    real(wp) :: m            !! geometric constant (nondimensional)
    real(wp) :: theta        !! transfer angle [rad]
    real(wp) :: t_star       !! scaled (nondimensional) time of flight
    real(wp) :: t0           !! parabolic time
    real(wp) :: tm           !! minimum time (multi-rev)
    real(wp) :: x, x0, xh_max, xm, x_lo, x_hi
    logical  :: converged, is_hyp

    v1 = zero
    v2 = zero
    status_ok = .false.
    numiter = 0
    rtol = 1.0e-10_wp
    maxiter = 50
    if (present(tolerance)) rtol = tolerance
    if (present(max_iterations)) maxiter = max_iterations

    r0 = norm2(r1)
    rf = norm2(r2)

    ! this also returns if any input is NaN:
    if (.not. (mu>zero .and. tof>zero .and. r0>zero .and. rf>zero .and. nrev>=0)) then
        call finish(); return
    end if

    theta = acos(max(-one, min(one, dot_product(r1,r2)/(r0*rf))))
    if (long_way) theta = twopi - theta
    if (abs(theta) <= 1.0e-12_wp .or. .not. abs(sin(theta)) > zero) then
        call finish(); return
    end if

    ! nondimensionalize:
    lu     = r0
    r0n    = one
    rfn    = rf/lu
    m      = merge(-one, one, mod(nrev,2)==1) * sqrt(r0n*rfn) * cos(theta/two)  ! eq. 41
    t_star = sqrt(mu)*tof / (lu*sqrt(lu))

    is_hyp = .false.

    if (nrev==0) then

        t0 = parabolic_time()  ! eq. 49

        if (abs(t_star - t0) < 1.0e-12_wp*t0) then

            ! parabolic
            x = zero
            converged = .true.

        else if (t_star > t0) then

            ! elliptic single-rev: T(x) increases on (0, 2pi)
            x0 = guess_elliptic_singlerev()
            x0 = max(1.0e-10_wp, min(twopi - 1.0e-10_wp, x0))
            call householder(x0, 0, zero, twopi, .true., .false., x, converged)

        else

            ! hyperbolic: T(xh) decreases on (0, xh_max)
            is_hyp = .true.
            xh_max = compute_xh_max()
            if (xh_max < 1.0e-12_wp) then
                call finish(); return
            end if

            if (theta >= pi) then
                x0 = guess_hyperbolic_large_theta()
            else
                x0 = guess_hyperbolic_small_theta()
            end if

            if (xh_max < huge(one)) then
                x_hi = xh_max*(one - 1.0e-8_wp)
            else
                ! unbounded (long way): find an upper bound for the root
                x_hi = one
                if (x0 > zero .and. x0 < 300.0_wp) x_hi = max(x_hi, two*x0)
                do while (eval_t_hyperbolic(x_hi) > t_star)
                    x_hi = two*x_hi
                    if (x_hi > 600.0_wp) then  ! cosh would overflow
                        call finish(); return
                    end if
                end do
            end if

            ! if the guess is not valid, use bisection:
            if (.not. (x0 > zero .and. x0 < x_hi)) x0 = bracket_hyperbolic(x_hi)
            x0 = max(1.0e-10_wp, min(x_hi, x0))
            call householder(x0, 0, zero, x_hi, .false., .true., x, converged)

        end if

    else

        ! multi-rev
        x0 = guess_xm()
        x0 = max(twopi*nrev + 1.0e-6_wp, min(twopi*(nrev+1) - 1.0e-6_wp, x0))
        xm = find_xm(x0, .false.)
        tm = eval_t_elliptic(xm)
        if (t_star < tm) then
            ! make sure, since xm may not be fully converged:
            xm = find_xm(xm, .true.)
            tm = eval_t_elliptic(xm)
        end if

        if (t_star < tm) then
            ! no solution for this number of revs
            call finish(); return
        else if (abs(t_star - tm) < 1.0e-12_wp*tm) then
            ! minimum time solution
            x = xm
            converged = .true.
        else
            x0 = guess_multirev()
            ! T(x) decreases on (2 pi N, xm) and increases on (xm, 2 pi (N+1)).
            ! low_path is the solution with x > xm.
            if (low_path) then
                x_lo = xm
                x_hi = twopi*(nrev+1)
            else
                x_lo = twopi*nrev
                x_hi = xm
            end if
            if (.not. (x0 > x_lo .and. x0 < x_hi)) x0 = (x_lo + x_hi)/two  ! also if NaN
            call householder(x0, nrev, x_lo, x_hi, low_path, .false., x, converged)
        end if

    end if

    if (converged) then
        call compute_velocity(x, is_hyp)
        status_ok = all(v1==v1) .and. all(v2==v2)  ! not NaN
        if (.not. status_ok) then
            v1 = zero
            v2 = zero
        end if
    end if
    call finish()

    contains
!*****************************************************************************************

        subroutine finish()
        !! set the optional output
        if (present(iterations)) iterations = numiter
        end subroutine finish

        pure function parabolic_time() result(t)
        !! parabolic transfer time (eq. 49)
        real(wp) :: t
        real(wp) :: chi0
        chi0 = sqrt(two*(rfn + r0n - two*m))
        t = m*chi0 + chi0**3/six
        end function parabolic_time

        pure subroutine time_and_derivs(x,hyp,nder,t,dt,d2t,d3t)
        !! Transfer time \( T = 2 m U_1^* + U_3 \) and its first `nder` (0-3)
        !! derivatives with respect to `x` (or `xh` if `hyp`).
        !!
        !! Writing \( T = 2 m A w + B W \) where, for elliptic orbits,
        !! \( A = \sin(x/2) \), \( B = x - \sin x \), \( w = \alpha^{-1/2} \),
        !! \( W = \alpha^{-3/2} \), and \( \alpha = N/D \) with
        !! \( N = 1 - \cos x \), \( D = r_0 + r_f - 2 m \cos(x/2) \)
        !! (and the hyperbolic functions of `xh` and \( \beta = -\alpha \) for
        !! hyperbolic orbits), the derivatives follow from the quotient and
        !! Leibniz rules.
        !!
        !! Note: these are used instead of eqs. A1-A6 (as implemented in Lambert.jl),
        !! since the third derivatives there do not agree with finite differences.
        real(wp),intent(in)  :: x
        logical,intent(in)   :: hyp
        integer,intent(in)   :: nder
        real(wp),intent(out) :: t,dt,d2t,d3t

        real(wp) :: sh,ch,s1,c1,sx  ! sin/cos (sinh/cosh) of x/2 and x
        real(wp) :: n0,n1,n2,n3,d0,d1,d2,d3,a0,a1,a2,a3
        real(wp) :: aa0,aa1,aa2,aa3,b0,b1,b2,b3
        real(wp) :: w0,w1,w2,w3,ww0,ww1,ww2,ww3,ia

        dt = zero; d2t = zero; d3t = zero

        if (hyp) then
            sh = sinh(x/two); ch = cosh(x/two)
            sx = sinh(x);     c1 = cosh(x)
            ! beta = N/D:
            n0 = two*sh**2;   n1 = sx;  n2 = c1;  n3 = sx
            d0 = r0n + rfn - two*m*ch
            d1 = -m*sh;  d2 = -m*ch/two;  d3 = -m*sh/four
            aa0 = sh;  aa1 = ch/two;  aa2 = sh/four;  aa3 = ch/eight
            b0 = sinh_minus_x(x);  b1 = n0;  b2 = sx;  b3 = c1
        else
            sh = sin(x/two); ch = cos(x/two)
            sx = sin(x);     c1 = cos(x)
            ! alpha = N/D:
            n0 = two*sh**2;   n1 = sx;  n2 = c1;  n3 = -sx
            d0 = r0n + rfn - two*m*ch
            d1 = m*sh;  d2 = m*ch/two;  d3 = -m*sh/four
            aa0 = sh;  aa1 = ch/two;  aa2 = -sh/four;  aa3 = -ch/eight
            b0 = x_minus_sin(x);  b1 = n0;  b2 = sx;  b3 = c1
        end if

        a0 = n0/d0  ! alpha (or beta)
        if (a0 == zero) then
            t = parabolic_time()
            return
        end if

        ia = one/a0
        w0  = sqrt(ia)      ! a**(-1/2)
        ww0 = w0*ia         ! a**(-3/2)
        t = two*m*aa0*w0 + b0*ww0
        if (nder < 1) return

        a1 = (n1 - a0*d1)/d0
        a2 = (n2 - two*a1*d1 - a0*d2)/d0
        a3 = (n3 - three*a2*d1 - three*a1*d2 - a0*d3)/d0

        w1  = -0.5_wp*ww0*a1
        w2  = 0.75_wp*ww0*ia*a1**2 - 0.5_wp*ww0*a2
        w3  = -1.875_wp*ww0*ia**2*a1**3 + 2.25_wp*ww0*ia*a1*a2 - 0.5_wp*ww0*a3
        ww1 = -1.5_wp*ww0*ia*a1
        ww2 = 3.75_wp*ww0*ia**2*a1**2 - 1.5_wp*ww0*ia*a2
        ww3 = -13.125_wp*ww0*ia**3*a1**3 + 11.25_wp*ww0*ia**2*a1*a2 - 1.5_wp*ww0*ia*a3

        dt  = two*m*(aa1*w0 + aa0*w1) + b1*ww0 + b0*ww1
        d2t = two*m*(aa2*w0 + two*aa1*w1 + aa0*w2) + b2*ww0 + two*b1*ww1 + b0*ww2
        d3t = two*m*(aa3*w0 + three*aa2*w1 + three*aa1*w2 + aa0*w3) + &
              b3*ww0 + three*b2*ww1 + three*b1*ww2 + b0*ww3

        end subroutine time_and_derivs

        pure function x_minus_sin(x) result(f)
        !! \( x - \sin x \), using a series for small `x` to avoid cancellation
        real(wp),intent(in) :: x
        real(wp) :: f
        real(wp) :: term, x2
        integer :: k
        if (abs(x) > 0.5_wp) then
            f = x - sin(x)
        else
            x2 = x*x
            term = x*x2/six
            f = term
            do k = 1, 10
                term = -term*x2/real((2*k+2)*(2*k+3),wp)
                f = f + term
                if (abs(term) <= epsilon(one)*abs(f)) exit
            end do
        end if
        end function x_minus_sin

        pure function sinh_minus_x(x) result(f)
        !! \( \sinh x - x \), using a series for small `x` to avoid cancellation
        real(wp),intent(in) :: x
        real(wp) :: f
        real(wp) :: term, x2
        integer :: k
        if (abs(x) > 0.5_wp) then
            f = sinh(x) - x
        else
            x2 = x*x
            term = x*x2/six
            f = term
            do k = 1, 10
                term = term*x2/real((2*k+2)*(2*k+3),wp)
                f = f + term
                if (abs(term) <= epsilon(one)*abs(f)) exit
            end do
        end if
        end function sinh_minus_x

        pure function eval_t_elliptic(x) result(t)
        !! transfer time at `x` (elliptic)
        real(wp),intent(in) :: x
        real(wp) :: t, d1, d2, d3
        call time_and_derivs(x,.false.,0,t,d1,d2,d3)
        end function eval_t_elliptic

        pure function eval_t_hyperbolic(xh) result(t)
        !! transfer time at `xh` (hyperbolic)
        real(wp),intent(in) :: xh
        real(wp) :: t, d1, d2, d3
        call time_and_derivs(xh,.true.,0,t,d1,d2,d3)
        end function eval_t_hyperbolic

        pure subroutine tof_elliptic(x,t,dt,d2t,d3t)
        !! transfer time and its first three derivatives with respect to `x`
        real(wp),intent(in)  :: x
        real(wp),intent(out) :: t,dt,d2t,d3t
        call time_and_derivs(x,.false.,3,t,dt,d2t,d3t)
        end subroutine tof_elliptic

        pure subroutine tof_hyperbolic(xh,t,dt,d2t,d3t)
        !! transfer time and its first three derivatives with respect to `xh`
        real(wp),intent(in)  :: xh
        real(wp),intent(out) :: t,dt,d2t,d3t
        call time_and_derivs(xh,.true.,3,t,dt,d2t,d3t)
        end subroutine tof_hyperbolic

        function guess_elliptic_singlerev() result(x)
        !! single-rev elliptic initial guess (eq. 58)
        real(wp) :: x
        real(wp) :: t_theta, b4
        t_theta = eval_t_elliptic(theta)
        if (abs(t_theta - t0) < eps15) then
            x = theta
        else
            b4 = (theta/(twopi - theta)) * sqrt((t_star - t0)/(t_theta - t0))
            x  = twopi*b4/(one + b4)
        end if
        end function guess_elliptic_singlerev

        pure function compute_xh_max() result(xh_max)
        !! maximum `xh`, where the denominator of alpha is zero (the rectilinear
        !! limit, where alpha -> -infinity). If \( m \le 0 \) (long way) the
        !! denominator is never zero, and `xh` is unbounded (`huge` is returned).
        real(wp) :: xh_max
        real(wp) :: ratio
        if (m <= zero) then
            xh_max = huge(one)
            return
        end if
        ratio = (r0n + rfn)/(two*m)
        if (ratio <= one) then
            xh_max = zero
        else
            xh_max = two*acosh(ratio)
        end if
        end function compute_xh_max

        function guess_hyperbolic_large_theta() result(xh0)
        !! hyperbolic initial guess for \( \theta \ge \pi \) (eq. 52)
        real(wp) :: xh0
        real(wp) :: xjt, tjt, log_ratio_jt
        xjt = min(theta, xh_max*0.8_wp)
        tjt = eval_t_hyperbolic(xjt)
        log_ratio_jt = log(tjt/t0)
        if (abs(log_ratio_jt) < eps15) then
            xh0 = xjt
        else
            xh0 = min(xjt*sqrt(log(t_star/t0)/log_ratio_jt), xh_max*0.99_wp)
        end if
        end function guess_hyperbolic_large_theta

        function guess_hyperbolic_small_theta() result(xh0)
        !! hyperbolic initial guess for \( \theta < \pi \) (eqs. 53-56)
        real(wp) :: xh0
        real(wp) :: tau, xtau, xtau_eval, t_eval, log_num, log_den, b2, ratio
        tau = (r0n + rfn)/(two*abs(m))
        if (tau <= one) then
            xh0 = xh_max*0.5_wp
            return
        end if
        xtau = log(tau + sqrt(tau**2 - one))
        xtau_eval = min(xtau*exp(-2.5_wp), xh_max*0.8_wp)
        t_eval = eval_t_hyperbolic(xtau_eval)
        log_num = -t0**1.6_wp
        log_den = t_eval**1.6_wp - t0**1.6_wp
        if (abs(log_den) < eps15) then
            xh0 = xtau*0.5_wp
            return
        end if
        b2 = 0.4_wp*log(log_num/log_den)
        if (abs(b2) < eps15) then
            xh0 = xtau*0.5_wp
            return
        end if
        ratio = t_star/t0
        if (ratio >= one) then
            xh0 = xtau*0.01_wp
        else
            xh0 = min(xtau*(one - ratio)**(one/b2), xh_max*0.99_wp)
        end if
        end function guess_hyperbolic_small_theta

        function bracket_hyperbolic(x_hi) result(xh)
        !! bisection for the hyperbolic root in \( (0, x_{hi}) \).
        !! T is monotonically decreasing in this interval.
        real(wp),intent(in) :: x_hi
        real(wp) :: xh
        integer,parameter :: maxbisect = 50
        real(wp) :: xh_lo, xh_hi, xh_mid
        integer :: i
        xh_lo = 1.0e-10_wp
        xh_hi = x_hi
        do i = 1, maxbisect
            xh_mid = (xh_lo + xh_hi)/two
            if (eval_t_hyperbolic(xh_mid) > t_star) then
                xh_lo = xh_mid
            else
                xh_hi = xh_mid
            end if
            if ((xh_hi - xh_lo)/max(xh_hi, one) < 1.0e-10_wp) exit
        end do
        xh = (xh_lo + xh_hi)/two
        end function bracket_hyperbolic

        pure function guess_xm() result(xm)
        !! multi-rev initial guess for the minimum time `x` (eq. 59)
        real(wp) :: xm
        real(wp) :: sqn
        sqn = sqrt(real(nrev,wp))
        if (theta < pi) then
            xm = two*(theta + (one/six)**((2.5_wp/sqn)**(one/2.5_wp)) - (one/three)**sqn) + twopi*nrev
        else
            xm = -two*(theta + twopi + (one/20.0_wp)**(sqn**(one/2.5_wp)) - (one/four)**sqn) + twopi*(nrev+1)
        end if
        end function guess_xm

        function find_xm(xm0,tight) result(xm)
        !! find the minimum time `x` (where dT/dx = 0) using Halley's method (eq. 66).
        !!
        !! Safeguarded with a bracket: dT/dx < 0 to the left of the minimum
        !! and > 0 to the right of it, so a step that leaves the bracket
        !! is replaced by bisection.
        real(wp),intent(in) :: xm0
        logical,intent(in)  :: tight  !! if true, always use a tight tolerance.
                                      !! otherwise, use the adaptive tolerance of eq. 76.
        real(wp) :: xm
        integer :: iter
        real(wp) :: t,g,dg,d2g,denom,dx,xm_new,eps,ref,lo,hi
        lo = twopi*nrev
        hi = twopi*(nrev+1)
        xm = xm0
        do iter = 1, maxiter + 50
            call tof_elliptic(xm,t,g,dg,d2g)
            if (g < zero) then
                lo = xm
            else
                hi = xm
            end if
            denom = two*dg**2 - g*d2g
            if (abs(denom) > small) then
                xm_new = xm - two*g*dg/denom
            else
                xm_new = lo - one  ! force bisection
            end if
            if (.not. (xm_new > lo .and. xm_new < hi)) xm_new = (lo + hi)/two
            dx = xm_new - xm
            if (tight) then
                eps = 1.0e-10_wp
            else
                ! adaptive tolerance (eq. 76):
                eps = merge(1.0e-2_wp, 1.0e-8_wp, abs(one - t/t_star) > 1.0e-4_wp)
            end if
            ref = xm_new - twopi*max(0, nint(xm_new/twopi) - 1)
            if (abs(ref) < small) ref = one
            xm = xm_new
            if (abs(dx/ref) < eps .or. (hi-lo)/abs(ref) < eps) exit
        end do
        end function find_xm

        function guess_multirev() result(x)
        !! multi-rev initial guess for the two solutions (eqs. 60-64)
        real(wp) :: x
        real(wp) :: x_theta, t_theta, b5_num, b5_den, b5, diff, gam, c1, c2, c3, disc
        x_theta = twopi*nrev + theta
        t_theta = eval_t_elliptic(x_theta)
        b5_num = abs(t_theta - tm) * (twopi*nrev - x_theta)**2 * (twopi*(nrev+1) - x_theta)**2
        b5_den = (xm - x_theta)**2
        if (abs(b5_den) < small) then
            b5 = 1.0e30_wp
        else
            b5 = b5_num/b5_den
        end if
        diff = t_star - tm
        if (diff < zero) then
            x = ieee_nan()
            return
        end if
        gam = merge(one, -one, low_path) * sqrt(diff/b5)
        c1 = gam
        c2 = one - twopi*(2*nrev + 1)*gam
        c3 = four*pi**2*nrev*(nrev + 1)*gam - xm
        disc = c2**2 - four*c1*c3
        if (disc < zero) then
            x = xm
        else
            x = (-c2 + sqrt(disc))/(two*c1)
        end if
        end function guess_multirev

        function ieee_nan() result(nan)
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
        real(wp) :: nan
        nan = ieee_value(one, ieee_quiet_nan)
        end function ieee_nan

        subroutine householder(x0,n,x_lo,x_hi,increasing,hyp,x,converged)
        !! 3rd-order Householder iteration (eq. 70) for \( T(x) = T^* \) in `(x_lo, x_hi)`,
        !! where T is monotonic.
        !!
        !! A bracket of the root is updated at each iteration. If a step leaves it,
        !! Halley, then Newton, then bisection of the bracket are used.
        !! Converged if the change in `x` (relative to `x - 2 pi n`), or the time
        !! residual, is small. The latter is needed near parabolic, where
        !! \( T - T_0 \propto x^2 \), so `x` is poorly determined
        !! (but so is its effect on the velocities).
        real(wp),intent(in)  :: x0
        integer,intent(in)   :: n          !! number of revs
        real(wp),intent(in)  :: x_lo, x_hi !! the root is in this interval
        logical,intent(in)   :: increasing !! if T increases with x in the interval
        logical,intent(in)   :: hyp        !! hyperbolic (`x` is `xh`)
        real(wp),intent(out) :: x
        logical,intent(out)  :: converged
        integer :: iter
        real(wp) :: t,h,dh,d2h,d3h,num,den,den2,x_new,ref,lo,hi
        converged = .false.
        lo = x_lo
        hi = x_hi
        x = x0
        do iter = 1, maxiter
            numiter = iter
            if (hyp) then
                call tof_hyperbolic(x,t,dh,d2h,d3h)
            else
                call tof_elliptic(x,t,dh,d2h,d3h)
            end if
            h = t - t_star
            if (abs(h) <= four*epsilon(one)*t_star) then
                converged = .true.
                return
            end if
            if ((h > zero) .eqv. increasing) then
                hi = x
            else
                lo = x
            end if
            x_new = lo - one ! out of bounds
            if (abs(dh) > small) then
                num = six*h*(dh**2 - h*d2h/two)
                den = six*dh**3 - six*h*dh*d2h + h**2*d3h
                if (abs(den) > small) x_new = x - num/den
                if (.not. (x_new > lo .and. x_new < hi)) then
                    den2 = two*dh**2 - h*d2h
                    if (abs(den2) > small) x_new = x - two*h*dh/den2
                end if
                if (.not. (x_new > lo .and. x_new < hi)) x_new = x - h/dh
            end if
            if (.not. (x_new > lo .and. x_new < hi)) x_new = (lo + hi)/two
            ref = x_new - twopi*n
            if (abs(ref) < small) ref = one
            if (abs(x_new - x) < rtol*abs(ref) .or. (hi - lo) < rtol*abs(ref)) then
                x = x_new
                converged = .true.
                return
            end if
            x = x_new
        end do
        end subroutine householder

        subroutine compute_velocity(x,is_hyp)
        !! terminal velocities (eqs. 72-75)
        real(wp),intent(in) :: x
        logical,intent(in)  :: is_hyp
        real(wp) :: u0s, p, c, vc, vrho, s, cth
        real(wp),dimension(3) :: c_vec
        u0s = merge(cosh(x/two), cos(x/two), is_hyp)
        s   = sin(theta)
        cth = cos(theta)
        p   = lu * r0n*rfn*(one - cth)/(r0n + rfn - two*m*u0s)  ! semi-latus rectum [km]
        c_vec = r2 - r1
        c     = norm2(c_vec)
        vc    = c*sqrt(mu*p)/(r0*rf*s)
        vrho  = sqrt(mu/p)*(one - cth)/s
        v1 = vc*c_vec/c + vrho*r1/r0
        v2 = vc*c_vec/c - vrho*r2/rf
        end subroutine compute_velocity

    end subroutine solve_lambert_mcelreath
!*****************************************************************************************

!*****************************************************************************************
!>
!  Partial derivatives of a solution to Lambert's problem. These are the partials of the
!  terminal velocities \( \mathbf{v}_1 \) and \( \mathbf{v}_2 \) with respect to the
!  terminal positions \( \mathbf{r}_1 \) and \( \mathbf{r}_2 \), the time of flight
!  \( \Delta t \), and the gravity parameter \( \mu \).
!
!  This can be used for any solution (short or long way, and any number of revs), from any
!  of the methods: [[solve_lambert_izzo]], [[solve_lambert_gooding]],
!  [[solve_lambert_arorarussell]], or [[solve_lambert_mcelreath]].
!
!### Method
!
!  The variables from the Izzo method are used, where the time equation is
!  \( T = T(x,\lambda) \). \( x \) is computed from the velocities (so it is not necessary
!  to solve Lambert's problem again), and its partials are from the implicit function theorem:
!  $$ dx = \left( dT - \frac{\partial T}{\partial \lambda} d\lambda \right) /
!          \frac{\partial T}{\partial x} $$
!  where
!  $$ \frac{\partial T}{\partial \lambda} = -\frac{2 \lambda^2}{y} $$
!  The partials of the radial and transverse velocity components with respect to
!  \( ( r_1, r_2, \theta, \Delta t, \mu ) \) are then from the chain rule
!  (\( \theta \) is the transfer angle). The out-of-plane partials are due to the
!  rotation of the transfer plane.
!
!### Moving endpoints
!
!  If `r1` and `r2` are the positions of two bodies (with velocities `vb1` and `vb2`)
!  at the departure time `t1` and the arrival time `t2`, then the total derivatives
!  of `[v1,v2]` with respect to the times are:
!
!```fortran
!  dvdt1 = matmul(dvdr(:,1:3),vb1) - dvdt
!  dvdt2 = matmul(dvdr(:,4:6),vb2) + dvdt
!```
!
!### Singularities
!
!  The partials do not exist if:
!
!  * the transfer angle is a multiple of \( \pi \) (the transfer plane is undefined,
!    so the out-of-plane partials are infinite).
!  * the time of flight is the minimum for a multi-rev transfer (where the two
!    solutions merge).
!
!  Near these cases the partials can be very large, and lose precision.
!
!### References
!  1. D. Izzo, [Revisiting Lambert's Problem](http://arxiv-web3.library.cornell.edu/abs/1403.2705)
!     [v2] Tue, 24 Jun 2014 13:08:37 GMT (606kb,D)
!
!### See also
!  * R. P. Russell, "Complete Lambert Solver Including Second-Order Sensitivities",
!    Journal of Guidance, Control, and Dynamics, Vol. 45, No. 2, 2022, p. 196-212.

    subroutine lambert_partials(r1,r2,tof,mu,v1,v2,dvdr,status_ok,dvdt,dvdmu)

    implicit none

    real(wp),dimension(3),intent(in)           :: r1         !! first cartesian position [km]
    real(wp),dimension(3),intent(in)           :: r2         !! second cartesian position [km]
    real(wp),intent(in)                        :: tof        !! time of flight [sec]
    real(wp),intent(in)                        :: mu         !! gravity parameter [km^3/s^2]
    real(wp),dimension(3),intent(in)           :: v1         !! velocity at `r1` (from the Lambert solution) [km/s]
    real(wp),dimension(3),intent(in)           :: v2         !! velocity at `r2` (from the Lambert solution) [km/s]
    real(wp),dimension(6,6),intent(out)        :: dvdr       !! partials of `[v1,v2]` with respect to `[r1,r2]` [1/s]
    logical,intent(out)                        :: status_ok  !! false if the inputs are not valid or the partials
                                                             !! are singular (the outputs are then set to zero)
    real(wp),dimension(6),intent(out),optional :: dvdt       !! partials of `[v1,v2]` with respect to `tof` [km/s^2]
    real(wp),dimension(6),intent(out),optional :: dvdmu      !! partials of `[v1,v2]` with respect to `mu` [1/(km^2 s)]

    real(wp),parameter :: sin_tol = 10.0_wp*epsilon(one) !! tolerance on `sin(theta)` for the singularity

    real(wp),dimension(3) :: r1_hat,r2_hat,h_hat,t1_hat,t2_hat,r1xr2
    real(wp) :: r1mag,r2mag,cmag,s,theta,sin_theta,cos_theta,sin_half,sqrt_r1r2
    real(wp) :: lambda,t,x,y,dtdx,gamma,rho,sigma,w,z,p,q,vr1,vt1,vr2,vt2

    ! the partials of these variables are with respect to: [r1mag,r2mag,theta,tof,mu]
    real(wp),dimension(5),parameter :: dr1 = [one,zero,zero,zero,zero]
    real(wp),dimension(5),parameter :: dr2 = [zero,one,zero,zero,zero]
    real(wp),dimension(5) :: dc,ds,dlambda,dt,dx,dgamma,drho,dsigma,dz,dp,dq
    real(wp),dimension(5) :: dvr1,dvt1,dvr2,dvt2

    dvdr = zero
    if (present(dvdt))  dvdt  = zero
    if (present(dvdmu)) dvdmu = zero
    status_ok = .false.

    r1mag = norm2(r1)
    r2mag = norm2(r2)
    cmag  = norm2(r2-r1)
    if (tof<=zero .or. mu<=zero .or. r1mag==zero .or. r2mag==zero .or. cmag==zero) return

    ! transfer geometry (the motion is always in the direction of increasing theta):
    r1_hat    = r1/r1mag
    r2_hat    = r2/r2mag
    r1xr2     = cross(r1_hat,r2_hat)
    sin_theta = norm2(r1xr2)
    if (.not. sin_theta>sin_tol) return  ! singular
    h_hat     = r1xr2/sin_theta
    if (dot_product(h_hat,cross(r1,v1)+cross(r2,v2))<zero) then ! long way
        h_hat     = -h_hat
        sin_theta = -sin_theta
    end if
    cos_theta = dot_product(r1_hat,r2_hat)
    theta     = atan2(sin_theta,cos_theta)
    if (theta<zero) theta = theta + twopi
    t1_hat    = cross(h_hat,r1_hat)
    t2_hat    = cross(h_hat,r2_hat)

    sin_half  = sin(theta/two)
    sqrt_r1r2 = sqrt(r1mag)*sqrt(r2mag)
    s         = (r1mag + r2mag + cmag)/two
    lambda    = sqrt_r1r2*cos(theta/two)/s
    t         = sqrt(two*mu/s)/s*tof
    gamma     = sqrt(mu*s/two)
    rho       = (r1mag-r2mag)/cmag
    sigma     = two*sqrt_r1r2*sin_half/cmag

    ! get x from the velocities:
    w = (dot_product(r2,v2) - dot_product(r1,v1))/(two*gamma)  ! = x - lambda*y
    z = dot_product(h_hat,cross(r1,v1))/(gamma*sigma)          ! = y + lambda*x
    x = (w + lambda*z)/(one+lambda**2)
    y = sqrt(cmag/s + (lambda*x)**2)                           ! note: 1-lambda^2 = c/s

    p = lambda*y - x
    q = lambda*y + x
    if (lambda*x>=zero) then
        z = y + lambda*x
    else
        z = cmag/s/(y - lambda*x)   ! equivalent, without the loss of precision
    end if

    dtdx = compute_dtdx()
    if (.not. abs(dtdx)>zero) return   ! singular

    ! partials of the geometry:
    dc      = ((r1mag-r2mag*cos_theta)*dr1 + (r2mag-r1mag*cos_theta)*dr2 + &
               [zero,zero,r1mag*r2mag*sin_theta,zero,zero])/cmag
    ds      = (dr1 + dr2 + dc)/two
    dlambda = lambda*((dr1/r1mag + dr2/r2mag)/two - ds/s) + &
              [zero,zero,-sqrt_r1r2*sin_half/(two*s),zero,zero]
    dt      = t*([zero,zero,zero,one/tof,one/(two*mu)] - three_half*ds/s)
    dgamma  = gamma*([zero,zero,zero,zero,one/mu] + ds/s)/two
    drho    = (dr1 - dr2 - rho*dc)/cmag
    dsigma  = sigma*((dr1/r1mag + dr2/r2mag)/two - dc/cmag) + &
              [zero,zero,sqrt_r1r2*cos(theta/two)/cmag,zero,zero]

    ! partials of x:
    dx = (dt + two*lambda**2/y*dlambda)/dtdx

    dz = lambda*z/y*dx + (x*z - lambda)/y*dlambda
    dq = lambda**3*x/y*dx + (two*y**2 - one)/y*dlambda
    dp = dq - dx
    dq = dq + dx

    ! radial and transverse velocity components:
    vr1 =  gamma*(p - rho*q)/r1mag
    vr2 = -gamma*(p + rho*q)/r2mag
    vt1 =  gamma*sigma*z/r1mag
    vt2 =  gamma*sigma*z/r2mag

    dvr1 = (dgamma*(p - rho*q) + gamma*(dp - drho*q - rho*dq) - vr1*dr1)/r1mag
    dvr2 = (-dgamma*(p + rho*q) - gamma*(dp + drho*q + rho*dq) - vr2*dr2)/r2mag
    dvt1 = (dgamma*sigma*z + gamma*(dsigma*z + sigma*dz) - vt1*dr1)/r1mag
    dvt2 = (dgamma*sigma*z + gamma*(dsigma*z + sigma*dz) - vt2*dr2)/r2mag

    ! velocity vector partials:
    dvdr(1:3,1:3) = outer_product(r1_hat, dvr1(1)*r1_hat - (dvr1(3) + vt1)/r1mag*t1_hat) + &
                    outer_product(t1_hat, dvt1(1)*r1_hat - (dvt1(3) - vr1)/r1mag*t1_hat) + &
                    (vr1 - vt1*cos_theta/sin_theta)/r1mag * outer_product(h_hat,h_hat)
    dvdr(1:3,4:6) = outer_product(r1_hat, dvr1(2)*r2_hat + dvr1(3)/r2mag*t2_hat) + &
                    outer_product(t1_hat, dvt1(2)*r2_hat + dvt1(3)/r2mag*t2_hat) + &
                    vt1/(sin_theta*r2mag) * outer_product(h_hat,h_hat)
    dvdr(4:6,1:3) = outer_product(r2_hat, dvr2(1)*r1_hat - dvr2(3)/r1mag*t1_hat) + &
                    outer_product(t2_hat, dvt2(1)*r1_hat - dvt2(3)/r1mag*t1_hat) - &
                    vt2/(sin_theta*r1mag) * outer_product(h_hat,h_hat)
    dvdr(4:6,4:6) = outer_product(r2_hat, dvr2(2)*r2_hat + (dvr2(3) - vt2)/r2mag*t2_hat) + &
                    outer_product(t2_hat, dvt2(2)*r2_hat + (dvt2(3) + vr2)/r2mag*t2_hat) + &
                    (vr2 + vt2*cos_theta/sin_theta)/r2mag * outer_product(h_hat,h_hat)

    if (present(dvdt)) then
        dvdt(1:3) = dvr1(4)*r1_hat + dvt1(4)*t1_hat
        dvdt(4:6) = dvr2(4)*r2_hat + dvt2(4)*t2_hat
    end if

    if (present(dvdmu)) then
        dvdmu(1:3) = dvr1(5)*r1_hat + dvt1(5)*t1_hat
        dvdmu(4:6) = dvr2(5)*r2_hat + dvt2(5)*t2_hat
    end if

    status_ok = .true.

    contains
!*****************************************************************************************

    !*************************************************************************************
        pure function compute_dtdx() result(dtdx)

        !! Compute \( \partial T / \partial x \).

        implicit none

        real(wp) :: dtdx

        real(wp),parameter :: s1_max    = 0.3_wp       !! use the series if `abs(s1)` is less than this

        real(wp) :: u,eta,s1,f,df,d2f,n_revs

        u   = (one-x)*(one+x)
        eta = cmag/s/z             ! = y - lambda*x
        s1  = (one - lambda - x*eta)/two

        if (abs(s1)<s1_max) then
            n_revs = zero
            if (u>zero) n_revs = anint((t*u*sqrt(u) - p*sqrt(u) - &
                                        acos(max(-one,min(one,x*y+lambda*u))))/pi)
            if (n_revs<=zero) then
                ! Derivative of the Battin series from Ref. [1], Eqn. 20
                ! (0 revs only). This is not singular for a parabola (x=1).
                call battin_series(s1,f,df,d2f)
                dtdx = -eta/y*(two*lambda*eta**2*f + eta**4*df/three + two*lambda**2)
                return
            end if
        end if

        ! Ref. [1], Eqn. 22:
        dtdx = (three*t*x - two + two*lambda**3*x/y)/u

        end function compute_dtdx
    !*************************************************************************************

    end subroutine lambert_partials
!*****************************************************************************************

!*****************************************************************************************
!>
!  The Gaussian (or ordinary) hypergeometric function \( F(3,1,5/2,x) \),
!  and its first two derivatives. This is used for the time of flight of
!  near-parabolic transfers. The series is only used for small values of `x`.
!
!### Reference
!  * R. A. Battin, "An Introduction to the Mathematics and Methods of
!    Astrodynamics (Revised Edition)", AIAA Education Series, 1999. p. 34.

    pure subroutine battin_series(x,f,df,d2f)

    implicit none

    real(wp),intent(in)  :: x
    real(wp),intent(out) :: f    !! function value
    real(wp),intent(out) :: df   !! first derivative
    real(wp),intent(out) :: d2f  !! second derivative

    integer,parameter :: max_iters = 1000  !! max number of terms in the series

    real(wp) :: c,t0,t1,t2
    integer  :: i

    f   = one
    df  = zero
    d2f = zero
    t0  = one   ! a(i)*x**i  (where a(i) is the series coefficient)
    t1  = zero  ! a(i)*x**(i-1)

    do i = 1, max_iters
        c   = (two+i)/(three_half+i)   ! a(i)/a(i-1)
        t2  = c*t1                     ! a(i)*x**(i-2)
        t1  = c*t0
        t0  = t1*x
        f   = f   + t0
        df  = df  + i*t1
        d2f = d2f + i*(i-1)*t2
        if (i>2 .and. i*i*abs(t2)<=epsilon(one)) exit
    end do

    end subroutine battin_series
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!
!  Compare the Lambert routines.

    subroutine lambert_test()

    use gooding_module,    only: pv3els
    use random_module,     only: get_random_number

    implicit none

    real(wp),parameter :: tol = 1.0e-11_wp

    real(wp),dimension(:,:),allocatable :: izzo_v1,izzo_v2
    real(wp),dimension(:,:),allocatable :: gooding_v1,gooding_v2
    real(wp),dimension(6)   :: rv1,rv2,pv,e
    integer                 :: imeth,icases,i,multi_revs,iway,n_cases
    real(wp)                :: tof,err1,err2
    logical                 :: long_way,status_ok
    character(len=100)      :: str
    real                    :: tstart, tend
    real(wp),dimension(3)   :: arora_v1,arora_v2
    real(wp),dimension(3)   :: mcelreath_v1,mcelreath_v2

    real(wp),dimension(6),parameter :: rv1_base = &
                                        [1e6_wp,1e6_wp,1e6_wp,10.0_wp,10.0_wp,10.0_wp]
    real(wp),dimension(6),parameter :: rv2_base = &
                                        [1e6_wp,1e6_wp,1e6_wp,10.0_wp,10.0_wp,10.0_wp]
    real(wp),parameter :: tof_base = 86400.0_wp  !sec
    real(wp),parameter :: mu = 3.986004362330e+05_wp

    !real(wp),parameter :: auora_tol      = 1.0e-14_wp   !  122946 cases/sec
    real(wp),parameter :: auora_tol       = 1.0e-9_wp    !! 203025 cases/sec
    integer,parameter  :: max_iterations = 100
    logical,parameter  :: shortperiod    = .true.   !! "solution 1" for mult-rev case.
    real(wp),parameter :: lu             = 1.0e5_wp

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' lambert_test'
    write(*,*) '---------------'
    write(*,*) ''

    write(*,*) ''
    write(*,*) '   Test 1'
    write(*,*) ''

    n_cases = 10
    multi_revs = 0  !1

    !reseed the random number generator:
    call random_seed()

    do icases=1,n_cases

        write(*,*) ''
        do i=1,6
            rv1(i) = get_random_number(-rv1_base(i),rv1_base(i))
        end do
        do i=1,6
            rv2(i) = get_random_number(-rv2_base(i),rv2_base(i))
        end do
        tof = get_random_number(1000.0_wp, tof_base)

        do iway=1,2    !short and long way

            long_way = (iway==1)

            do imeth=1,4    ![izzo, gooding, auora, mcelreath]

                !if (icases==1 .and. imeth==1 .and. iway==1) &
                !        write(*,'(*(A30,1X))') &
                !        'case',&
                !        'x1','y1','z1','vx1','vy1','vz1',&
                !        'x2','y2','z2','vx2','vy2','vz2','tof'
                !if (imeth==1) write(*,'(I30,1X,*(F30.6,1X))') icases, rv1, rv2, tof

                select case (imeth)
                case(1)
                    call solve_lambert_izzo(   rv1(1:3),rv2(1:3),tof,mu,long_way,&
                                                multi_revs,izzo_v1,izzo_v2,&
                                                status_ok)
                case(2)
                    call solve_lambert_gooding(rv1(1:3),rv2(1:3),tof,mu,long_way,&
                                                multi_revs,gooding_v1,gooding_v2,&
                                                status_ok)
                case(3)
                    call solve_lambert_arorarussell(rv1(1:3),rv2(1:3),tof,mu,lu,multi_revs,long_way,&
                                                            shortperiod,auora_tol,&
                                                            max_iterations,arora_v1,arora_v2)
                case(4)
                    call solve_lambert_mcelreath(rv1(1:3),rv2(1:3),tof,mu,multi_revs,long_way,.true.,&
                                                 mcelreath_v1,mcelreath_v2,status_ok)
                end select

            end do

            !results:
            if (size(izzo_v1,2)==size(gooding_v1,2)) then

                do i = 1, size(izzo_v1,2)

                    !orb. elements of transfer orbit:
                    pv = [rv1(1:3),gooding_v1(:,i)]
                    call pv3els(mu, pv, e)

                    err1 = norm2( izzo_v1(:,i) - gooding_v1(:,i) )
                    err2 = norm2( izzo_v2(:,i) - gooding_v2(:,i) )

                    if (err1>tol) then
                        str = '*****IZZO-GOODING ERROR*****'
                    else
                        str = '     IZZO-GOODING v1'
                    end if
                    write(*,'(I5,1X,E25.16,1X,E25.16,1X,E25.16,1X,A)')&
                                 icases, e(1:2), err1, trim(str)

                    if (err2>tol) then
                        str = '*****IZZO-GOODING ERROR*****'
                    else
                        str = '     IZZO-GOODING v2'
                    end if
                    write(*,'(I5,1X,E25.16,1X,E25.16,1X,E25.16,1X,A)')&
                                 icases, e(1:2), err2, trim(str)

                     err1 = norm2( arora_v1 - gooding_v1(:,i) )
                     err2 = norm2( arora_v2 - gooding_v2(:,i) )

                     if (err1>tol) then
                         str = '*****ARORA-GOODING ERROR*****'
                     else
                         str = '     ARORA-GOODING v1'
                     end if
                     write(*,'(I5,1X,E25.16,1X,E25.16,1X,E25.16,1X,A)')&
                                  icases, e(1:2), err1, trim(str)

                     if (err2>tol) then
                         str = '*****ARORA-GOODING ERROR*****'
                     else
                         str = '     ARORA-GOODING v2'
                     end if
                     write(*,'(I5,1X,E25.16,1X,E25.16,1X,E25.16,1X,A)')&
                                  icases, e(1:2), err2, trim(str)

                     err1 = norm2( mcelreath_v1 - gooding_v1(:,i) )
                     err2 = norm2( mcelreath_v2 - gooding_v2(:,i) )

                     if (err1>tol) then
                         str = '*****MCELREATH-GOODING ERROR*****'
                     else
                         str = '     MCELREATH-GOODING v1'
                     end if
                     write(*,'(I5,1X,E25.16,1X,E25.16,1X,E25.16,1X,A)')&
                                  icases, e(1:2), err1, trim(str)

                     if (err2>tol) then
                         str = '*****MCELREATH-GOODING ERROR*****'
                     else
                         str = '     MCELREATH-GOODING v2'
                     end if
                     write(*,'(I5,1X,E25.16,1X,E25.16,1X,E25.16,1X,A)')&
                                  icases, e(1:2), err2, trim(str)

                end do

            else
                write(*,*) icases, 'Error: arrays sizes are not the same'
                stop
            end if

        end do

    end do

    write(*,*) ''
    write(*,*) '   Test 2: Speed test'
    write(*,*) ''

    n_cases = 1000000

    do imeth=1,4    ![izzo, gooding, auora, mcelreath]

        !reseed the random number generator:
        call random_seed()

        call cpu_time(tstart)

        do icases=1,n_cases

            do i=1,6
                rv1(i) = get_random_number(-rv1_base(i),rv1_base(i))
            end do
            do i=1,6
                rv2(i) = get_random_number(-rv2_base(i),rv2_base(i))
            end do
            tof = get_random_number(1000.0_wp, tof_base)

            do iway=1,2    !short and long way

                long_way = (iway==1)

                select case (imeth)
                case(1)
                    call solve_lambert_izzo(   rv1(1:3),rv2(1:3),tof,mu,long_way,&
                                                multi_revs,izzo_v1,izzo_v2,&
                                                status_ok)
                case(2)
                    call solve_lambert_gooding(rv1(1:3),rv2(1:3),tof,mu,long_way,&
                                                multi_revs,gooding_v1,gooding_v2,&
                                                status_ok)
                case(3)
                    call solve_lambert_arorarussell(rv1(1:3),rv2(1:3),tof,mu,lu,multi_revs,long_way,&
                                                            shortperiod,auora_tol,&
                                                            max_iterations,arora_v1,arora_v2)
                case(4)
                    call solve_lambert_mcelreath(rv1(1:3),rv2(1:3),tof,mu,multi_revs,long_way,.true.,&
                                                 mcelreath_v1,mcelreath_v2,status_ok)
                end select

            end do

        end do

        call cpu_time(tend)
        select case (imeth)
        case(1)
            write(*,*) 'run time for Izzo   : ', tend-tstart, ' sec.  ', dble(n_cases)/(tend-tstart),' cases/sec'
        case(2)
            write(*,*) 'run time for Gooding: ', tend-tstart, ' sec.  ', dble(n_cases)/(tend-tstart),' cases/sec'
        case(3)
            write(*,*) 'run time for Arora  : ', tend-tstart, ' sec.  ', dble(n_cases)/(tend-tstart),' cases/sec'
        case(4)
            write(*,*) 'run time for McElreath: ', tend-tstart, ' sec.  ', dble(n_cases)/(tend-tstart),' cases/sec'
        end select
        write(*,*) ''

    end do

    end subroutine lambert_test
!*****************************************************************************************

    end module lambert_module
!*****************************************************************************************
