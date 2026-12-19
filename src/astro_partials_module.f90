!*****************************************************************************************
!>
!  Analytic partial derivatives for trajectory sensitivities (state transition
!  matrices): gravity gradients, and the time derivatives of the two-body rotating
!  frame transformation.
!
!  The routines are:
!
!  * [[pines_gravity]]: spherical harmonic gravity acceleration and its gradient
!    (the 3x3 matrix of second partials of the potential), with Pines' nonsingular
!    formulation. It uses the same unnormalized coefficient arrays as
!    [[geopotential_model_pines]] (`cnm`, `snm`), so it can be used with that class.
!  * [[pointmass_gravity_gradient]], [[third_body_gravity_gradient]].
!  * [[two_body_rotating_frame_matrices]]: the 6x6 inertial-to-rotating state
!    transformation of the [[two_body_rotating_frame]] (and its inverse),
!    and their exact time derivatives.
!
!### Pines' formulation
!
!  With \( r = |\mathbf{r}| \) and the direction cosines
!  \( \hat{\mathbf{s}} = \mathbf{r}/r = (s,t,u) \), the potential is
!
!  \( U = \sum_{n=0}^{N} \rho_n(r) \sum_{m=0}^{\min(n,M)} A_{n,m}(u)
!         \left[ C_{n,m} r_m(s,t) + S_{n,m} i_m(s,t) \right] \)
!
!  where \( \rho_n = (\mu/r)(R/r)^n \), \( A_{n,m} = d^m P_n / du^m \) are the derived
!  Legendre functions, and \( r_m + i\, i_m = (s + i t)^m \). Every term is a
!  polynomial in \( s,t,u \), so there are no singularities (e.g., at the poles).
!
!  Treating \( U \) as a function of \( r \) and of \( \hat{\mathbf{s}} \) (as
!  independent variables), with \( \mathbf{g} = \partial U/\partial \hat{\mathbf{s}} \),
!  \( G = \partial^2 U/\partial \hat{\mathbf{s}}^2 \) and the projection
!  \( P = I - \hat{\mathbf{s}}\hat{\mathbf{s}}^T \)
!  (since \( \partial \hat{\mathbf{s}}/\partial \mathbf{r} = P/r \)):
!
!  \( \mathbf{a} = U_r \hat{\mathbf{s}} + \frac{1}{r} P \mathbf{g} \)
!
!  \( \frac{\partial \mathbf{a}}{\partial \mathbf{r}} =
!     U_{rr} \hat{\mathbf{s}}\hat{\mathbf{s}}^T
!   + \frac{1}{r}\left( P \mathbf{g}_r \hat{\mathbf{s}}^T + \hat{\mathbf{s}} \mathbf{g}_r^T P \right)
!   + \frac{U_r}{r} P
!   + \frac{1}{r^2}\left[ P G P - \left( P \mathbf{g} \hat{\mathbf{s}}^T + \hat{\mathbf{s}} \mathbf{g}^T P \right)
!                         - (\hat{\mathbf{s}}\cdot\mathbf{g}) P \right] \)
!
!### References
!  * S. Pines, "Uniform Representation of the Gravitational Potential and its
!    Derivatives", AIAA Journal, Vol. 11, No. 11, 1973, pp. 1508-1511.
!  * J. L. Spencer, "Pines' Nonsingular Gravitational Potential Derivation,
!    Description and Implementation", NASA CR-147478, 1976.
!
!### See also
!  * [[geopotential_module]]
!  * [[gravity_module]]
!  * [[transformation_module]]
!
!### History
!  * Originally from the [Halo](https://github.com/jacobwilliams/halo) project.

    module astro_partials_module

    use kind_module,            only: wp
    use numbers_module,         only: zero,one,two,three,identity_3x3
    use vector_module,          only: unit,cross,uhat_dot,cross_matrix,outer_product
    use relative_motion_module, only: from_ijk_to_rsw

    implicit none

    private

    public :: pines_gravity
    public :: pointmass_gravity_gradient
    public :: third_body_gravity_gradient
    public :: two_body_rotating_frame_matrices

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  Spherical harmonic gravity acceleration, and optionally its gradient
!  \( \partial \mathbf{a} / \partial \mathbf{r} \), with Pines' formulation
!  (see the module documentation). Includes the central (point mass) term.
!
!  The coefficients are unnormalized, as stored by
!  [[geopotential_model_pines]] (`cnm(n,m)`, `snm(n,m)`, for `n>=1`, `m>=0`;
!  degree 1 is ignored, as in [[gravpot]]). The degree and order can be less
!  than those of the coefficient arrays.
!
!  If only the acceleration is needed, then [[geopotential_model_pines]] can also
!  be used (but note that it ignores the order). Here, the acceleration comes
!  from the same sums that are needed for the gradient.
!
!  All vectors are in the body-fixed frame of the coefficients.

    pure subroutine pines_gravity(r,nmax,mmax,re,mu,cnm,snm,acc,grad)

    implicit none

    real(wp),dimension(3),intent(in)             :: r     !! position vector [km]
    integer,intent(in)                           :: nmax  !! degree to use (>=0)
    integer,intent(in)                           :: mmax  !! order to use (0 to `nmax`)
    real(wp),intent(in)                          :: re    !! body reference radius [km]
    real(wp),intent(in)                          :: mu    !! body gravitational parameter [km^3/s^2]
    real(wp),dimension(:,0:),intent(in)          :: cnm   !! unnormalized C coefficients `cnm(n,m)`
    real(wp),dimension(:,0:),intent(in)          :: snm   !! unnormalized S coefficients `snm(n,m)`
    real(wp),dimension(3),intent(out)            :: acc   !! acceleration [km/s^2]
    real(wp),dimension(3,3),intent(out),optional :: grad  !! gravity gradient \( \partial \mathbf{a}/\partial \mathbf{r} \) [1/s^2]

    real(wp),dimension(0:nmax,0:nmax+2) :: a  !! derived Legendre functions A(n,m) = d^m P_n / du^m
    real(wp),dimension(0:nmax) :: rm, im  !! real and imaginary parts of (s + i t)^m
    real(wp),dimension(3) :: shat  !! direction cosines (s,t,u)
    real(wp),dimension(3) :: g     !! dU/dshat
    real(wp),dimension(3) :: gr    !! d2U/dshat dr
    real(wp),dimension(3,3) :: gss !! d2U/dshat2
    real(wp),dimension(3) :: bn_g     !! gradient of B_n w.r.t. shat
    real(wp),dimension(3,3) :: bn_h   !! Hessian of B_n w.r.t. shat
    real(wp),dimension(3,3) :: ss  !! shat*shat^T
    real(wp),dimension(3,3) :: p   !! projection I - shat*shat^T
    real(wp),dimension(3) :: pg, pgr
    real(wp) :: rmag, rinv, s, t, u
    real(wp) :: ur, urr  !! dU/dr, d2U/dr2
    real(wp) :: rho, rho1, rho2  !! rho_n and its first and second derivatives w.r.t. r
    real(wp) :: bn  !! B_n = sum_m A(n,m) D(n,m)
    real(wp) :: c, sn  !! C(n,m), S(n,m)
    real(wp) :: d, ds, dt, dss, dst  !! D(n,m) = C r_m + S i_m, and its derivatives w.r.t. s and t
    real(wp) :: sg  !! shat . g
    integer :: n, m, mtop, i, j
    logical :: need_grad

    need_grad = present(grad)

    rmag = norm2(r)
    rinv = one / rmag
    shat = r * rinv
    s = shat(1)
    t = shat(2)
    u = shat(3)

    ! derived Legendre functions A(n,m) (zero for m > n):
    a = zero
    a(0,0) = one
    if (nmax >= 1) then
        a(1,0) = u
        a(1,1) = one
    end if
    do n = 2, nmax
        do m = 0, n-1
            ! recursion in n for a fixed m. [the ones that mix
            ! orders are not stable for high degrees]
            a(n,m) = (real(2*n-1,wp)*u*a(n-1,m) - real(n+m-1,wp)*a(n-2,m)) / real(n-m,wp)
        end do
        a(n,n) = real(2*n-1,wp)*a(n-1,n-1)
    end do

    ! (s + i t)^m:
    rm(0) = one
    im(0) = zero
    do m = 1, nmax
        rm(m) = s*rm(m-1) - t*im(m-1)
        im(m) = s*im(m-1) + t*rm(m-1)
    end do

    ! accumulate U_r, U_rr, g, g_r, G_ss:
    ur  = zero
    urr = zero
    g   = zero
    gr  = zero
    gss = zero
    rho = mu * rinv  ! rho_0
    do n = 0, nmax

        if (n == 1) then  ! degree 1 is zero (center of mass at the origin)
            rho = rho * re * rinv
            cycle
        end if

        rho1 = -real(n+1,wp) * rho * rinv
        rho2 =  real((n+1)*(n+2),wp) * rho * rinv * rinv

        bn   = zero
        bn_g = zero
        bn_h = zero
        if (n == 0) then
            bn = one  ! the central term (C00 = 1)
        else
            mtop = min(n, mmax)
            do m = 0, mtop
                c  = cnm(n,m)
                sn = snm(n,m)
                d = c*rm(m) + sn*im(m)
                if (m >= 1) then
                    ds = real(m,wp) * (c*rm(m-1) + sn*im(m-1))
                    dt = real(m,wp) * (sn*rm(m-1) - c*im(m-1))
                else
                    ds = zero
                    dt = zero
                end if
                bn = bn + a(n,m)*d
                bn_g(1) = bn_g(1) + a(n,m)*ds
                bn_g(2) = bn_g(2) + a(n,m)*dt
                bn_g(3) = bn_g(3) + a(n,m+1)*d
                if (need_grad) then
                    if (m >= 2) then
                        dss = real(m*(m-1),wp) * (c*rm(m-2) + sn*im(m-2))
                        dst = real(m*(m-1),wp) * (sn*rm(m-2) - c*im(m-2))
                    else
                        dss = zero
                        dst = zero
                    end if
                    bn_h(1,1) = bn_h(1,1) + a(n,m)*dss
                    bn_h(1,2) = bn_h(1,2) + a(n,m)*dst
                    bn_h(2,2) = bn_h(2,2) - a(n,m)*dss  ! (D_tt = -D_ss)
                    bn_h(1,3) = bn_h(1,3) + a(n,m+1)*ds
                    bn_h(2,3) = bn_h(2,3) + a(n,m+1)*dt
                    bn_h(3,3) = bn_h(3,3) + a(n,m+2)*d
                end if
            end do
        end if

        ur  = ur  + rho1*bn
        urr = urr + rho2*bn
        g   = g   + rho*bn_g
        gr  = gr  + rho1*bn_g
        if (need_grad) gss = gss + rho*bn_h

        rho = rho * re * rinv  ! rho_{n+1}

    end do

    ! acceleration:
    sg  = dot_product(shat, g)
    pg  = g - sg*shat
    acc = ur*shat + rinv*pg

    if (need_grad) then
        gss(2,1) = gss(1,2)
        gss(3,1) = gss(1,3)
        gss(3,2) = gss(2,3)
        ss = outer_product(shat,shat)
        p  = identity_3x3 - ss
        pgr = gr - dot_product(shat,gr)*shat
        grad = urr*ss &
             + rinv*(outer_product(pgr,shat) + outer_product(shat,pgr)) &
             + (ur*rinv)*p &
             + (rinv*rinv)*( matmul(p,matmul(gss,p)) - (outer_product(pg,shat) + outer_product(shat,pg)) - sg*p )
        ! symmetrize (it is symmetric analytically):
        do j = 1, 3
            do i = j+1, 3
                grad(i,j) = 0.5_wp*(grad(i,j) + grad(j,i))
                grad(j,i) = grad(i,j)
            end do
        end do
    end if

    end subroutine pines_gravity
!*****************************************************************************************

!*****************************************************************************************
!>
!  Gravity gradient of a point mass at the origin:
!  \( \partial \mathbf{a}/\partial \mathbf{r} = \frac{\mu}{r^3}(3\hat{\mathbf{r}}\hat{\mathbf{r}}^T - I) \).

    pure function pointmass_gravity_gradient(r,mu) result(grad)

    implicit none

    real(wp),dimension(3),intent(in) :: r   !! position vector [km]
    real(wp),intent(in)              :: mu  !! gravitational parameter [km^3/s^2]
    real(wp),dimension(3,3)          :: grad

    real(wp) :: rmag  !! position vector magnitude [km]
    real(wp),dimension(3) :: rhat  !! position unit vector

    rmag = norm2(r)
    rhat = unit(r)
    grad = (mu/rmag**3) * (three*outer_product(rhat,rhat) - identity_3x3)

    end function pointmass_gravity_gradient
!*****************************************************************************************

!*****************************************************************************************
!>
!  Gradient of the third-body acceleration
!  \( \mathbf{a} = \mu \left( \frac{\mathbf{d}}{|\mathbf{d}|^3} - \frac{\mathbf{r}_b}{|\mathbf{r}_b|^3} \right) \),
!  \( \mathbf{d} = \mathbf{r}_b - \mathbf{r} \), with respect to the spacecraft position
!  \( \mathbf{r} \) (the indirect term does not depend on it):
!  \( \frac{\mu}{|\mathbf{d}|^3}(3\hat{\mathbf{d}}\hat{\mathbf{d}}^T - I) \).
!  This is the gradient of both [[third_body_gravity]] and [[third_body_gravity_alt]]
!  (which are different forms of the same function).

    pure function third_body_gravity_gradient(r,rb,mu) result(grad)

    implicit none

    real(wp),dimension(3),intent(in) :: r   !! spacecraft position vector [km]
    real(wp),dimension(3),intent(in) :: rb  !! third-body position vector [km]
    real(wp),intent(in)              :: mu  !! third-body gravitational parameter [km^3/s^2]
    real(wp),dimension(3,3)          :: grad

    grad = pointmass_gravity_gradient(r-rb,mu)  ! (a function of r - rb only)

    end function third_body_gravity_gradient
!*****************************************************************************************

!*****************************************************************************************
!>
!  The 6x6 state transformations of a two-body rotating frame (as defined by the
!  [[two_body_rotating_frame]]), and their exact time derivatives.
!
!  The frame's axes are \( \hat{\mathbf{x}} = \mathbf{r}/r \),
!  \( \hat{\mathbf{z}} = \mathbf{h}/h \) (\( \mathbf{h} = \mathbf{r}\times\mathbf{v} \)),
!  \( \hat{\mathbf{y}} = \hat{\mathbf{z}}\times\hat{\mathbf{x}} \), where
!  \( \mathbf{r},\mathbf{v} \) is the secondary body's state w.r.t. the primary body.
!  This is the same as the RSW frame of the secondary body (see [[from_ijk_to_rsw]]).
!  With \( C \) the matrix whose rows are the axes, and (as in [[two_body_rotating_frame]])
!  \( \dot{C}_f = -C[\boldsymbol{\omega}\times] \), \( \boldsymbol{\omega} = \mathbf{h}/r^2 \):
!
!  * inertial to rotating: \( M = \begin{bmatrix} C & 0 \\ \dot{C}_f & C \end{bmatrix} \),
!  * rotating to inertial: \( N = M^{-1} = \begin{bmatrix} C^T & 0 \\ \dot{C}_f^T & C^T \end{bmatrix} \).
!
!  (Both frames are assumed to have the same origin.) The time derivatives of
!  \( M \) and \( N \) are computed exactly from the time derivatives of
!  \( \mathbf{r} \) and \( \mathbf{v} \) (`rdot`, `vdot`). These are separate inputs since,
!  for an interpolated ephemeris, `rdot` may not be exactly the same as `rv(4:6)`.
!
!@note \( \dot{C}_f \) uses the usual convention for the angular velocity of this frame,
!      which does not include the rotation of the orbit plane, so it is not exactly
!      \( dC/dt \). The derivatives here are of the transformation as it is actually defined.

    pure subroutine two_body_rotating_frame_matrices(rv,rdot,vdot,m,mdot,n,ndot)

    implicit none

    real(wp),dimension(6),intent(in)  :: rv    !! state of the secondary w.r.t. the primary [km, km/s]
    real(wp),dimension(3),intent(in)  :: rdot  !! time derivative of `rv(1:3)` [km/s]
    real(wp),dimension(3),intent(in)  :: vdot  !! time derivative of `rv(4:6)` [km/s^2]
    real(wp),dimension(6,6),intent(out),optional :: m     !! inertial to rotating
    real(wp),dimension(6,6),intent(out),optional :: mdot  !! dM/dt [1/s]
    real(wp),dimension(6,6),intent(out),optional :: n     !! rotating to inertial
    real(wp),dimension(6,6),intent(out),optional :: ndot  !! dN/dt [1/s]

    real(wp),dimension(3) :: r, v, h, hdot, xhat, zhat, xhatd, zhatd, w, wdot
    real(wp),dimension(3,3) :: c    !! inertial to rotating rotation matrix
    real(wp),dimension(3,3) :: cd   !! dC/dt
    real(wp),dimension(3,3) :: cf   !! the frame's "cdot"
    real(wp),dimension(3,3) :: cfd  !! d(cf)/dt
    real(wp) :: r2  !! square of the distance between the bodies

    r = rv(1:3)
    v = rv(4:6)

    ! without an acceleration input, the orbit plane is fixed, so this `cdot` is the
    ! same as the one used for the two_body_rotating_frame. [mu is not used]
    call from_ijk_to_rsw(zero,r,v,c=c,cdot=cf)

    if (present(mdot) .or. present(ndot)) then

        r2   = dot_product(r,r)
        h    = cross(r,v)
        hdot = cross(rdot,v) + cross(r,vdot)

        xhat  = c(1,:)
        zhat  = c(3,:)
        xhatd = uhat_dot(r,rdot)
        zhatd = uhat_dot(h,hdot)
        cd(1,:) = xhatd
        cd(2,:) = cross(zhatd,xhat) + cross(zhat,xhatd)
        cd(3,:) = zhatd

        ! cf = -c*[w x], where w = h/r**2
        w    = h / r2
        wdot = hdot/r2 - two*h*dot_product(r,rdot)/r2**2
        cfd  = -matmul(cd, cross_matrix(w)) - matmul(c, cross_matrix(wdot))

    end if

    if (present(m)) then
        m = zero
        m(1:3,1:3) = c
        m(4:6,1:3) = cf
        m(4:6,4:6) = c
    end if
    if (present(mdot)) then
        mdot = zero
        mdot(1:3,1:3) = cd
        mdot(4:6,1:3) = cfd
        mdot(4:6,4:6) = cd
    end if
    if (present(n)) then
        n = zero
        n(1:3,1:3) = transpose(c)
        n(4:6,1:3) = transpose(cf)
        n(4:6,4:6) = transpose(c)
    end if
    if (present(ndot)) then
        ndot = zero
        ndot(1:3,1:3) = transpose(cd)
        ndot(4:6,1:3) = transpose(cfd)
        ndot(4:6,4:6) = transpose(cd)
    end if

    end subroutine two_body_rotating_frame_matrices
!*****************************************************************************************

!*****************************************************************************************
    end module astro_partials_module
!*****************************************************************************************
