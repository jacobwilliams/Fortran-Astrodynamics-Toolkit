!*****************************************************************************************
!>
!  Gravity model
!
!### See also
!  * [[geopotential_module]]

    module gravity_module

    use kind_module
    use numbers_module
    use vector_module,   only: outer_product
    use iso_fortran_env, only: output_unit

    implicit none

    private

    public :: third_body_gravity
    public :: third_body_gravity_alt
    public :: gravity_j2_j3_j4
    public :: relativistic_acceleration

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  Third-body (pointmass) gravitational acceleration.

    subroutine third_body_gravity(r,rb,mu,acc)

    implicit none

    real(wp),dimension(3),intent(in)  :: r   !! satellite position vector [km]
    real(wp),dimension(3),intent(in)  :: rb  !! third-body position vector [km]
    real(wp),intent(in)               :: mu  !! third-body gravitational parameter [km^3/s^2]
    real(wp),dimension(3),intent(out) :: acc !! gravity acceleration vector [km/s^2]

    real(wp),dimension(3) :: r_sc_b  !! vector from third-body to spacecraft [km]
    real(wp) :: rb_mag               !! distance between origin and third-body [km]
    real(wp) :: r_sc_b_mag           !! distance between spacecraft and third-body [km]

    r_sc_b     = rb - r
    r_sc_b_mag = norm2(r_sc_b)
    rb_mag     = norm2(rb)
    acc        = (mu/r_sc_b_mag**3)*r_sc_b - (mu/rb_mag**3)*rb

    end subroutine third_body_gravity
!*****************************************************************************************

!*****************************************************************************************
!>
!  Third-body (pointmass) gravitational acceleration (alternate Battin formulation).
!  See Equation 8.61 in Battin.

    subroutine third_body_gravity_alt(r,rb,mu,acc)

    real(wp),dimension(3),intent(in)  :: r   !! satellite position vector [km]
    real(wp),dimension(3),intent(in)  :: rb  !! third-body position vector [km]
    real(wp),intent(in)               :: mu  !! third-body gravitational parameter [km^3/s^2]
    real(wp),dimension(3),intent(out) :: acc !! gravity acceleration vector [km/s^2]

    real(wp) :: rb2, q, f, tmp

    rb2  = dot_product(rb,rb)
    q    = dot_product(r,r-two*rb)/rb2
    tmp  = (one+q)**1.5_wp
    f    = q*(three+three*q+q*q)/(one+tmp)
    acc  = -mu*(r+f*rb)/tmp/rb2**1.5_wp

    end subroutine third_body_gravity_alt
!*****************************************************************************************

!*****************************************************************************************
!>
!  Gravitational acceleration due to simplified spherical harmonic
!  expansion (only the J2-J4 terms are used).
!
!### Reference
!  * http://www.ni.com/pdf/manuals/370762a.pdf

    subroutine gravity_j2_j3_j4(r,mu,req,j2,j3,j4,acc)

    implicit none

    real(wp),dimension(3),intent(in)  :: r   !! satellite position vector [km]
    real(wp),intent(in)               :: mu  !! central body gravitational parameter [km^3/s^2]
    real(wp),intent(in)               :: req !! body equatorial radius [km]
    real(wp),intent(in)               :: j2  !! j2 coefficient
    real(wp),intent(in)               :: j3  !! j3 coefficient
    real(wp),intent(in)               :: j4  !! j4 coefficient
    real(wp),dimension(3),intent(out) :: acc !! gravity acceleration vector [km/s^2]

    real(wp) :: mmor3,reqor,reqor2,reqor3,reqor4,&
                rmag,rmag2,rmag3,rzor,rzor2,rzor3,rzor4,c,d

    rmag2 = dot_product(r,r)
    rmag  = sqrt(rmag2)

    if (rmag==zero) then

        write(output_unit,'(A)') 'Error in gravity_j2_j3_j4: spacecraft at center of body.'
        acc = zero

    else

        rmag3  = rmag*rmag2
        mmor3  = -mu/rmag3
        reqor  = req/rmag
        reqor2 = reqor*reqor
        reqor3 = reqor2*reqor
        reqor4 = reqor3*reqor
        rzor   = r(3)/rmag
        rzor2  = rzor*rzor
        rzor3  = rzor2*rzor
        rzor4  = rzor3*rzor

        c = mmor3 * (1.0_wp - 1.5_wp*J2*reqor2*(5.0_wp*rzor2-1.0_wp) + &
                     2.5_wp*J3*reqor3*(3.0_wp*rzor-7.0_wp*rzor3) - &
                     0.625_wp*J4*reqor4*(3.0_wp-42.0_wp*rzor2+63.0_wp*rzor4))
        d = mmor3 * (r(3) + 1.5_wp*J2*reqor2*(3.0_wp-5.0_wp*rzor2)*r(3) + &
                   0.5_wp*J3*reqor3*(30.0_wp*rzor*r(3)-35.0_wp*rzor3*r(3)-3.0_wp*rmag) - &
                   0.625_wp*J4*reqor4*(15.0_wp-70.0_wp*rzor2+63.0_wp*rzor4)*r(3))

        acc(1) = c * r(1)
        acc(2) = c * r(2)
        acc(3) = d

    end if

    end subroutine gravity_J2_J3_J4
!*****************************************************************************************

!*****************************************************************************************
!>
!  Relativistic correction to the point mass gravitational acceleration
!  (the Schwarzschild term of the post-Newtonian equations of motion):
!
!  $$ \mathbf{a} = \frac{\mu}{c^2 r^3} \left[ \left( \frac{4 \mu}{r} - v^2 \right) \mathbf{r} +
!     4 (\mathbf{r} \cdot \mathbf{v}) \mathbf{v} \right] $$
!
!  and, optionally, its partial derivatives:
!
!  $$ \frac{\partial \mathbf{a}}{\partial \mathbf{r}} =
!     \frac{\mu}{c^2 r^3} \left[ \left( \frac{4 \mu}{r} - v^2 \right) \mathbf{I} -
!     \frac{4 \mu}{r^3} \mathbf{r} \mathbf{r}^T + 4 \mathbf{v} \mathbf{v}^T \right] -
!     \frac{3}{r^2} \mathbf{a} \mathbf{r}^T $$
!
!  $$ \frac{\partial \mathbf{a}}{\partial \mathbf{v}} =
!     \frac{\mu}{c^2 r^3} \left[ 4 \mathbf{v} \mathbf{r}^T - 2 \mathbf{r} \mathbf{v}^T +
!     4 (\mathbf{r} \cdot \mathbf{v}) \mathbf{I} \right] $$
!
!  This is for general relativity (the PPN parameters \( \beta \) and \( \gamma \) are 1).
!  It is to be added to the Newtonian acceleration. The main effect
!  is a precession of the periapsis by \( 6 \pi \mu / (c^2 a (1-e^2)) \) per revolution.
!
!@note The smaller effects of the rotation of the central body (Lense-Thirring)
!      and its motion around the Sun (de Sitter) are not included.
!
!### Reference
!  * G. Petit and B. Luzum (eds.), "IERS Conventions (2010)", IERS Technical Note 36,
!    Section 10.3 (the first term of Equation 10.12).

    pure subroutine relativistic_acceleration(r,v,mu,acc,dadr,dadv)

    implicit none

    real(wp),dimension(3),intent(in)  :: r   !! position vector w.r.t. the body [km]
    real(wp),dimension(3),intent(in)  :: v   !! velocity vector w.r.t. the body (inertial) [km/s]
    real(wp),intent(in)               :: mu  !! gravitational parameter of the body [km^3/s^2]
    real(wp),dimension(3),intent(out) :: acc !! relativistic acceleration vector [km/s^2]
    real(wp),dimension(3,3),intent(out),optional :: dadr !! partial of `acc` w.r.t. `r` [1/s^2]
    real(wp),dimension(3,3),intent(out),optional :: dadv !! partial of `acc` w.r.t. `v` [1/s]

    real(wp) :: r2    !! square of the position magnitude [km^2]
    real(wp) :: rmag  !! position magnitude [km]
    real(wp) :: rdotv !! dot product of `r` and `v` [km^2/s]
    real(wp) :: k     !! common factor [1/km^2]
    real(wp) :: f     !! coefficient of `r` [km^2/s^2]

    r2    = dot_product(r,r)
    rmag  = sqrt(r2)
    rdotv = dot_product(r,v)
    k     = mu / (c_light**2 * rmag * r2)
    f     = four*mu/rmag - dot_product(v,v)

    acc = k * (f*r + four*rdotv*v)

    if (present(dadr)) dadr = k * (f*identity_3x3 - (four*mu/(rmag*r2))*outer_product(r,r) + &
                                   four*outer_product(v,v)) - (three/r2)*outer_product(acc,r)
    if (present(dadv)) dadv = k * (four*outer_product(v,r) - two*outer_product(r,v) + &
                                   four*rdotv*identity_3x3)

    end subroutine relativistic_acceleration
!*****************************************************************************************

!*****************************************************************************************
    end module gravity_module
!*****************************************************************************************
