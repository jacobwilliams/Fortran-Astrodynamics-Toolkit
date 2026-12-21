!*****************************************************************************************
!>
!  Drag model

    module drag_module

    use kind_module
    use numbers_module, only: zero,identity_3x3
    use vector_module,  only: outer_product

    implicit none

    private

    public :: drag_acceleration
    public :: exponential_atmosphere

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  Acceleration due to atmospheric drag:
!
!  $$ \mathbf{a} = -\frac{1}{2} \rho \frac{C_d A}{m} |\mathbf{v}_{rel}| \mathbf{v}_{rel} $$
!
!  and, optionally, the partial derivatives with respect to the relative velocity and the density:
!
!  $$ \frac{\partial \mathbf{a}}{\partial \mathbf{v}_{rel}} =
!     -\frac{1}{2} \rho \frac{C_d A}{m} \left( |\mathbf{v}_{rel}| \mathbf{I} +
!     \frac{\mathbf{v}_{rel} \mathbf{v}_{rel}^T}{|\mathbf{v}_{rel}|} \right), \quad
!     \frac{\partial \mathbf{a}}{\partial \rho} =
!     -\frac{1}{2} \frac{C_d A}{m} |\mathbf{v}_{rel}| \mathbf{v}_{rel} $$

    pure subroutine drag_acceleration(vrel,cd,area,m,rho,acc,dadv,dadrho)

    implicit none

    real(wp),dimension(3),intent(in)  :: vrel   !! velocity relative to the atmosphere [km/s]
    real(wp),intent(in)               :: cd     !! spacecraft drag coefficient [--]
    real(wp),intent(in)               :: area   !! cross-section area [km^2]
    real(wp),intent(in)               :: m      !! spacecraft mass [kg]
    real(wp),intent(in)               :: rho    !! atmospheric density [kg/km^3]
    real(wp),dimension(3),intent(out) :: acc    !! drag acceleration vector [km/s^2]
    real(wp),dimension(3,3),intent(out),optional :: dadv !! partial of `acc` w.r.t. `vrel` [1/s]
    real(wp),dimension(3),intent(out),optional :: dadrho !! partial of `acc` w.r.t. `rho` [(km/s^2)/(kg/km^3)]

    real(wp) :: vrel_mag  !! magnitude of the relative velocity [km/s]
    real(wp) :: k         !! ballistic factor [km^2/kg]

    vrel_mag = norm2(vrel)

    acc = - (0.5_wp * rho * cd * area * vrel_mag / m) * vrel

    k = 0.5_wp * cd * area / m
    if (present(dadv)) then
        dadv = zero
        if (vrel_mag>zero) dadv = -(rho * k) * (vrel_mag*identity_3x3 + outer_product(vrel,vrel)/vrel_mag)
    end if
    if (present(dadrho)) dadrho = -(k * vrel_mag) * vrel

    end subroutine drag_acceleration
!*****************************************************************************************

!*****************************************************************************************
!>
!  Atmospheric density from a basic exponential model:
!
!  $$ \rho = \rho_0 \, e^{-(h-h_0)/H} $$
!
!  and, optionally, the partial derivative with respect to altitude:
!
!  $$ \frac{\partial \rho}{\partial h} = -\frac{\rho}{H} $$
!
!  The density output can be used in [[drag_acceleration]].
!
!### Example
!  * For the Earth, near 400 km altitude (see Table 8-4 in the reference):
!    `call exponential_atmosphere(h, 3.725e-3_wp, 400.0_wp, 58.515_wp, rho)`
!
!### Reference
!  * D.A. Vallado, "Fundamentals of Astrodynamics and Applications", Section 8.6.2.
!
!@note 1 kg/m^3 is 1.0e9 kg/km^3.
!
!@note The scale height is constant, so this is only accurate
!      for altitudes close to the reference altitude.

    pure elemental subroutine exponential_atmosphere(h,rho0,h0,scale_height,rho,drho_dh)

    implicit none

    real(wp),intent(in)           :: h             !! altitude [km]
    real(wp),intent(in)           :: rho0          !! density at the reference altitude [kg/km^3]
    real(wp),intent(in)           :: h0            !! reference altitude [km]
    real(wp),intent(in)           :: scale_height  !! scale height \(H\) (must be >0) [km]
    real(wp),intent(out)          :: rho           !! atmospheric density [kg/km^3]
    real(wp),intent(out),optional :: drho_dh       !! partial of `rho` w.r.t. `h` [kg/km^4]

    rho = rho0 * exp(-(h-h0)/scale_height)
    if (present(drho_dh)) drho_dh = -rho / scale_height

    end subroutine exponential_atmosphere
!*****************************************************************************************

!*****************************************************************************************
    end module drag_module
!*****************************************************************************************
