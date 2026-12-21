!*****************************************************************************************
!> author: Jacob Williams
!
!  IAU orientation models for the Earth and planets.
!
!# See also
!  1. NAIF SPICE pck.html documentation
!  2. "Report of the IAU Working Group on Cartographic Coordinates
!     and Rotational Elements: 2009", Celestial Mechanics and
!     Dynamical Astronomy, February 2011, Vol 109, Issue 2, p 101-135.
!
!@note Only the Earth and Moon are currently available.
!
!@todo Use a class to provide access to the different models

    module iau_orientation_module

    use kind_module
    use numbers_module
    use conversion_module

    implicit none

    private

    public :: iau_rotation_matrix      !base routine
    public :: iau_rotation_matrix_dot  !base routine
    public :: iau_rotation_matrix_ddot !base routine
    public :: icrf_to_iau_earth
    public :: icrf_to_iau_earth_dot
    public :: icrf_to_iau_earth_ddot
    public :: icrf_to_iau_moon
    public :: icrf_to_iau_moon_dot
    public :: icrf_to_iau_moon_ddot

    !test routines:
    public :: iau_test

    contains
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!  date: 2/3/2015
!
!  Returns the rotation matrix for a coordinate transformation from
!  the International Celestial Reference Frame (ICRF) frame to the
!  IAU rotating frame associated with a body.
!  The IAU orientation models use three Euler angles to describe
!  the pole and prime meridian location (ra, dec, and w).

    pure function iau_rotation_matrix(w,dec,ra) result(rotmat)

    use vector_module, only: rotation_matrix,x_axis,y_axis,z_axis

    implicit none

    real(wp),intent(in)     :: w         !! prime meridian location [rad]
    real(wp),intent(in)     :: dec       !! declination of the pole [rad]
    real(wp),intent(in)     :: ra        !! right ascension of the pole [rad]
    real(wp),dimension(3,3) :: rotmat    !! the rotation matrix

    real(wp),parameter :: pi2 = pi / two

    real(wp),dimension(3,3) :: tmp

    !it is a 3-1-3 rotation:
    tmp    = matmul( rotation_matrix(x_axis,pi2-dec), rotation_matrix(z_axis,pi2+ra) )
    rotmat = matmul( rotation_matrix(z_axis,w), tmp )

    end function iau_rotation_matrix
!*****************************************************************************************

!*****************************************************************************************
!>
!  Time derivative of the rotation matrix from [[iau_rotation_matrix]].

    pure function iau_rotation_matrix_dot(w,dec,ra,wdot,decdot,radot) result(rotmatdot)

    use vector_module, only: rotation_matrix,rotation_matrix_dot,x_axis,z_axis

    implicit none

    real(wp),intent(in)     :: w         !! prime meridian location [rad]
    real(wp),intent(in)     :: dec       !! declination of the pole [rad]
    real(wp),intent(in)     :: ra        !! right ascension of the pole [rad]
    real(wp),intent(in)     :: wdot      !! time derivative of `w` [rad/s]
    real(wp),intent(in)     :: decdot    !! time derivative of `dec` [rad/s]
    real(wp),intent(in)     :: radot     !! time derivative of `ra` [rad/s]
    real(wp),dimension(3,3) :: rotmatdot !! time derivative of the rotation matrix [1/s]

    real(wp),parameter :: pi2 = pi / two

    real(wp),dimension(3,3) :: rw,rdec,rra

    rw   = rotation_matrix(z_axis,w)
    rdec = rotation_matrix(x_axis,pi2-dec)
    rra  = rotation_matrix(z_axis,pi2+ra)

    rotmatdot = matmul( rotation_matrix_dot(z_axis,w,wdot), matmul(rdec,rra) ) + &
                matmul( rw, matmul(rotation_matrix_dot(x_axis,pi2-dec,-decdot), rra) ) + &
                matmul( rw, matmul(rdec, rotation_matrix_dot(z_axis,pi2+ra,radot)) )

    end function iau_rotation_matrix_dot
!*****************************************************************************************

!*****************************************************************************************
!>
!  Second time derivative of the rotation matrix from [[iau_rotation_matrix]].

    pure function iau_rotation_matrix_ddot(w,dec,ra,wdot,decdot,radot,&
                                           wddot,decddot,raddot) result(rotmatddot)

    use vector_module, only: rotation_matrix,rotation_matrix_dot,rotation_matrix_ddot,x_axis,z_axis

    implicit none

    real(wp),intent(in)     :: w          !! prime meridian location [rad]
    real(wp),intent(in)     :: dec        !! declination of the pole [rad]
    real(wp),intent(in)     :: ra         !! right ascension of the pole [rad]
    real(wp),intent(in)     :: wdot       !! time derivative of `w` [rad/s]
    real(wp),intent(in)     :: decdot     !! time derivative of `dec` [rad/s]
    real(wp),intent(in)     :: radot      !! time derivative of `ra` [rad/s]
    real(wp),intent(in)     :: wddot      !! second time derivative of `w` [rad/s^2]
    real(wp),intent(in)     :: decddot    !! second time derivative of `dec` [rad/s^2]
    real(wp),intent(in)     :: raddot     !! second time derivative of `ra` [rad/s^2]
    real(wp),dimension(3,3) :: rotmatddot !! second time derivative of the rotation matrix [1/s^2]

    real(wp),parameter :: pi2 = pi / two

    real(wp),dimension(3,3) :: a,b,c       !! the three rotations (`a*b*c`)
    real(wp),dimension(3,3) :: ad,bd,cd    !! their first derivatives
    real(wp),dimension(3,3) :: add,bdd,cdd !! their second derivatives

    a   = rotation_matrix(z_axis,w)
    b   = rotation_matrix(x_axis,pi2-dec)
    c   = rotation_matrix(z_axis,pi2+ra)
    ad  = rotation_matrix_dot(z_axis,w,wdot)
    bd  = rotation_matrix_dot(x_axis,pi2-dec,-decdot)
    cd  = rotation_matrix_dot(z_axis,pi2+ra,radot)
    add = rotation_matrix_ddot(z_axis,w,wdot,wddot)
    bdd = rotation_matrix_ddot(x_axis,pi2-dec,-decdot,-decddot)
    cdd = rotation_matrix_ddot(z_axis,pi2+ra,radot,raddot)

    rotmatddot = matmul(add,matmul(b,c)) + matmul(a,matmul(bdd,c)) + matmul(a,matmul(b,cdd)) + &
                 two * ( matmul(ad,matmul(bd,c)) + matmul(ad,matmul(b,cd)) + matmul(a,matmul(bd,cd)) )

    end function iau_rotation_matrix_ddot
!*****************************************************************************************

!*****************************************************************************************
!>
!  Orientation angles of the IAU_EARTH frame, and their time derivatives.

    pure subroutine iau_earth_angles(et,w,dec,ra,wdot,decdot,radot,wddot,decddot,raddot)

    implicit none

    real(wp),intent(in)  :: et      !! ephemeris time [sec]
    real(wp),intent(out) :: w       !! prime meridian location [rad]
    real(wp),intent(out) :: dec     !! declination of the pole [rad]
    real(wp),intent(out) :: ra      !! right ascension of the pole [rad]
    real(wp),intent(out) :: wdot    !! time derivative of `w` [rad/s]
    real(wp),intent(out) :: decdot  !! time derivative of `dec` [rad/s]
    real(wp),intent(out) :: radot   !! time derivative of `ra` [rad/s]
    real(wp),intent(out),optional :: wddot    !! second time derivative of `w` [rad/s^2]
    real(wp),intent(out),optional :: decddot  !! second time derivative of `dec` [rad/s^2]
    real(wp),intent(out),optional :: raddot   !! second time derivative of `ra` [rad/s^2]

    real(wp) :: d,t

    d = et * sec2day     !interval in days from the J2000 epoch
    t = et * sec2century !interval in Julian centuries (36525 days) from the J2000 epoch

    ! (these are linear in time)
    if (present(wddot))   wddot   = zero
    if (present(decddot)) decddot = zero
    if (present(raddot))  raddot  = zero

    ra  = (         - 0.641_wp * t          ) * deg2rad
    dec = ( 90.0_wp - 0.557_wp * t          ) * deg2rad
    w   = ( 190.147_wp + 360.9856235_wp * d ) * deg2rad

    radot  = -0.641_wp * sec2century * deg2rad
    decdot = -0.557_wp * sec2century * deg2rad
    wdot   = 360.9856235_wp * sec2day * deg2rad

    end subroutine iau_earth_angles
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!  date: 2/3/2015
!
!  Rotation matrix from ICRF to IAU_EARTH.

    pure function icrf_to_iau_earth(et) result(rotmat)

    implicit none

    real(wp),intent(in)     :: et        !! ephemeris time [sec]
    real(wp),dimension(3,3) :: rotmat    !! the rotation matrix

    real(wp) :: w,dec,ra,wdot,decdot,radot

    call iau_earth_angles(et,w,dec,ra,wdot,decdot,radot)
    rotmat = iau_rotation_matrix(w,dec,ra)

    end function icrf_to_iau_earth
!*****************************************************************************************

!*****************************************************************************************
!>
!  Time derivative of the rotation matrix from ICRF to IAU_EARTH.

    pure function icrf_to_iau_earth_dot(et) result(rotmatdot)

    implicit none

    real(wp),intent(in)     :: et        !! ephemeris time [sec]
    real(wp),dimension(3,3) :: rotmatdot !! time derivative of the rotation matrix [1/s]

    real(wp) :: w,dec,ra,wdot,decdot,radot

    call iau_earth_angles(et,w,dec,ra,wdot,decdot,radot)
    rotmatdot = iau_rotation_matrix_dot(w,dec,ra,wdot,decdot,radot)

    end function icrf_to_iau_earth_dot
!*****************************************************************************************

!*****************************************************************************************
!>
!  Second time derivative of the rotation matrix from ICRF to IAU_EARTH.

    pure function icrf_to_iau_earth_ddot(et) result(rotmatddot)

    implicit none

    real(wp),intent(in)     :: et         !! ephemeris time [sec]
    real(wp),dimension(3,3) :: rotmatddot !! second time derivative of the rotation matrix [1/s^2]

    real(wp) :: w,dec,ra,wdot,decdot,radot,wddot,decddot,raddot

    call iau_earth_angles(et,w,dec,ra,wdot,decdot,radot,wddot,decddot,raddot)
    rotmatddot = iau_rotation_matrix_ddot(w,dec,ra,wdot,decdot,radot,wddot,decddot,raddot)

    end function icrf_to_iau_earth_ddot
!*****************************************************************************************

!*****************************************************************************************
!>
!  Orientation angles of the IAU_MOON frame, and their time derivatives.

    pure subroutine iau_moon_angles(et,w,dec,ra,wdot,decdot,radot,wddot,decddot,raddot)

    implicit none

    real(wp),intent(in)  :: et      !! ephemeris time [sec]
    real(wp),intent(out) :: w       !! prime meridian location [rad]
    real(wp),intent(out) :: dec     !! declination of the pole [rad]
    real(wp),intent(out) :: ra      !! right ascension of the pole [rad]
    real(wp),intent(out) :: wdot    !! time derivative of `w` [rad/s]
    real(wp),intent(out) :: decdot  !! time derivative of `dec` [rad/s]
    real(wp),intent(out) :: radot   !! time derivative of `ra` [rad/s]
    real(wp),intent(out),optional :: wddot    !! second time derivative of `w` [rad/s^2]
    real(wp),intent(out),optional :: decddot  !! second time derivative of `dec` [rad/s^2]
    real(wp),intent(out),optional :: raddot   !! second time derivative of `ra` [rad/s^2]

    !> Nutation/precession angles E1-E13 at the J2000 epoch [deg]
    real(wp),dimension(13),parameter :: e0 = [ &
        125.045_wp, 250.089_wp, 260.008_wp, 176.625_wp, 357.529_wp, 311.589_wp, 134.963_wp, &
        276.617_wp, 34.226_wp, 15.134_wp, 119.743_wp, 239.961_wp, 25.053_wp ]

    !> Nutation/precession angle rates [deg/day]
    real(wp),dimension(13),parameter :: e1 = [ &
        -0.0529921_wp, -0.1059842_wp, 13.0120009_wp, 13.3407154_wp, 0.9856003_wp, 26.4057084_wp, &
        13.0649930_wp, 0.3287146_wp, 1.7484877_wp, -0.1589763_wp, 0.0036096_wp, 0.1643573_wp, &
        12.9590088_wp ]

    !> coefficients of sin(E1)-sin(E13) for `ra` [deg]
    real(wp),dimension(13),parameter :: c_ra = [ &
        -3.8787_wp, -0.1204_wp, 0.0700_wp, -0.0172_wp, 0.0_wp, 0.0072_wp, 0.0_wp, &
        0.0_wp, 0.0_wp, -0.0052_wp, 0.0_wp, 0.0_wp, 0.0043_wp ]

    !> coefficients of cos(E1)-cos(E13) for `dec` [deg]
    real(wp),dimension(13),parameter :: c_dec = [ &
        1.5419_wp, 0.0239_wp, -0.0278_wp, 0.0068_wp, 0.0_wp, -0.0029_wp, 0.0009_wp, &
        0.0_wp, 0.0_wp, 0.0008_wp, 0.0_wp, 0.0_wp, -0.0009_wp ]

    !> coefficients of sin(E1)-sin(E13) for `w` [deg]
    real(wp),dimension(13),parameter :: c_w = [ &
        3.5610_wp, 0.1208_wp, -0.0642_wp, 0.0158_wp, 0.0252_wp, -0.0066_wp, -0.0047_wp, &
        -0.0046_wp, 0.0028_wp, 0.0052_wp, 0.0040_wp, 0.0019_wp, -0.0044_wp ]

    real(wp) :: d,t
    real(wp),dimension(13) :: e     !! nutation/precession angles [rad]
    real(wp),dimension(13) :: edot  !! time derivative of `e` [rad/day]

    d = et * sec2day     !interval in days from the J2000 epoch
    t = et * sec2century !interval in Julian centuries (36525 days) from the J2000 epoch

    e    = (e0 + e1 * d) * deg2rad
    edot = e1 * deg2rad

    ra  = ( 269.9949_wp + 0.0031_wp * t + sum(c_ra  * sin(e)) ) * deg2rad
    dec = (  66.5392_wp + 0.0130_wp * t + sum(c_dec * cos(e)) ) * deg2rad
    w   = (  38.3213_wp + 13.17635815_wp * d - 1.4e-12_wp * d**2 + sum(c_w * sin(e)) ) * deg2rad

    radot  = ( 0.0031_wp * sec2century + sum(c_ra  * cos(e) * edot) * sec2day ) * deg2rad
    decdot = ( 0.0130_wp * sec2century - sum(c_dec * sin(e) * edot) * sec2day ) * deg2rad
    wdot   = ( 13.17635815_wp - 2.8e-12_wp * d + sum(c_w * cos(e) * edot) ) * sec2day * deg2rad

    if (present(raddot))  raddot  = -sum(c_ra  * sin(e) * edot**2) * sec2day**2 * deg2rad
    if (present(decddot)) decddot = -sum(c_dec * cos(e) * edot**2) * sec2day**2 * deg2rad
    if (present(wddot))   wddot   = ( -2.8e-12_wp - sum(c_w * sin(e) * edot**2) ) * sec2day**2 * deg2rad

    end subroutine iau_moon_angles
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!  date: 3/5/2016
!
!  Rotation matrix from ICRF to IAU_MOON.

    pure function icrf_to_iau_moon(et) result(rotmat)

    implicit none

    real(wp),intent(in)     :: et        !! ephemeris time [sec]
    real(wp),dimension(3,3) :: rotmat    !! the rotation matrix

    real(wp) :: w,dec,ra,wdot,decdot,radot

    call iau_moon_angles(et,w,dec,ra,wdot,decdot,radot)
    rotmat = iau_rotation_matrix(w,dec,ra)

    end function icrf_to_iau_moon
!*****************************************************************************************

!*****************************************************************************************
!>
!  Time derivative of the rotation matrix from ICRF to IAU_MOON.

    pure function icrf_to_iau_moon_dot(et) result(rotmatdot)

    implicit none

    real(wp),intent(in)     :: et        !! ephemeris time [sec]
    real(wp),dimension(3,3) :: rotmatdot !! time derivative of the rotation matrix [1/s]

    real(wp) :: w,dec,ra,wdot,decdot,radot

    call iau_moon_angles(et,w,dec,ra,wdot,decdot,radot)
    rotmatdot = iau_rotation_matrix_dot(w,dec,ra,wdot,decdot,radot)

    end function icrf_to_iau_moon_dot
!*****************************************************************************************

!*****************************************************************************************
!>
!  Second time derivative of the rotation matrix from ICRF to IAU_MOON.

    pure function icrf_to_iau_moon_ddot(et) result(rotmatddot)

    implicit none

    real(wp),intent(in)     :: et         !! ephemeris time [sec]
    real(wp),dimension(3,3) :: rotmatddot !! second time derivative of the rotation matrix [1/s^2]

    real(wp) :: w,dec,ra,wdot,decdot,radot,wddot,decddot,raddot

    call iau_moon_angles(et,w,dec,ra,wdot,decdot,radot,wddot,decddot,raddot)
    rotmatddot = iau_rotation_matrix_ddot(w,dec,ra,wdot,decdot,radot,wddot,decddot,raddot)

    end function icrf_to_iau_moon_ddot
!*****************************************************************************************

!*****************************************************************************************
!> author: Jacob Williams
!  date: 2/3/2015
!
!  Unit test routine for iau_module.

    subroutine iau_test()

    implicit none

    real(wp)                :: et
    real(wp),dimension(3,3) :: rotmat

    integer :: i

    real(wp),parameter :: tol = 1.0e-12_wp !! tolerance for comparison to SPICE

    !> from SPICE: `call PXFORM( 'J2000', 'IAU_EARTH', ET, ROTMAT )`
    real(wp),dimension(3,3),parameter :: spice_earth = transpose(reshape([ &
        0.24742305587604752_wp, -0.96890754534215406_wp, -7.6219971891330182E-010_wp, &
        0.96890754534215406_wp, 0.24742305587604752_wp, -2.9847705387722482E-009_wp, &
        3.0805524797727912E-009_wp, -1.0920940632167532E-017_wp, 1.0000000000000000_wp], [3,3]))

    !> from SPICE: `call PXFORM( 'J2000', 'IAU_MOON', ET, ROTMAT )`
    real(wp),dimension(3,3),parameter :: spice_moon = transpose(reshape([ &
        0.78257369718829173_wp, 0.55976292119480819_wp, 0.27247730276942861_wp, &
        -0.62214729926548507_wp, 0.71906872303263458_wp, 0.30963350847878074_wp, &
        -2.2608548951909880E-002_wp, -0.41183205753276558_wp, 0.91097925876642105_wp], [3,3]))

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' iau_test'
    write(*,*) '---------------'
    write(*,*) ''

    et     = 1000.0_wp               !epoch [sec from J2000]
    rotmat = icrf_to_iau_earth(et)   !rotation matrix from J2000 to IAU_EARTH

    write(*,*) '---icrf_to_iau_earth---'
    write(*,*) 'et    =',et
    write(*,*) 'rotmat='
    do i=1,3
        write(*,*) rotmat(i,:)
    end do

    if (.not. all(abs(rotmat-spice_earth) <= tol)) error stop 'iau_test failed: icrf_to_iau_earth'

    et     = 1000.0_wp               !epoch [sec from J2000]
    rotmat = icrf_to_iau_moon(et)    !rotation matrix from J2000 to IAU_MOON

    write(*,*) '---icrf_to_iau_moon---'
    write(*,*) 'et    =',et
    write(*,*) 'rotmat='
    do i=1,3
        write(*,*) rotmat(i,:)
    end do

    if (.not. all(abs(rotmat-spice_moon) <= tol)) error stop 'iau_test failed: icrf_to_iau_moon'

    ! compare the derivatives to finite differences:
    do i = -10, 10
        et = i * 1.0e7_wp
        call check_dot('icrf_to_iau_earth_dot', icrf_to_iau_earth_dot(et), &
                       icrf_to_iau_earth(et+1.0_wp), icrf_to_iau_earth(et-1.0_wp), 2.0_wp)
        call check_dot('icrf_to_iau_moon_dot', icrf_to_iau_moon_dot(et), &
                       icrf_to_iau_moon(et+60.0_wp), icrf_to_iau_moon(et-60.0_wp), 120.0_wp)
        call check_dot('icrf_to_iau_earth_ddot', icrf_to_iau_earth_ddot(et), &
                       icrf_to_iau_earth_dot(et+1.0_wp), icrf_to_iau_earth_dot(et-1.0_wp), 2.0_wp)
        call check_dot('icrf_to_iau_moon_ddot', icrf_to_iau_moon_ddot(et), &
                       icrf_to_iau_moon_dot(et+60.0_wp), icrf_to_iau_moon_dot(et-60.0_wp), 120.0_wp)
    end do

    contains

        subroutine check_dot(name,cdot,c2,c1,dt)
            !! stop if `cdot` doesn't match the finite difference
            character(len=*),intent(in) :: name
            real(wp),dimension(3,3),intent(in) :: cdot
            real(wp),dimension(3,3),intent(in) :: c2,c1 !! rotation matrix after and before
            real(wp),intent(in) :: dt !! time between `c1` and `c2` [sec]
            if (.not. (norm2(cdot - (c2-c1)/dt) <= 1.0e-7_wp*norm2(cdot))) &
                error stop 'iau_test failed: '//name
        end subroutine check_dot

    end subroutine iau_test
!*****************************************************************************************

!*****************************************************************************************
    end module iau_orientation_module
!*****************************************************************************************
