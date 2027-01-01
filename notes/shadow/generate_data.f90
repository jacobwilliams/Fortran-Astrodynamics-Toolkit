!*****************************************************************************************
!>
!  Generates the data for the plots in `shadow_note.tex`, using the
!  Fortran Astrodynamics Toolkit routines.
!
!  Build the library first (`fpm build --profile release`), then, from this folder:
!
!```
!  gfortran -O2 -I ../../build/gfortran_XXXX generate_data.f90 \
!           ../../build/gfortran_XXXX/fortran-astrodynamics-toolkit/libfortran-astrodynamics-toolkit.a \
!           -o generate_data && ./generate_data
!```
!
!  where `gfortran_XXXX` is the release build folder. It writes the `data/*.dat` files.

    program generate_data

    use fortran_astrodynamics_toolkit, wp => fat_wp

    implicit none

    real(wp),parameter :: au = 149597870.7_wp !! [km]
    real(wp),parameter :: rs = 696000.0_wp    !! radius of the Sun [km]
    real(wp),parameter :: re = 6378.137_wp    !! radius of the Earth [km]

    real(wp),dimension(3) :: s_hat, e1, e2, d_s
    real(wp) :: rho_s

    s_hat = unit([1.0_wp, 2.0_wp, -0.5_wp])
    e1    = unit(cross(s_hat,[0.3_wp,-0.1_wp,0.8_wp]))
    e2    = cross(s_hat,e1)
    d_s   = au*s_hat
    rho_s = asin(rs/au)

    call fraction_across_penumbra()
    call max_difference_vs_distance()
    call two_bodies()

    contains
!*****************************************************************************************

    subroutine body_at(dist, angle, azimuth, d_p)
        !! vector from the spacecraft to a body at `dist`, `angle` from the Sun,
        !! in the direction `azimuth` around the Sun
        real(wp),intent(in) :: dist, angle, azimuth
        real(wp),dimension(3),intent(out) :: d_p
        call axis_angle_rotation(dist*s_hat, cos(azimuth)*e1 + sin(azimuth)*e2, angle, d_p)
    end subroutine body_at

    subroutine fraction_across_penumbra()
        !! the solar fraction across the penumbra of the Earth,
        !! for the Wertz and Montenbruck & Gill models
        real(wp),dimension(2),parameter :: dists = [re+700.0_wp, 42164.0_wp] !! LEO and GEO [km]
        character(len=*),dimension(2),parameter :: files = ['data/penumbra_leo.dat', 'data/penumbra_geo.dat']
        real(wp),dimension(3) :: d_p
        real(wp) :: rho_p, theta, x, f_w, f_mg
        integer :: i, j, iunit
        do j = 1, 2
            rho_p = asin(re/dists(j))
            open(newunit=iunit, file=files(j), status='replace')
            write(iunit,'(A)') '# x=(theta-rho_p)/rho_s  wertz  montenbruck_gill  difference'
            do i = -600, 600
                x = i/500.0_wp
                theta = rho_p + x*rho_s
                call body_at(dists(j), theta, 0.0_wp, d_p)
                call solar_fraction(d_s, rs, d_p, re, f_w)
                call solar_fraction_alt(d_s, rs, d_p, re, f_mg)
                write(iunit,'(4(ES22.14,1X))') x, f_w, f_mg, f_w-f_mg
            end do
            close(iunit)
        end do
    end subroutine fraction_across_penumbra

    subroutine max_difference_vs_distance()
        !! the largest difference between the two models in the Earth's penumbra,
        !! as a function of the distance from the Earth
        real(wp),dimension(3) :: d_p
        real(wp) :: dist, rho_p, theta, f_w, f_mg, dmax
        integer :: i, k, iunit
        open(newunit=iunit, file='data/max_difference.dat', status='replace')
        write(iunit,'(A)') '# distance_km  rho_p_rad  max_abs_difference'
        do k = 0, 60
            dist = (re+200.0_wp) * 10.0_wp**(k/20.0_wp)
            rho_p = asin(re/dist)
            dmax = 0.0_wp
            do i = 1, 999
                theta = abs(rho_p-rho_s) + i/1000.0_wp * 2.0_wp*min(rho_s,rho_p)
                call body_at(dist, theta, 0.0_wp, d_p)
                call solar_fraction(d_s, rs, d_p, re, f_w)
                call solar_fraction_alt(d_s, rs, d_p, re, f_mg)
                dmax = max(dmax, abs(f_w-f_mg))
            end do
            write(iunit,'(3(ES22.14,1X))') dist, rho_p, dmax
        end do
        close(iunit)
    end subroutine max_difference_vs_distance

    subroutine two_bodies()
        !! two bodies on the Sun, as the second one moves around it:
        !! the union (exact), the product, and the sum of the eclipsed fractions
        real(wp),dimension(3,2) :: d_p
        real(wp),dimension(2),parameter :: dist = [1.0e6_wp, 4.0e5_wp] !! [km]
        real(wp),dimension(2),parameter :: rho  = [0.0035_wp, 0.0030_wp] !! angular radii [rad]
        real(wp),dimension(2),parameter :: ang  = [0.0040_wp, 0.0035_wp] !! angles from the Sun [rad]
        real(wp),dimension(2) :: rp, f
        real(wp),dimension(3) :: grad
        real(wp) :: psi, f_union
        integer :: i, iunit
        rp = dist*sin(rho)
        call body_at(dist(1), ang(1), 0.0_wp, d_p(:,1))
        call solar_fraction(d_s, rs, d_p(:,1), rp(1), f(1))
        open(newunit=iunit, file='data/two_bodies.dat', status='replace')
        write(iunit,'(A)') '# psi_deg  union  product  sum  grad_x grad_y grad_z [1/km]'
        do i = 0, 360
            psi = i*0.5_wp
            call body_at(dist(2), ang(2), psi*pi/180.0_wp, d_p(:,2))
            call solar_fraction(d_s, rs, d_p(:,2), rp(2), f(2))
            call solar_fraction_multi_wertz(d_s, rs, d_p, rp, f_union, grad=grad)
            write(iunit,'(7(ES22.14,1X))') psi, f_union, f(1)*f(2), max(0.0_wp,f(1)+f(2)-1.0_wp), grad
        end do
        close(iunit)
    end subroutine two_bodies

    end program generate_data
!*****************************************************************************************
