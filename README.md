![Fortran Astrodynamics Toolkit](media/logo_icon.svg)

[![GitHub release](https://img.shields.io/github/release/jacobwilliams/Fortran-Astrodynamics-Toolkit.svg?style=plastic)](https://github.com/jacobwilliams/Fortran-Astrodynamics-Toolkit/releases/latest)
[![Build Status](https://github.com/jacobwilliams/Fortran-Astrodynamics-Toolkit/actions/workflows/CI.yml/badge.svg)](https://github.com/jacobwilliams/Fortran-Astrodynamics-Toolkit/actions)
[![codecov](https://codecov.io/gh/jacobwilliams/Fortran-Astrodynamics-Toolkit/branch/master/graph/badge.svg?token=BHtd51oUTE)](https://codecov.io/gh/jacobwilliams/Fortran-Astrodynamics-Toolkit)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.4047137.svg)](https://doi.org/10.5281/zenodo.4047137)

The **Fortran Astrodynamics Toolkit** is a comprehensive library, written in modern Fortran (Fortran 2008+), of standard orbital mechanics algorithms.  Currently-implemented and proposed capabilities include:

 * Lambert solvers
   - [x] Gooding
   - [x] Izzo
   - [x] Arora
 * Kepler propagators
   - [x] Gooding
   - [x] Shepperd
   - [x] Goodyear
 * ODE solvers (with event-finding)
   - [x] Runge-Kutta
   - [ ] Nystrom
   - [ ] Adams
 * Force models
   - [x] combined force models (with partials)
   - [x] point mass gravity
   - [x] geopotential gravity
   - [x] solar radiation pressure
   - [x] atmospheric drag
   - [x] finite burn maneuvers (with partials)
   - [x] relativistic correction (with partials)
 * Reference frames
   - [x] IAU_EARTH
   - [x] IAU_MOON
   - [x] two-body rotating and pulsating frames
   - [x] frame transformations (with partials w.r.t. the state and epochs)
 * Celestial Body Ephemerides
   - [x] JPLEPH (with accelerations)
   - [x] SPICE
   - [x] Analytical Moon w.r.t Earth
   - [x] Analytical solar system primary bodies
 * Alternate equations of motion
   - [x] Circular restricted three-body problem
   - [x] Clohessy-Wiltshire
   - [x] Modified equinoctial elements
 * Misc
   - [x] orbital element conversions (with partials)
   - [x] halo orbits
   - [x] solar eclipsing
   - [ ] targeting and optimization
   - [x] spacecraft engine models

## Other Libraries

The Fortran Astrodynamics Toolkit can be used in conjunction with other Fortran libraries for astrodynamics and space mission analysis. Examples include:

* [rklib](https://github.com/jacobwilliams/rklib): A library for Runge-Kutta ODE solvers in Fortran.
* [ddeabm](https://github.com/jacobwilliams/ddeabm): Adams-Bashforth algorithm.
* [brouwer-elements](https://github.com/jacobwilliams/brouwer-elements): Brouwer-Lyddane mean orbital elements.
* [vkframes](https://github.com/jacobwilliams/vkframes): Advanced 3D trajectory simulation with VulkanSceneGraph.
* [pepper](https://github.com/jacobwilliams/pepper): Planetary Ephemerides, Positions, Pointing, Events & Rotations. A modern Fortran reimagining of SPICELIB.
* [nlesolver-fortran](https://github.com/jacobwilliams/nlesolver-fortran): Nonlinear Equation Solver with Modern Fortran.

## Examples

![Image](https://raw.githubusercontent.com/jacobwilliams/Fortran-Astrodynamics-Toolkit/master/test/pork_chop.png)
<a href="https://github.com/jacobwilliams/Fortran-Astrodynamics-Toolkit/blob/master/test/crtbp_test.f90"><img src="https://raw.githubusercontent.com/jacobwilliams/Fortran-Astrodynamics-Toolkit/master/test/crtbp_test.png" align="center" height="300"></a>
<a href="https://github.com/jacobwilliams/Fortran-Astrodynamics-Toolkit/blob/master/test/gravity_test.f90"><img src="https://raw.githubusercontent.com/jacobwilliams/Fortran-Astrodynamics-Toolkit/master/test/trajectory.png" align="center" height="400"></a>
<a href="https://github.com/jacobwilliams/Fortran-Astrodynamics-Toolkit/blob/master/test/dro_test.f90"><img src="https://raw.githubusercontent.com/jacobwilliams/Fortran-Astrodynamics-Toolkit/master/test/dros.png" align="center" height="400"></a>

### Simulating a burn to the Moon

This example uses the force model classes to simulate a spacecraft leaving a low Earth orbit with a finite burn, and then coasting past the Moon. The forces are the Earth's gravity field (8x8 spherical harmonics), the point mass gravity of the Moon and Sun, and the engine. The mass is integrated along with the position and velocity. It requires an [ephemeris file](#ephemeris-files) and a [geopotential file](#geopotential-files).

```fortran
module propagator_module

    use fortran_astrodynamics_toolkit, wp => fat_wp

    implicit none

    type,extends(rkf78_class) :: propagator
        !! an integrator that contains a force model
        type(force_model_class) :: forces
    end type propagator

contains

    subroutine derivs(me,t,x,xdot)
        !! derivatives of the state: [position, velocity, mass]
        class(rk_variable_step_class),intent(inout) :: me
        real(wp),intent(in)               :: t
        real(wp),dimension(:),intent(in)  :: x
        real(wp),dimension(:),intent(out) :: xdot
        logical :: status_ok
        select type (me)
        class is (propagator)
            call me%forces%derivs(t,x,xdot,status_ok)
            if (.not. status_ok) error stop me%forces%error_message
        end select
    end subroutine derivs

end module propagator_module

program translunar_injection

    use propagator_module

    implicit none

    real(wp),parameter :: burn_time = 449.0_wp !! duration of the burn [sec]

    type(propagator)               :: prop
    type(stepsize_class)           :: step
    type(jpl_ephemeris),target     :: eph
    type(geopotential_model_pines) :: gravity_model
    type(geopotential_force)       :: earth
    type(third_body_force)         :: moon, sun
    type(constant_thrust_engine)   :: engine
    type(quadratic_control_law)    :: control
    type(maneuver_force)           :: burn
    real(wp),dimension(7) :: x, xf  !! position [km], velocity [km/s], mass [kg]
    real(wp) :: et                  !! ephemeris time [sec]
    logical  :: status_ok
    integer  :: i

    ! initialize the integrator (do this first, since it also clears the force model):
    call step%initialize(hmax=3600.0_wp)
    call prop%initialize(n=7, f=derivs, rtol=[1.0e-10_wp], atol=[1.0e-10_wp], stepsize_method=step)

    ! Earth 8x8 gravity field, and the Moon and Sun:
    call eph%initialize('eph/JPLEPH.421', status_ok=status_ok)
    if (.not. status_ok) error stop 'error reading the ephemeris file'
    call gravity_model%initialize('grav/GGM03C.GEO', 8, 8, status_ok)
    if (.not. status_ok) error stop 'error reading the gravity file'
    call earth%initialize(gravity_model, status_ok, icrf_to_body=icrf_to_iau_earth)
    call moon%initialize(body_moon)
    call sun%initialize(body_sun)

    ! 100 kN engine, thrusting along the velocity vector (the x-axis of the J2000-Earth-VUW frame):
    et = jd_to_et(julian_date(2026,1,1,0,0,0.0_wp))
    call engine%initialize(thrust=100.0e3_wp, isp=450.0_wp)
    call control%initialize(t0=et, alpha0=0.0_wp, beta0=0.0_wp)
    call burn%initialize(engine, control, maneuver_frame(body_earth, vuw_axes))

    ! build the force model:
    call prop%forces%initialize(body_earth, eph=eph)
    call prop%forces%add(earth)
    call prop%forces%add(moon)
    call prop%forces%add(sun)
    call prop%forces%add(burn)  ! this is forces(4)

    ! 20,000 kg spacecraft in a 300 km circular parking orbit:
    call orbital_elements_to_rv(mu=body_earth%mu, p=6678.0_wp, ecc=0.0_wp, inc=28.5_wp*deg2rad, &
                                raan=355.0_wp*deg2rad, aop=0.0_wp, tru=290.0_wp*deg2rad, &
                                r=x(1:3), v=x(4:6))
    x(7) = 20000.0_wp

    write(*,'(A)') 'Time (days)   Earth dist (km)    Moon dist (km)   Speed (km/s)   Mass (kg)'
    call print_state()

    ! burn, and then turn off the engine and coast to the Moon:
    call advance(burn_time)
    prop%forces%forces(4)%f%enabled = .false.
    do i = 1, 8
        call advance(0.5_wp*day2sec)
    end do

contains

    subroutine advance(dt)
        !! integrate for `dt` seconds
        real(wp),intent(in) :: dt
        integer :: ierr
        call prop%integrate(et, x, 10.0_wp, et+dt, xf, ierr)
        if (ierr/=0) error stop 'integration error'
        et = et + dt
        x  = xf
        call print_state()
    end subroutine advance

    subroutine print_state()
        real(wp),dimension(3) :: r_moon
        call eph%get_r(et, body_moon, body_earth, r_moon, status_ok)
        write(*,'(F11.4,2F18.1,F15.4,F12.1)') (et-control%t0)*sec2day, norm2(x(1:3)), &
                                              norm2(x(1:3)-r_moon), norm2(x(4:6)), x(7)
    end subroutine print_state

end program translunar_injection
```

The output is:

```
Time (days)   Earth dist (km)    Moon dist (km)   Speed (km/s)   Mass (kg)
     0.0000            6678.0          366227.5         7.7258     20000.0
     0.0052            6911.1          363032.3        10.6577      9825.5
     0.5052          133086.9          247074.2         2.0471      9825.5
     1.0052          204436.1          193635.0         1.4510      9825.5
     1.5052          258225.0          148342.8         1.1396      9825.5
     2.0052          301351.8          104865.1         0.9291      9825.5
     2.5052          336879.4           60980.6         0.7700      9825.5
     3.0052          366819.5           15755.3         0.6315      9825.5
     3.5052          366262.0           37809.4         0.3171      9825.5
     4.0052          349899.8           82214.9         0.4541      9825.5
```

The closest approach to the Moon is about 8,000 km from the center, 3.1 days after the start.

## Building

The Fortran Astrodynamics Toolkit and the test programs will build with any modern Fortran compiler. A [Fortran Package Manager](https://github.com/fortran-lang/fpm) manifest file (`fpm.toml`) is included, so that the library and tests cases can be compiled with FPM. For example:

```
fpm build --profile release
fpm test --profile release
```

To use `Fortran-Astrodynamics-Toolkit` within your fpm project, add the following to your `fpm.toml` file:
```toml
[dependencies]
fortran-astrodynamics-toolkit = { git="https://github.com/jacobwilliams/Fortran-Astrodynamics-Toolkit.git" }
```

or, to use a specific version:

```toml
[dependencies]
fortran-astrodynamics-toolkit = { git="https://github.com/jacobwilliams/Fortran-Astrodynamics-Toolkit.git", tag = "0.3" }
```

### Development

All the development tools (gfortran, fpm, [ford](https://github.com/Fortran-FOSS-Programmers/ford), etc.) can be installed using [pixi](https://pixi.sh):

| Command | Description |
|---|---|
| `pixi run build` | build the library (release) |
| `pixi run data` | get the [ephemeris and geopotential files](#third-party-requirements) used by some of the tests |
| `pixi run test` | run the tests (release) |
| `pixi run test-debug` | run the tests (debug) |
| `pixi run fpm test geodetic_test` | run a single test |
| `pixi run -e coverage coverage` | run the tests and report the code coverage |
| `pixi run -e docs docs` | generate the documentation in the `doc` directory |

## Third-Party Requirements

A script `get_third_party.sh` is included to download and build the third-party data files on unix-like operating systems. It can be run using `pixi run data`.

### Pyplot-Fortran

The plots generated by the examples are done using the [pyplot-fortran](https://github.com/jacobwilliams/pyplot-fortran) module. When compiling with FPM, this will automatically be downloaded and compiled.

### Ephemeris files

To use the ephemeris_module, a copy of one of the JPL binary ephemeris files must be present in the ```eph``` directory.  This can be built from the instructions [here](https://ssd.jpl.nasa.gov/ftp/eph/planets/fortran/userguide.txt). See `get_third_party.sh` for an example, which creates the DE405 and DE421 files.

### Geopotential files

To use the geopotential_module, you need a geopotential model file (for example ```GGM03C.GEO``` from [here](https://download.csr.utexas.edu/pub/grace/GGM03/GGM03_Archive.zip)). This should be placed in the ```grav``` directory. This is also done by `get_third_party.sh`.

## Documentation

The documentation for the latest code in `master` can be found [here](http://jacobwilliams.github.io/Fortran-Astrodynamics-Toolkit/).

## See also

 * [SPICE](https://naif.jpl.nasa.gov/naif/toolkit.html)
 * [NOVAS](https://aa.usno.navy.mil/software/novas_info)
 * [SOFA](http://www.iausofa.org)
 * [astro-fortran](https://github.com/jacobwilliams/astro-fortran)
 * [LLEA](https://github.com/helgee/LLEA)
 * [poliastro](https://github.com/poliastro/poliastro)