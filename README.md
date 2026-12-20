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
   - [ ] relativistic effects
 * Reference frames
   - [x] IAU_EARTH
   - [x] IAU_MOON
 * Celestial Body Ephemerides
   - [x] JPLEPH
   - [x] SPICE
   - [x] Analytical Moon w.r.t Earth
   - [x] Analytical solar system primary bodies
 * Alternate equations of motion
   - [x] Circular restricted three-body problem
   - [x] Clohessy-Wiltshire
   - [x] Modified equinoctial elements
 * Misc
   - [x] orbital element conversions
   - [x] halo orbits
   - [x] solar eclipsing
   - [ ] targeting and optimization
   - [ ] spacecraft engine models

## Other Libraries

The Fortran Astrodynamics Toolkit can be used in conjunction with other Fortran libraries for astrodynamics and space mission analysis. Examples include:

* [rklib](https://github.com/jacobwilliams/rklib): A library for Runge-Kutta ODE solvers in Fortran.
* [ddeabm](https://github.com/jacobwilliams/ddeabm): Adams-Bashforth algorithm.
* [brouwer-elements](https://github.com/jacobwilliams/brouwer-elements): Brouwer-Lyddane mean orbital elements.
* [vkframes](https://github.com/jacobwilliams/vkframes): Advanced 3D trajectory simulation with VulkanSceneGraph.
* [pepper](https://github.com/jacobwilliams/pepper): Planetary Ephemerides, Positions, Pointing, Events & Rotations. A modern Fortran reimagining of SPICELIB.

## Examples

![Image](https://raw.githubusercontent.com/jacobwilliams/Fortran-Astrodynamics-Toolkit/master/test/pork_chop.png)
<a href="https://github.com/jacobwilliams/Fortran-Astrodynamics-Toolkit/blob/master/test/crtbp_test.f90"><img src="https://raw.githubusercontent.com/jacobwilliams/Fortran-Astrodynamics-Toolkit/master/test/crtbp_test.png" align="center" height="300"></a>
<a href="https://github.com/jacobwilliams/Fortran-Astrodynamics-Toolkit/blob/master/test/gravity_test.f90"><img src="https://raw.githubusercontent.com/jacobwilliams/Fortran-Astrodynamics-Toolkit/master/test/trajectory.png" align="center" height="400"></a>
<a href="https://github.com/jacobwilliams/Fortran-Astrodynamics-Toolkit/blob/master/test/dro_test.f90"><img src="https://raw.githubusercontent.com/jacobwilliams/Fortran-Astrodynamics-Toolkit/master/test/dros.png" align="center" height="400"></a>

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