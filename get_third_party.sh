#!/bin/bash

# Get the third-party data files used by some of the tests:
#
#  * eph/JPLEPH.405, eph/JPLEPH.421 : JPL binary ephemeris files
#  * grav/GGM03C.GEO                : geopotential model for the Earth
#
# Run this using pixi (which provides gfortran, curl, and unzip): `pixi run data`
#
# The downloads go in the `tmp` directory. Files that already exist are not created again.

set -euo pipefail
cd "$(dirname "$0")"
mkdir -p tmp eph grav

JPL=https://ssd.jpl.nasa.gov/ftp/eph/planets
GGM03=https://download.csr.utexas.edu/pub/grace/GGM03/GGM03_Archive.zip

# download all the specified urls into the current directory
download() {
  curl --fail --silent --show-error --location --connect-timeout 20 --retry 3 --retry-all-errors \
       --parallel --parallel-max 4 --remote-name-all "$@"
}

# make_ephemeris <DE number> <start years of the ascii files>
make_ephemeris() {
  local de=$1; shift
  local out=eph/JPLEPH.$de
  if [[ -s $out ]]; then echo "$out already exists"; return; fi
  echo "=== $out"
  rm -rf "tmp/de$de"; mkdir "tmp/de$de"
  (
    cd "tmp/de$de"
    # get this one first, to fail quickly if the server can't be reached
    download "$JPL/fortran/asc2eph.f"
    local urls=("$JPL/ascii/de$de/header.$de")
    local year
    for year in "$@"; do urls+=("$JPL/ascii/de$de/ascp$year.$de"); done
    download "${urls[@]}"
    # set NRECL = 4 (record length in bytes, for gfortran):
    sed '/^C.*PARAMETER ( NRECL = 4 )/s/^C//' asc2eph.f > asc2eph_gfortran.f
    gfortran -std=legacy -w asc2eph_gfortran.f -o asc2eph
    cat "header.$de" ascp*."$de" | ./asc2eph > asc2eph.log || { tail asc2eph.log; exit 1; }
  )
  mv "tmp/de$de/JPLEPH" "$out"
  rm -rf "tmp/de$de"
}

make_ephemeris 405 $(seq 1600 20 2200)
make_ephemeris 421 1900 2050

if [[ -s grav/GGM03C.GEO ]]; then
  echo "grav/GGM03C.GEO already exists"
else
  echo "=== grav/GGM03C.GEO"
  (cd tmp && download "$GGM03" && unzip -o -q GGM03_Archive.zip GGM03_Archive/GGM03C.GEO)
  cp tmp/GGM03_Archive/GGM03C.GEO grav/
fi

ls -l eph grav
