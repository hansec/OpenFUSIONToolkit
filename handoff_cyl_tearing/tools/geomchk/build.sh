#!/bin/bash
set -e
B=${OFT_BUILD:?set OFT_BUILD to the OFT build_release dir}
DIR=$B/examples/MUG/Cyl_tearing/CMakeFiles/MUG_cyl_tearing.dir
FL=$(grep "^Fortran_FLAGS =" $DIR/flags.make | cut -d= -f2-)
INC=$(grep "^Fortran_INCLUDES" $DIR/flags.make | cut -d= -f2-)
DEF=$(grep "^Fortran_DEFINES" $DIR/flags.make | cut -d= -f2-)
LINK=$(sed -e "s#CMakeFiles/MUG_cyl_tearing.dir/MUG_cyl_tearing.F90.o -o MUG_cyl_tearing#check_geom.o -o check_geom#" -e "s#\.\./\.\./\.\./#$B/#g" $DIR/link.txt)
${MPIF90:-mpif90} $DEF $INC $FL -c check_geom.F90 -o check_geom.o
eval $LINK
