#!/bin/bash
# usage: build48.sh bias_in bias_out
CUB=${CUBIT:-/Applications/Cubit-16.18/Cubit.app/Contents/MacOS/Cubit}  # Coreform 2024.8 had no license on this machine
I=${OFT_INSTALL:?set OFT_INSTALL to the OFT install dir}
tag=48_$1_$2
sed -e 's/#{nth = 32}/#{nth = 48}/' -e 's/#{nr_core = 2}/#{nr_core = 3}/' -e 's/#{nr_in = 12}/#{nr_in = 18}/' \
    -e 's/#{nr_out = 9}/#{nr_out = 14}/' -e 's/#{nr_edge = 9}/#{nr_edge = 13}/' \
    -e "s/#{bias_in = 2.0}/#{bias_in = $1}/" -e "s/#{bias_out = -1.6}/#{bias_out = $2}/" \
    -e "s/MUG-cyl_tearing.g/MUG-cyl_tearing_$tag.g/" ../../src/examples/MUG/Cyl_tearing/cyl_tearing.jou > mesh_$tag.jou
$CUB -batch -nographics -nojournal mesh_$tag.jou > cubit_$tag.log 2>&1
${PYTHON:-python} $I/bin/OFT_convert_cubit.py --in_file MUG-cyl_tearing_$tag.g --out_file MUG-cyl_tearing_$tag.h5 --periodic_nodeset 1 > /dev/null
echo $tag; ${PYTHON:-python} rings.py MUG-cyl_tearing_$tag.h5
