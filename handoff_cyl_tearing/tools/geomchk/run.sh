#!/bin/bash
# usage: run.sh mesh grid_order cyl_mesh
cat > oft.in <<EOI
&runtime_options
 debug=0
/
&mesh_options
 meshname='chk'
 cad_type=0
 nlevels=1
 nbase=1
 grid_order=$2
/
&native_mesh_options
 filename='$1'
 reflect=T
 ref_periodic=T
 cyl_mesh=$3
 cyl_rmin=0.07
/
EOI
echo "== $1 grid_order=$2 cyl_mesh=$3"
OMP_NUM_THREADS=1 ./check_geom oft.in 2>&1 | grep -E "detJ|Ring cells|grid order|Volume  |int r|Wall area|max \|\||WARN|Removed|ERROR"
