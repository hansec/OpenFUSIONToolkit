#!/bin/bash
#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Time OFT benchmarks for the GPU offload plan and split the time by phase.
# Results and method: .agents/plans/gpu-stage0-results.md
#
#   run_bench.sh setup                                   build the sampling profiler
#   run_bench.sh mug <case>:<steps>:<ranks>:<threads>[:<suffix>] ...
#   run_bench.sh thincurr <hodlr|direct|freq|regcoil> <threads> ...
#   run_bench.sh report <run_dir> [skip]                 phase split of one run
#
# MUG cases: Spheromak_tilt Spheromak_heating slab_recon harris_sheet rayleigh_taylor_2d
# `skip` leaves out the first MUG time steps (default 1). One preconditioner rebuild cycle is
# "22 steps, skip 2" for Spheromak_tilt and slab_recon and "9 steps, skip 1" for rayleigh_taylor_2d.
#
# Required environment: OFT_BUILD (build directory with examples), BENCH_DIR (output directory).
# Optional: MPIEXEC (MPICH mpiexec, default from PATH), PYTHON (default python3), NOSAMPLE=1 (no
# profiler). Build OFT with -g added to the compiler flags, so that samples can be resolved.
# On a shared machine call this from a batch job; runs use the cores the job may use.
set -u
case ${1:-} in
  setup|mug|thincurr|report) ;;
  *) sed -n '/^# Time OFT/,/^set -u/{/^set -u/d;s/^# \{0,1\}//;p}' "${BASH_SOURCE[0]}"; exit 2;;
esac
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SRC=$(cd "$HERE/../.." && pwd)
: "${BENCH_DIR:?set BENCH_DIR to the output directory}"
mkdir -p "$BENCH_DIR" && BENCH_DIR=$(cd "$BENCH_DIR" && pwd) || exit 1
MPIEXEC=${MPIEXEC:-mpiexec}; PYTHON=${PYTHON:-python3}
SAMPLER=$BENCH_DIR/sampler.so

need_build() {
  : "${OFT_BUILD:?set OFT_BUILD to the OFT build directory}"
  OFT_BUILD=$(cd "$OFT_BUILD" && pwd) || exit 1
  if [ -z "${NOSAMPLE:-}" ] && [ ! -f "$SAMPLER" ]; then echo "run '$0 setup' first"; exit 1; fi
}

# New, empty directory for one run
new_dir() { rm -rf "${BENCH_DIR:?}/$1" && mkdir -p "$BENCH_DIR/$1" && cd "$BENCH_DIR/$1" || exit 1; }

run_mug() {
  local case=$1 nsteps=$2 np=$3 nt=$4 name=$1_np$3_omp$4${5:-} exe f prof=()
  case $case in
    Spheromak_tilt) exe=MUG_sph_tilt;;
    Spheromak_heating) exe=MUG_sph_heat;;
    slab_recon) exe=MUG_slab_recon;;
    harris_sheet) exe=harris_sheet;;
    rayleigh_taylor_2d) exe=MUG_rt_2d;;
    *) echo "unknown case $case"; return 1;;
  esac
  local ex=$OFT_BUILD/examples/MUG/$case
  new_dir "$name"
  for f in "$ex"/*.in "$ex"/*.xml "$ex"/*.h5 "$ex"/*.t3d "$ex"/*.inp; do [ -f "$f" ] && cp "$f" .; done
  sed -i -e "s/^\( *nsteps\)=[0-9]*/\1=$nsteps/" -e "s/^\( *rst_freq\)=[0-9]*/\1=1000000/" \
    -e "s/^\( *plot_run\)=T/\1=F/" oft.in
  # With MPI, mesh level 2 is the distributed copy of level 1. One process uses the same mesh with one level
  if [ "$np" -eq 1 ]; then
    sed -i -e "s/^\( *nlevels\)=2/\1=1/" -e "s/^\( *minlev\)=3/\1=2/" oft.in
  else
    sed -i -e "s/^\( *nlevels\)=1/\1=2/" oft.in
    # Solver file and iteration target documented for MPI runs of this example
    if [ "$case" = rayleigh_taylor_2d ]; then
      cp "$ex/oft_in_mpi.xml" oft_in.xml
      sed -i "s/^\( *ittarget\)=60/\1=200/" oft.in
    fi
  fi
  if [ -z "${NOSAMPLE:-}" ]; then
    prof=(-genv LD_PRELOAD "$SAMPLER" -genv SAMPLER_OUT "$PWD/prof" -genv SAMPLER_EXE "$exe")
  fi
  echo "load before: $(cut -d' ' -f1-3 /proc/loadavg)" > run.log
  OMP_NUM_THREADS=$nt OMP_PROC_BIND=close OMP_PLACES=cores /usr/bin/time -v \
    "$MPIEXEC" -launcher fork -bind-to "core:$nt" -map-by "core:$nt" "${prof[@]}" -np "$np" \
    "$ex/$exe" oft.in oft_in.xml >> run.log 2>&1
  echo "rc=$?" >> run.log
  echo "$name: $(tail -n 1 run.log)"
}

run_thincurr() {
  local name=thincurr_$1_omp$2 prof=()
  new_dir "$name"
  [ -z "${NOSAMPLE:-}" ] && prof=(LD_PRELOAD="$SAMPLER" SAMPLER_OUT="$PWD/prof" SAMPLER_EXE=python)
  echo "load before: $(cut -d' ' -f1-3 /proc/loadavg)" > run.log
  env OMP_NUM_THREADS="$2" OMP_PROC_BIND=close OMP_PLACES=cores OFT_SRC="$SRC" OFT_PY="$OFT_BUILD/python" "${prof[@]}" \
    "$PYTHON" -u "$HERE/bench_thincurr.py" "$1" "$2" >> run.log 2>&1
  echo "rc=$?" >> run.log
  rm -f pThinCurr_*.rst oft_xdmf*.h5
  echo "$name: $(tail -n 1 run.log)"
  grep -a 'PHASE\|NELEMS' run.log
}

report() {
  local dir=$1 skip=${2:-1} func file loop first last tskip
  if [ "$(tail -n 1 "$dir/run.log")" != "rc=0" ]; then echo "run in $dir did not finish, see run.log"; return 1; fi
  case $(basename "$dir") in
    thincurr_*) $PYTHON "$HERE/phase_split.py" "$dir/prof" --rules thincurr --func 'run_td_sim|frequency_response'; return;;
    harris*|rayleigh*) func=run_simulation; file=xmhd_2d.F90; loop='^DO i=1,self%nsteps';;
    *) func=xmhd_run; file=xmhd.F90; loop='^DO i=1,nsteps';;
  esac
  # Source lines of the time-step loop: the first such loop in the file
  first=$(grep -n "$loop" "$SRC/physics/$file" | head -n 1 | cut -d: -f1)
  last=$(awk -v a="$first" 'NR>a && /^END DO/ {print NR; exit}' "$SRC/physics/$file")
  tskip=$(grep -a ' Timestep  ' "$dir/run.log" | head -n "$skip" | awk '{s+=$6} END{print s+0}')
  grep -a ' Timestep  ' "$dir/run.log" | tail -n +$((skip+1)) | \
    awk -v n="$(basename "$dir")" -v k="$skip" '{s+=$6} END{if(NR) printf "%s: skipped %d, %d steps, mean %.3f s\n", n, k, NR, s/NR}'
  $PYTHON "$HERE/phase_split.py" "$dir/prof" --func "$func" --lines "$first:$last" --skip "$tskip"
}

case ${1:-} in
  setup) ${CC:-gcc} -O2 -shared -fPIC -o "$SAMPLER" "$HERE/sampler.c" -lrt && echo "built $SAMPLER";;
  mug)
    need_build; shift; ulimit -s unlimited
    for c in "$@"; do IFS=: read -r a b n t s <<< "$c"; run_mug "$a" "$b" "$n" "$t" "$s"; done;;
  thincurr) need_build; mode=$2; shift 2; for t in "$@"; do run_thincurr "$mode" "$t"; done;;
  report) report "$2" "${3:-1}";;
esac
