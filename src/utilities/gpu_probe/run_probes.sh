#!/bin/bash
#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Build and run the GPU offload probes with one compiler. Build and run are separate
# steps so that a shared machine can compile on the login shell and run in a GPU job.
#
#   run_probes.sh build <nvhpc|gcc> <work_dir>
#   run_probes.sh run <work_dir>            (on a GPU node)
#
# Environment: FC, CC override the compilers; FFLAGS_GPU, LDFLAGS_GPU override the flags;
# CUDA_ROOT locates CUDA for the gcc case; PYTHON selects the interpreter (needs numpy).
set -u
SRC=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROBES="p01_map_args p02_enter_exit p03_type_component p04_reduction p05_spmv p06_atomic
  p07_declare_target p08_intent_out p09_host_threads p10_source_copy p11_cublas p12_cusolver
  i01_declare_mapper i02_device_addr i03_module_data i04_realloc_lhs i05_teams_loop
  i06_source_deep_copy"

build() {
  case $1 in
    nvhpc)
      FC=${FC:-nvfortran}; CC=${CC:-nvc}
      FLAGS=${FFLAGS_GPU:--O2 -mp=gpu -gpu=cc80}; LIBS=${LDFLAGS_GPU:--cudalib=cublas,cusolver}; CFLAGS=$FLAGS;;
    gcc)
      FC=${FC:-gfortran}; CC=${CC:-gcc}
      FLAGS=${FFLAGS_GPU:--O2 -fopenmp -foffload=nvptx-none -ffree-line-length-none}
      LIBS=${LDFLAGS_GPU:--L${CUDA_ROOT:-/usr/local/cuda}/lib64 -lcusolver -lcublas -lcudart}
      CFLAGS="-O2 -I${CUDA_ROOT:-/usr/local/cuda}/include";;
    *) echo "unknown compiler family $1"; exit 2;;
  esac
  mkdir -p "$2" && cd "$2" || exit 1
  rm -f ./*.o ./*.mod ./*.so ./*.a ./*.exe ./*.build.log
  { $FC --version; echo "FLAGS: $FLAGS LIBS: $LIBS"; } > version.txt 2>&1
  $FC $FLAGS -fPIC -c "$SRC/probe_common.F90" > common.build.log 2>&1
  $CC $CFLAGS -fPIC -c "$SRC/gpu_bridge.c" >> common.build.log 2>&1
  $FC $FLAGS -fPIC -c "$SRC/probe_bridge.F90" >> common.build.log 2>&1
  for p in $PROBES; do
    extra=""; libs=""
    case $p in
      p07*) $FC $FLAGS -c "$SRC/p07_other_unit.F90" > other.build.log 2>&1; extra=p07_other_unit.o;;
      p11*|p12*) extra="probe_bridge.o gpu_bridge.o"; libs=$LIBS;;
    esac
    if $FC $FLAGS -o "$p.exe" "$SRC/$p.F90" probe_common.o $extra $libs > "$p.build.log" 2>&1; then
      echo "built   $p"
    else
      echo "NOBUILD $p"
    fi
  done
  # Shared library from objects, and from a static archive as liboftpy is linked
  $FC $FLAGS -fPIC -c "$SRC/p13_python_lib.F90" > p13.build.log 2>&1
  $FC $FLAGS -fPIC -shared -o libprobe_obj.so p13_python_lib.o probe_common.o probe_bridge.o gpu_bridge.o $LIBS >> p13.build.log 2>&1 \
    && echo "built   libprobe_obj.so" || echo "NOBUILD libprobe_obj.so"
  ar rcs libprobe_core.a probe_common.o probe_bridge.o gpu_bridge.o
  $FC $FLAGS -fPIC -shared -o libprobe_arc.so p13_python_lib.o libprobe_core.a $LIBS >> p13.build.log 2>&1 \
    && echo "built   libprobe_arc.so" || echo "NOBUILD libprobe_arc.so"
}

run() {
  cd "$1" || exit 1
  export OMP_TARGET_OFFLOAD=MANDATORY
  head -3 version.txt
  for p in $PROBES; do
    if [ -x "$p.exe" ]; then
      timeout 120 "./$p.exe" > "$p.run.log" 2>&1; rc=$?
      if [ $rc -eq 0 ]; then echo "PASS     $p"; else echo "FAIL($rc) $p"; grep -v '  ok' "$p.run.log" | head -5; fi
    else
      echo "NOBUILD  $p"; grep -i -m2 -E 'error|severe' "$p.build.log"
    fi
  done
  for l in libprobe_obj.so libprobe_arc.so; do
    if [ -f $l ]; then
      timeout 120 "${PYTHON:-python3}" "$SRC/p13_ctypes.py" "$PWD/$l" > "$l.run.log" 2>&1; rc=$?
      if [ $rc -eq 0 ]; then echo "PASS     p13_ctypes $l"; else echo "FAIL($rc) p13_ctypes $l"; grep -v '  ok' "$l.run.log" | head -5; fi
    else
      echo "NOBUILD  p13_ctypes $l"
    fi
  done
}

case ${1:-} in
  build) build "$2" "$3";;
  run) run "$2";;
  *) grep '^#' "$0" | sed -n '6,16p'; exit 2;;
esac
