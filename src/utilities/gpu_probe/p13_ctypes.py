#!/usr/bin/env python3
#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''Load an offload-enabled shared library with ctypes and run kernels and cuBLAS from it'''
import ctypes
import sys
import numpy as np

name = 'p13_ctypes ({0})'.format(sys.argv[1].split('/')[-1])
lib = ctypes.CDLL(sys.argv[1])
dptr = np.ctypeslib.ndpointer(dtype=np.float64, flags='C_CONTIGUOUS')
lib.probe_state_add.argtypes = [ctypes.c_int, ctypes.c_double, dptr]
lib.probe_state_get.argtypes = [ctypes.c_int, dptr]
lib.probe_py_dgemv.argtypes = [ctypes.c_int, dptr, dptr, dptr]
passed = True


def check(cond, label):
    '''Print one check and remember failures'''
    global passed
    print('  {0} {1}'.format('ok   ' if cond else 'WRONG', label))
    passed = passed and bool(cond)


check(lib.probe_on_device() == 1, 'target region in the library runs on a device')
n = 100000
x = np.arange(n, dtype=np.float64)
out = np.zeros(n)
lib.probe_state_init(n)
for _ in range(10):
    lib.probe_state_add(n, 0.5, x)
lib.probe_state_get(n, out)
lib.probe_state_free(n)
check(np.array_equal(out, 5.0*x), 'device data kept between Python calls')
m = 800
a = np.random.rand(m, m)
v = np.random.rand(m)
y = np.zeros(m)
ierr = lib.probe_py_dgemv(m, a, v, y)
check(ierr == 0 and np.allclose(y, a.T @ v, rtol=1.E-12), 'cuBLAS through the bridge on numpy arrays')
print('{0} {1}'.format('PASS' if passed else 'FAIL', name))
sys.exit(0 if passed else 1)
