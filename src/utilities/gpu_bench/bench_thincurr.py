#!/usr/bin/env python3
#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''ThinCurr CPU baseline: bench_thincurr.py <hodlr|direct|freq|regcoil> <nthreads>

Normally started by run_bench.sh. Run in an empty directory with OFT_SRC (source directory, for the
example inputs) and OFT_PY (Python directory of the build) set. Settings follow the ports and REGCOIL
examples. No cache files are used, so matrices are always assembled.'''
import json
import os
import resource
import shutil
import sys
import time
import numpy as np
mode, nthreads = sys.argv[1], int(sys.argv[2])
example_dir = os.path.join(os.environ['OFT_SRC'], 'examples', 'ThinCurr')
sys.path.insert(0, os.environ['OFT_PY'])
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit.ThinCurr import ThinCurr
from OpenFUSIONToolkit.ThinCurr.meshing import ThinCurr_periodic_toroid, build_regcoil_grid
from OpenFUSIONToolkit.ThinCurr.sensor import Mirnov, save_sensors

phases = {}


def peak_gib():
    '''Peak memory of this process so far'''
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024.**2


class timed:
    '''Context manager that times one phase'''
    def __init__(self, name):
        self.name = name

    def __enter__(self):
        self.start = time.perf_counter()

    def __exit__(self, *args):
        phases[self.name] = time.perf_counter() - self.start
        print('PHASE {0:28s} {1:10.3f} s  peak RSS {2:7.2f} GiB'.format(self.name, phases[self.name], peak_gib()), flush=True)


def time_matvec(tw, nrep=20):
    '''Median time of one product with the inductance matrix'''
    x = np.random.default_rng(1).random(tw.nelems)
    tw.apply_Lmat(x)
    times = []
    for _ in range(nrep):
        start = time.perf_counter()
        tw.apply_Lmat(x)
        times.append(time.perf_counter() - start)
    phases['matvec_median'] = float(np.median(times))
    print('PHASE matvec median {0:.3e} s min {1:.3e} max {2:.3e} ({3} reps)'.format(
        np.median(times), min(times), max(times), nrep), flush=True)


def run_regcoil(env, ntheta=64, nphi=64):
    '''REGCOIL example: cross-inductance and regularization matrices, then least squares'''
    shutil.copy(os.path.join(example_dir, 'REGCOIL', 'regcoil_out.li383.nc'), '.')
    with timed('mesh_generation'):
        coil_grid, nfp = build_regcoil_grid('regcoil_out.li383.nc', 'coil', ntheta, nphi, full_torus=False)
        coil_grid = ThinCurr_periodic_toroid(coil_grid, nfp, ntheta, nphi)
        plasma_grid, _ = build_regcoil_grid('regcoil_out.li383.nc', 'plasma', ntheta, nphi, full_torus=True)
        plasma_grid = ThinCurr_periodic_toroid(plasma_grid, 1, ntheta, nphi)
        coil_grid.write_to_file('thincurr_coil.h5')
        plasma_grid.write_to_file('thincurr_plasma.h5')
    with timed('setup'):
        coil = ThinCurr(env)
        coil.setup_model(mesh_file='thincurr_coil.h5')
        plasma = ThinCurr(env)
        plasma.setup_model(mesh_file='thincurr_plasma.h5')
    print('NELEMS', coil.nelems, plasma.nelems)
    with timed('cross_coupling_assembly'):
        coupling = coil.cross_coupling(plasma)
    with timed('condense'):
        coupling = coil_grid.condense_matrix(coupling, axis=0)
    with timed('regmat'):
        regmat = coil.get_regmat()
    regmat = coil_grid.condense_matrix(regmat[:, :int(regmat.shape[1]/nfp)], axis=0)
    # Fix the net currents as in the example
    matrix = np.hstack((coupling, 1.E-4*regmat))
    rhs = np.zeros(matrix.shape[1])
    ncol = coupling.shape[1]
    rhs[ncol-1] = 2.E-3
    matrix[:, ncol-1] *= 2.E-3
    rhs[ncol-2] = 1.E-13
    matrix[:, ncol-2] *= 1.E-13
    matrix[:, -2] = 0.0
    matrix[-2, -2] = 1.0
    print('LSTSQ shape', matrix.T.shape)
    with timed('numpy_lstsq'):
        np.linalg.lstsq(matrix.T, rhs, rcond=None)


def run_ports(env):
    '''Ports example with HODLR, or the direct time-dependent or frequency-response solver'''
    for name in ('thincurr_ex-ports.h5', 'oft_in.xml'):
        shutil.copy(os.path.join(example_dir, 'ports', name), '.')
    tw = ThinCurr(env)
    with timed('setup'):
        tw.setup_model(mesh_file='thincurr_ex-ports.h5', xml_filename='oft_in.xml')
        tw.setup_io()
    print('NELEMS', tw.nelems)
    probes = []
    for i, theta in enumerate(np.linspace(0., 2.*np.pi/20., 3)):
        probes.append(Mirnov(1.6*np.r_[np.cos(theta), np.sin(theta), 0.], np.r_[0., 0., 1.], 'Bz_{0}'.format(i+1)))
    save_sensors(probes)
    with timed('sensor_coil_coupling'):
        _, _, sensors = tw.compute_Msensor('floops.loc')
        coil_mutual = tw.compute_Mcoil()
    with timed('L_assembly'):
        tw.compute_Lmat(use_hodlr=(mode == 'hodlr'))
    time_matvec(tw)
    with timed('R_assembly'):
        tw.compute_Rmat()
    coil_currs = np.array([[0.0, 1.E6], [4.E-3, 0.0], [1.0, 0.0]])
    dt, nsteps = 2.E-4, 200
    if mode == 'hodlr':
        with timed('eigs_100_arpack'):
            _, eig_vecs = tw.get_eigs(100, False)
        with timed('td_200_steps'):
            tw.run_td(dt, nsteps, status_freq=10, coil_currs=coil_currs, sensor_obj=sensors, lin_tol=1.E-7, lin_rtol=1.E-3)
        with timed('B_operator_hodlr'):
            tw.compute_Bmat()
        with timed('plot_td_with_B'):
            tw.plot_td(nsteps, compute_B=True, sensor_obj=sensors)
        with timed('reduced_model_100'):
            tw.build_reduced_model(eig_vecs, compute_B=True, sensor_obj=sensors, filename='reduced.h5')
    elif mode == 'direct':
        # One step is almost only the factorization, so the difference gives the time per step
        for steps in (1, nsteps):
            with timed('td_direct_{0}_steps'.format(steps)):
                tw.run_td(dt, steps, status_freq=50, plot_freq=100000, coil_currs=coil_currs, sensor_obj=sensors, direct=True)
        with timed('B_operator_dense'):
            tw.compute_Bmat()
    else:
        driver = np.zeros((2, tw.nelems))
        driver[0, :] = coil_mutual[0, :]
        with timed('freq_response_direct'):
            tw.compute_freq_response(fdriver=driver, freq=1.E3, direct=True)


if mode not in ('hodlr', 'direct', 'freq', 'regcoil'):
    raise SystemExit('Unknown mode ' + mode)
oft_env = OFT_env(nthreads=nthreads)
if mode == 'regcoil':
    run_regcoil(oft_env)
else:
    run_ports(oft_env)
print('RESULT ' + json.dumps({'mode': mode, 'nthreads': nthreads, 'phases': phases, 'peak_gib': peak_gib()}))
