#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# ThinCurr tests: products and iterative solvers with a compressed (HODLR) inductance matrix on the GPU, compared to
# the same runs on the CPU
import os
import h5py
import numpy as np
import pytest
from thincurr_testing import mp_run, mu0, test_dir, oft_testing
from test_ThinCurr_direct import gpu_stats
from test_ThinCurr_junctions import ring, write_pair
from OpenFUSIONToolkit.io import write_oft_xml
from OpenFUSIONToolkit.ThinCurr.coils import ThinCurr_Icoil, ThinCurr_Vcoil, ThinCurr_XML
from OpenFUSIONToolkit._interface import oftpy_dump_cov

FREQ = 5.E3
# Vectors in products with several vectors, not a multiple of the number that is processed at once (8)
NVEC = 11
# Time steps as multiples of `DT`. The preconditioner is computed again when the step changes
DT = 1.E-4
STEPS = np.r_[1.0, 1.0, 2.0, 2.0, 0.5, 1.0]
# Options of the preconditioner: default, single precision, two-level, and two-level in single precision
PRECONDITIONERS = ({}, {'pre_single': True}, {'pre_coarse': True, 'pre_neigs': 4},
                   {'pre_coarse': True, 'pre_neigs': 4, 'pre_single': True})
PRE_NAMES = ('double', 'single', 'coarse', 'coarse_single')


def run_hodlr(mesh_file, xml_file, use_gpu, mp_q):
    '''Products with the inductance matrix, frequency responses, and time-dependent runs with each preconditioner'''
    result = None
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.ThinCurr import ThinCurr
        myOFT = OFT_env(nthreads=-1, use_gpu=use_gpu)
        tw_model = ThinCurr(myOFT)
        if xml_file is None:
            tw_model.setup_model(mesh_file=mesh_file)
        else:
            tw_model.setup_model(mesh_file=mesh_file, xml_filename=xml_file)
        basepath = 'hodlr_td_{0}'.format('gpu' if use_gpu else 'cpu')
        tw_model.setup_io(basepath=basepath)
        tw_model.set_hodlr_options(target_size=100, aca_min_its=20, L_svd_tol=1.E-8, L_aca_rel_tol=0.05)
        # Compression starts from random rows, so the run on the GPU must read the matrix of the run on the CPU
        cache_file = 'hodlr_gpu.save'
        if (not use_gpu) and os.path.exists(cache_file):
            os.remove(cache_file)
        tw_model.compute_Mcoil()
        tw_model.compute_Lmat(use_hodlr=True, cache_file=cache_file)
        tw_model.compute_Rmat()
        rng = np.random.default_rng(1)
        result = {'use_gpu': use_gpu, 'fr': [], 'td': [], 'stats': [gpu_stats()]}
        #---Products with one and several vectors
        basis = rng.standard_normal((NVEC, tw_model.nelems))
        result['basis'] = basis
        result['products'] = np.array([tw_model.apply_Lmat(vec) for vec in basis])
        result['reduced'] = np.array(tw_model.build_reduced_model(basis, filename='tCurr_reduced_gpu.h5').L)
        #---Solvers
        times = np.r_[0.0, np.cumsum(STEPS)]*DT
        driver = rng.standard_normal((2, tw_model.nelems))
        voltages = rng.standard_normal((2, tw_model.nelems))
        full_volts = np.hstack((np.r_[0.0, times[-1]][:, np.newaxis], voltages))
        for options in PRECONDITIONERS:
            tw_model.set_hodlr_options(**dict({'pre_single': False, 'pre_coarse': False}, **options))
            responses = []
            # The two-level preconditioner is only used for time-dependent runs
            if not options.get('pre_coarse', False):
                for fr_limit in range(3):
                    responses.append(tw_model.compute_freq_response(vdriver=driver, freq=FREQ, fr_limit=fr_limit))
            result['fr'].append(responses)
            currents = []
            for timestep_cn in (True, False):
                tw_model.run_td(times=times, full_volts=full_volts, timestep_cn=timestep_cn, lin_tol=1.E-12,
                                lin_rtol=1.E-12, status_freq=1, plot_freq=1)
                for i in range(1, len(times)):
                    with h5py.File(os.path.join(basepath, 'pThinCurr_{0:04d}.rst'.format(i)), 'r') as fid:
                        currents.append(np.array(fid['U']).ravel())
            result['td'].append(np.array(currents))
            result['stats'].append(gpu_stats())
        #---The blocks are shared with the CPU code, so they must be unchanged
        result['product_after'] = tw_model.apply_Lmat(basis[0, :])
    except BaseException as e:
        print(e)
        result = None
    oftpy_dump_cov()
    mp_q.put(result)


def run_recompute(mesh_file, xml_file, use_gpu, mp_q):
    '''Matrices that are computed several times, with a product, a frequency response, and a time-dependent run
    after each time'''
    result = None
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.ThinCurr import ThinCurr
        myOFT = OFT_env(nthreads=-1, use_gpu=use_gpu)
        tw_model = ThinCurr(myOFT)
        tw_model.setup_model(mesh_file=mesh_file, xml_filename=xml_file)
        tw_model.setup_io(basepath='hodlr_recompute')
        tw_model.set_hodlr_options(target_size=100, aca_min_its=20, L_svd_tol=1.E-8, L_aca_rel_tol=0.05,
                                   B_svd_tol=1.E-3, B_aca_rel_tol=0.05, pre_coarse=True, pre_neigs=4)
        # Compression starts from random rows, so all matrices are read from the same file
        cache_file = 'hodlr_recompute.save'
        if os.path.exists(cache_file):
            os.remove(cache_file)
        tw_model.compute_Mcoil()
        rng = np.random.default_rng(1)
        vec = rng.standard_normal(tw_model.nelems)
        currents = np.ones((tw_model.n_icoils,))
        driver = rng.standard_normal((2, tw_model.nelems))
        volts = np.hstack((np.r_[0.0, 1.0][:, np.newaxis], driver))
        result = {'L': [], 'fr': [], 'td': [], 'B': [], 'R': [], 'stats': []}
        coil_mats = []
        for _ in range(4):
            tw_model.compute_Lmat(use_hodlr=True, cache_file=cache_file)
            tw_model.compute_Rmat()
            result['L'].append(tw_model.apply_Lmat(vec))
            result['R'].append(tw_model.Rmat.dot(vec))
            result['fr'].append(tw_model.compute_freq_response(vdriver=driver, freq=FREQ).ravel())
            tw_model.run_td(times=np.r_[0.0, 1.0, 2.0]*DT, full_volts=volts, lin_tol=1.E-12, lin_rtol=1.E-12,
                            status_freq=1, plot_freq=1)
            with h5py.File(os.path.join('hodlr_recompute', 'pThinCurr_0002.rst'), 'r') as fid:
                result['td'].append(np.array(fid['U']).ravel())
            # Matrices returned for the I-coils are not copies
            coil_mats.append(tw_model.compute_Bmat(cache_file='hodlr_recompute_B.save')[1])
            result['B'].append(tw_model.reconstruct_Bfield(vec, currents).ravel())
            result['stats'].append(gpu_stats())
            if len(coil_mats) == 1:
                coil_mat = coil_mats[0].copy()
        result['coil_mats'] = [np.array_equal(mat, coil_mat) for mat in coil_mats]
    except BaseException as e:
        print(e)
        result = None
    oftpy_dump_cov()
    mp_q.put(result)


def write_model(name):
    '''Write files for a closed torus with two holes, or a flanged ring with a junction, each with an I-coil and a
    V-coil'''
    if name == 'torus':
        mesh_file, xml_file = 'tw_test-torus.h5', 'oft_in_gpu.xml'
        icoil = ThinCurr_Icoil(name='IC')
        icoil.add_circular_subcoil([1.5, -0.5])
        vcoil = ThinCurr_Vcoil(name='VC', resistivity_per_length=1.E-5, radius=1.E-2)
        vcoil.add_circular_subcoil([1.5, 0.5])
        xml = ThinCurr_XML()
        xml.set_eta([10.0*mu0])
        xml.add_Icoil(icoil)
        xml.add_Vcoil(vcoil)
        write_oft_xml([xml], xml_file)
    else:
        files, _ = write_pair(*ring(), 'junction_gpu', vcoil=True)
        mesh_file, xml_file = files[0], None
    return mesh_file, xml_file


@pytest.fixture(scope='module', params=('torus', 'junction'))
def hodlr_results(request):
    '''Results on the CPU and GPU for each model'''
    os.chdir(test_dir)
    oft_testing.skip_without_gpu()
    mesh_file, xml_file = write_model(request.param)
    results = [mp_run(run_hodlr, (mesh_file, xml_file, use_gpu)) for use_gpu in (False, True)]
    assert all(result is not None for result in results)  # Timeout, crash, or exception
    return results


def max_error(value, ref):
    '''Largest relative difference between rows of two arrays'''
    return np.max(np.linalg.norm(value-ref, axis=-1)/np.linalg.norm(ref, axis=-1))


@pytest.mark.gpu
@pytest.mark.coverage
def test_hodlr_product(hodlr_results):
    '''Products of the inductance matrix with one and several vectors are the same on the CPU and GPU'''
    cpu, gpu = hodlr_results
    assert max_error(gpu['products'], cpu['products']) < 1.E-13
    assert max_error(gpu['reduced'], cpu['reduced']) < 1.E-12
    assert max_error(gpu['reduced'], np.dot(gpu['products'], gpu['basis'].T)) < 1.E-12
    # All solvers were used in between
    assert max_error(gpu['product_after'], gpu['products'][0, :]) < 1.E-13


@pytest.mark.gpu
@pytest.mark.coverage
@pytest.mark.parametrize('ipre', (0, 1), ids=PRE_NAMES[:2])
@pytest.mark.parametrize('fr_limit', (0, 1, 2))
def test_hodlr_freq(hodlr_results, fr_limit, ipre):
    '''Frequency responses, and their inductive and resistive limits, are the same on the CPU and GPU'''
    cpu, gpu = hodlr_results
    responses = [np.dot([1.0, 1.0j], result['fr'][ipre][fr_limit]) for result in hodlr_results]
    assert max_error(responses[1], responses[0]) < 1.E-6


@pytest.mark.gpu
@pytest.mark.coverage
@pytest.mark.parametrize('ipre', range(4), ids=PRE_NAMES)
def test_hodlr_td(hodlr_results, ipre):
    '''Currents after each step of time-dependent runs in which the time step changes are the same on the CPU and GPU,
    for Crank-Nicolson and backward Euler time steps'''
    cpu, gpu = hodlr_results
    assert max_error(gpu['td'][ipre], cpu['td'][ipre]) < 1.E-8


@pytest.mark.gpu
@pytest.mark.coverage
def test_hodlr_gpu_memory(hodlr_results):
    '''The GPU is only used if offload is enabled, and only data of the matrices stays there after each run'''
    cpu, gpu = hodlr_results
    assert np.all(np.array(cpu['stats']) == 0)
    stats = np.array(gpu['stats'])
    assert stats[0, 0] == 0
    assert stats[1, 0] > 0
    assert np.all(stats[1:, 0] == stats[1, 0])
    assert np.all(np.diff(stats[:, 1]) > 0)


@pytest.mark.coverage
@pytest.mark.parametrize('use_gpu', (False, pytest.param(True, marks=pytest.mark.gpu)), ids=('cpu', 'gpu'))
@pytest.mark.parametrize('model', ('torus', 'junction'))
def test_hodlr_recompute(model, use_gpu):
    '''Matrices that are computed again give the same results, and the previous ones do not stay in GPU memory'''
    os.chdir(test_dir)
    if use_gpu:
        oft_testing.skip_without_gpu()
    if os.path.exists('hodlr_recompute_B.save'):
        os.remove('hodlr_recompute_B.save')
    result = mp_run(run_recompute, (*write_model(model), use_gpu))
    assert result is not None  # Timeout, crash, or exception
    for name, tol in (('L', 1.E-13), ('R', 1.E-14), ('B', 1.E-13), ('fr', 1.E-8), ('td', 1.E-8)):
        assert max_error(np.array(result[name]), result[name][0]) < tol
    assert all(result['coil_mats'])
    memory = np.array(result['stats'])[:, 0]
    assert (memory[0] > 0) == use_gpu
    assert np.all(memory == memory[0])


@pytest.mark.gpu
@pytest.mark.coverage
@pytest.mark.parametrize('junction', (False, True), ids=('no_junction', 'junction'))
def test_hodlr_blocks(junction):
    '''Products and preconditioners for a synthetic matrix with all types of blocks are the same on the CPU and GPU, for
    each application, and vectors stay on the GPU between them'''
    os.chdir(test_dir)
    if os.path.isfile('thin_wall_hodlr.results'):
        os.remove('thin_wall_hodlr.results')
    with open('oft_hodlr.in', 'w+') as fid:
        fid.write('&runtime_options\n ppn=1\n debug=0\n test_run=T\n use_gpu=T\n gpu_min_vec_size=0\n/\n\n')
        fid.write('&test_hodlr_options\n junction={0}\n/\n'.format('T' if junction else 'F'))
    assert oft_testing.run_OFT('./test_thin_wall_hodlr oft_hodlr.in', 1, 60)
    with open('thin_wall_hodlr.results', 'r') as fid:
        nfail, ncheck = [int(val) for val in fid.readline().split()]
    assert (nfail == 0) and (ncheck > 100)
