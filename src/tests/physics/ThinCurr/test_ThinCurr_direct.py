#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# ThinCurr tests: direct eigenvalue, frequency-response and time-dependent solvers (LAPACK, or on the GPU), and model
# reduction with a compressed inductance matrix, checked against the L and R matrices of the model
import os
import h5py
import numpy as np
import pytest
import scipy.linalg
from thincurr_testing import mp_run, mu0, test_dir, oft_testing
from test_ThinCurr_junctions import ring, write_pair
from OpenFUSIONToolkit.io import write_oft_xml
from OpenFUSIONToolkit.ThinCurr.coils import ThinCurr_Vcoil, ThinCurr_XML
from OpenFUSIONToolkit._interface import oftpy_dump_cov, oftpy_get_gpu_stats

FREQ = 5.E3
NEIGS = 12
# More vectors than are processed at once in products with a compressed matrix (64)
NBASIS = 70
# Time steps of time-dependent runs, as multiples of `DT`. The inverse is rebuilt when it changes
DT = 1.E-4
STEPS = np.r_[1.0, 1.0, 2.0, 2.0, 0.5, 1.0]


def run_steps(tw_model, voltages, timestep_cn, basepath):
    '''Currents after each step of a direct time-dependent run with voltages applied to all elements'''
    times = np.r_[0.0, np.cumsum(STEPS)]*DT
    tw_model.setup_io(basepath=basepath)
    tw_model.run_td(times=times, full_volts=np.hstack((np.r_[0.0, times[-1]][:, np.newaxis], voltages)), direct=True,
                    timestep_cn=timestep_cn, status_freq=100, plot_freq=1)
    currents = []
    for i in range(len(times)):
        with h5py.File(os.path.join(basepath, 'pThinCurr_{0:04d}.rst'.format(i)), 'r') as fid:
            currents.append(np.array(fid['U']).ravel())
    return np.array(currents)


def gpu_stats():
    '''GPU memory in use by OFT, and data moved to and from the GPU, in bytes'''
    stats = np.zeros((3,), dtype=np.int64)
    oftpy_get_gpu_stats(stats)
    return stats


def run_direct(mesh_file, xml_file, use_gpu, mp_q):
    '''Matrices of a model with its direct eigenmodes and frequency responses, and the inductance matrix reduced with
    HODLR compression, using one product for all vectors (reduced model) and one product for each vector. With an
    uncompressed matrix, also time-dependent runs with both time stepping methods, repeated to check that nothing is
    left over from an earlier run'''
    result = None
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.ThinCurr import ThinCurr
        myOFT = OFT_env(nthreads=-1, use_gpu=use_gpu)
        result = {'use_gpu': use_gpu}
        basepath = 'direct_td_{0}'.format('gpu' if use_gpu else 'cpu')
        for use_hodlr in (False, True):
            tw_model = ThinCurr(myOFT)
            if xml_file is None:
                tw_model.setup_model(mesh_file=mesh_file)
            else:
                tw_model.setup_model(mesh_file=mesh_file, xml_filename=xml_file)
            if use_hodlr:
                tw_model.set_hodlr_options(target_size=100)
            tw_model.compute_Mcoil()
            tw_model.compute_Lmat(use_hodlr=use_hodlr)
            tw_model.compute_Rmat()
            rng = np.random.default_rng(1)
            if use_hodlr:
                basis = rng.standard_normal((NBASIS, tw_model.nelems))
                reduced = tw_model.build_reduced_model(basis, filename='tCurr_reduced_direct.h5')
                products = np.array([tw_model.apply_Lmat(vec) for vec in basis])
                # First index is the vector L is applied to, as the compressed matrix is only symmetric to its tolerance
                result['L_reduced'] = (reduced.L, np.dot(products, basis.T))
            else:
                result['L'] = np.array(tw_model.Lmat)
                result['R'] = tw_model.Rmat.toarray()
                result['eigs'] = tw_model.get_eigs(NEIGS, direct=True)
                result['gpu_stats'] = [gpu_stats()]
                result['driver'] = rng.standard_normal((2, tw_model.nelems))
                result['fr'] = []
                for fr_limit in range(3):
                    result['fr'].append(tw_model.compute_freq_response(vdriver=result['driver'], freq=FREQ,
                                                                       fr_limit=fr_limit, direct=True))
                    result['gpu_stats'].append(gpu_stats())
                result['voltages'] = rng.standard_normal((2, tw_model.nelems))
                result['td'] = []
                for timestep_cn in (True, False, True):
                    result['td'].append(run_steps(tw_model, result['voltages'], timestep_cn, basepath))
                    result['gpu_stats'].append(gpu_stats())
                # The matrix is shared with Python, so it must still be there and unchanged
                result['L_after'] = np.array(tw_model.Lmat)
    except BaseException as e:
        print(e)
        result = None
    oftpy_dump_cov()
    mp_q.put(result)


@pytest.fixture(scope='module', params=(('torus', False), ('junction', False),
                                        pytest.param(('torus', True), marks=pytest.mark.gpu),
                                        pytest.param(('junction', True), marks=pytest.mark.gpu)),
                ids=('torus', 'junction', 'torus-gpu', 'junction-gpu'))
def direct_results(request):
    '''Results for a closed torus with two holes, and for a flanged ring with a junction, each with a V-coil, on the CPU
    and with GPU offload'''
    os.chdir(test_dir)
    mesh, use_gpu = request.param
    if use_gpu:
        oft_testing.skip_without_gpu()
    if mesh == 'torus':
        mesh_file, xml_file = 'tw_test-torus.h5', 'oft_in_direct.xml'
        vcoil = ThinCurr_Vcoil(name='VC', resistivity_per_length=1.E-5, radius=1.E-2)
        vcoil.add_circular_subcoil([1.5, 0.5])
        xml = ThinCurr_XML()
        xml.set_eta([10.0*mu0])
        xml.add_Vcoil(vcoil)
        write_oft_xml([xml], xml_file)
    else:
        files, _ = write_pair(*ring(), 'junction_direct', vcoil=True)
        mesh_file, xml_file = files[0], None
    result = mp_run(run_direct, (mesh_file, xml_file, use_gpu))
    assert result is not None  # Timeout, crash, or exception
    return result


@pytest.mark.coverage
def test_direct_eigs(direct_results):
    '''Slowest L/R eigenmodes from the direct solver are in descending order with unit length eigenvectors that
    satisfy L*v = lambda*R*v, and the eigenvalues match SciPy'''
    L, R = direct_results['L'], direct_results['R']
    # The direct solver relies on both matrices being symmetric
    assert np.abs(L-L.T).max() <= 1.E-14*np.abs(L).max()
    assert np.abs(R-R.T).max() <= 1.E-14*np.abs(R).max()
    eig_vals, eig_vecs = direct_results['eigs']
    assert np.all(np.diff(eig_vals) <= 0.0)
    assert np.allclose(np.linalg.norm(eig_vecs, axis=1), 1.0, rtol=0.0, atol=1.E-12)
    Lv = np.dot(eig_vecs, L)
    residual = Lv - eig_vals[:, np.newaxis]*np.dot(eig_vecs, R)
    assert np.all(np.linalg.norm(residual, axis=1) < 1.E-10*np.linalg.norm(Lv, axis=1))
    assert np.allclose(eig_vals, scipy.linalg.eigvalsh(L, R)[::-1][:NEIGS], rtol=1.E-10, atol=0.0)


@pytest.mark.coverage
@pytest.mark.parametrize('fr_limit', (0, 1, 2))
def test_direct_freq(direct_results, fr_limit):
    '''Direct frequency response satisfies (i*omega*L + R)*I = V, or its inductive (i*L) or resistive (R) limit'''
    L, R = direct_results['L'], direct_results['R']
    A = (2.0j*np.pi*FREQ*L + R, 1.0j*L, R.astype(complex))[fr_limit]
    driver, response = direct_results['driver'], direct_results['fr'][fr_limit]
    b = driver[0, :] + 1.0j*driver[1, :]
    x = response[0, :] + 1.0j*response[1, :]
    # Backward error, which does not depend on the conditioning of the matrix
    assert np.linalg.norm(np.dot(A, x)-b) < 1.E-13*np.linalg.norm(A)*np.linalg.norm(x)


@pytest.mark.coverage
@pytest.mark.parametrize('irun', (0, 1, 2), ids=('cn', 'be', 'cn_repeat'))
def test_direct_td(direct_results, irun):
    '''Currents after each step of time-dependent runs in which the time step changes match solutions with the matrices
    of the model, for Crank-Nicolson and backward Euler time steps'''
    L, R, currents = direct_results['L'], direct_results['R'], direct_results['td'][irun]
    assert np.array_equal(L, direct_results['L_after'])
    # Fraction of each step that uses values at its end
    implicit = (0.5, 1.0, 0.5)[irun]
    volts, times = direct_results['voltages'], np.r_[0.0, np.cumsum(STEPS)]
    expected = np.zeros(L.shape[0])
    for i, step in enumerate(STEPS):
        weight = ((1.0 - implicit)*times[i] + implicit*times[i+1])/times[-1]
        rhs = np.dot(L, expected) - (1.0 - implicit)*step*DT*np.dot(R, expected)
        rhs += step*DT*((1.0 - weight)*volts[0, :] + weight*volts[1, :])
        expected = np.linalg.solve(L + implicit*step*DT*R, rhs)
        assert np.linalg.norm(currents[i+1]-expected) < 1.E-10*np.linalg.norm(expected)


@pytest.mark.coverage
def test_direct_gpu_memory(direct_results):
    '''Each frequency-response (except with the `amd` backend) and time-dependent run uses the GPU only if offload is
    enabled, and leaves no memory allocated there'''
    stats, nbytes = np.array(direct_results['gpu_stats']), direct_results['L'].nbytes
    assert np.all(stats[:, 0] == 0)
    uploads = np.diff(stats[:, 1])
    if direct_results['use_gpu']:
        # At least one dense matrix for each frequency response (complex), and two for each time-dependent run
        assert np.all(uploads[3:] >= 2*nbytes)
        if oft_testing.gpu_backend() == 'amd':
            assert np.all(uploads[:3] == 0)  # Factorizations use the CPU
        else:
            assert np.all(uploads[:3] >= 2*nbytes)
    else:
        assert np.all(stats == 0)


@pytest.mark.coverage
def test_hodlr_reduction(direct_results):
    '''Inductance matrix of a reduced model built with a compressed inductance matrix equals the projection of
    products with one basis vector at a time'''
    L_reduced, L_ref = direct_results['L_reduced']
    assert np.allclose(L_reduced, L_ref, rtol=0.0, atol=1.E-12*np.abs(L_ref).max())


def write_eigs_input(neigs, indefinite):
    '''Input file for test_thin_wall_eigs'''
    os.chdir(test_dir)
    with open('oft_eigs.in', 'w+') as fid:
        fid.write('&runtime_options\n ppn=1\n debug=0\n test_run=T\n/\n\n')
        fid.write('&test_eigs_options\n neigs={0}\n indefinite={1}\n/\n'.format(neigs, 'T' if indefinite else 'F'))


@pytest.mark.coverage
@pytest.mark.parametrize('neigs', (4, 50))
def test_eigs_analytic(neigs):
    '''Some or all eigenmodes of L*v = lambda*R*v with R the 1D Laplacian (-1,2,-1) and L its inverse match the
    analytic solution, and the imaginary parts are set to zero'''
    write_eigs_input(neigs, False)
    assert oft_testing.run_OFT('./test_thin_wall_eigs oft_eigs.in', 1, 60)
    data = np.loadtxt('thin_wall_eigs.results')
    assert data.shape == (neigs, 52)
    # Eigenvalues of R are mu_k = 2 - 2*cos(k*pi/(n+1)), with sine eigenvectors shared by L
    modes = np.arange(1, neigs+1)*np.pi/51.0
    assert np.allclose(data[:, 0], (2.0 - 2.0*np.cos(modes))**-2, rtol=1.E-10, atol=0.0)
    assert np.all(data[:, 1] == 0.0)
    vecs = np.sin(np.outer(modes, np.arange(1, 51)))
    vecs /= np.linalg.norm(vecs, axis=1)[:, np.newaxis]
    # The sign of each eigenvector is arbitrary
    assert np.allclose(np.abs(np.sum(vecs*data[:, 2:], axis=1)), 1.0, rtol=0.0, atol=1.E-10)
    assert np.allclose(np.linalg.norm(data[:, 2:], axis=1), 1.0, rtol=0.0, atol=1.E-12)


@pytest.mark.coverage
def test_eigs_indefinite():
    '''The direct eigenvalue solver stops with an error if the resistance matrix is not positive definite'''
    write_eigs_input(4, True)
    assert oft_testing.run_OFT('./test_thin_wall_eigs oft_eigs.in', 1, 60, expect_abort='not positive definite')
