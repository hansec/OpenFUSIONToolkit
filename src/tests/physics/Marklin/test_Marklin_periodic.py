#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Marklin tests: vacuum field in one rotational period of a torus with a rectangular cross-section, which has
# the analytic solution B = flux/(height*log(R_max/R_min)*R) in the toroidal direction
import itertools
import numpy as np
import pytest
from marklin_testing import mp_run
from OpenFUSIONToolkit._interface import oftpy_dump_cov

NFP = 3
R_MIN, R_MAX, HEIGHT = 0.6, 1.4, 0.8
NX, NR, NPHI = 4, 4, 12  # Grid cells along the axis, radially, and toroidally (even, so points lie on z = 0)


def write_wedge(filename, copy_sign):
    '''Write a tet mesh of one period about the x-axis, centered on z = 0, with explicit pairs of periodic points

    The copied points are on the end of the period with z*copy_sign > 0.
    '''
    from OpenFUSIONToolkit.meshing import write_native_mesh

    def node_id(i, j, k):
        return (k*(NR+1) + j)*(NX+1) + i
    r = []
    for k, j, i in itertools.product(range(NPHI+1), range(NR+1), range(NX+1)):
        phi = copy_sign*(k/NPHI - 0.5)*2.0*np.pi/NFP
        rad = R_MIN + (R_MAX-R_MIN)*j/NR
        r.append([HEIGHT*(i/NX-0.5), rad*np.cos(phi), rad*np.sin(phi)])
    r = np.array(r)
    # Split each hex into the 6 tets sharing its main diagonal
    lc = []
    for i, j, k in itertools.product(range(NX), range(NR), range(NPHI)):
        for perm in itertools.permutations(range(3)):
            corner = [i, j, k]
            tet = [node_id(*corner)]
            for axis in perm:
                corner[axis] += 1
                tet.append(node_id(*corner))
            lc.append(tet)
    lc = np.array(lc)
    edges = r[lc[:,1:]] - r[lc[:,:1]]
    flip = np.linalg.det(edges) < 0.0
    lc[flip] = lc[flip][:,[0,1,3,2]]
    plane = np.arange((NR+1)*(NX+1))
    pairs = np.column_stack((plane + NPHI*plane.size, plane))
    write_native_mesh(filename, 'tet', r, lc, np.ones((lc.shape[0],)), periodic_info=pairs)


def analytic_field(r):
    '''Field for unit flux at each point [n,3]'''
    rad2 = r[:,1]**2 + r[:,2]**2
    return np.column_stack((np.zeros(rad2.shape), -r[:,2]/rad2, r[:,1]/rad2))/(HEIGHT*np.log(R_MAX/R_MIN))


def run_periodic(copy_sign, mp_q):
    '''Compute vacuum field and return maximum relative errors in the evaluated field and in the field saved for
    plotting, both at all plot points and at those on the periodic faces (None on failure)'''
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.Marklin import Marklin
        mesh_file = 'periodic_wedge.h5'
        write_wedge(mesh_file, copy_sign)
        taylor_solver = Marklin(OFT_env(nthreads=-1))
        taylor_solver.setup_model(mesh_file=mesh_file, order=2, minlev=1, periodic=True)
        taylor_solver.compute_vac(1, np.array([[0.0,1.0,0.0],]), np.array([[0.0,0.0,0.5],]))
        binterp_obj = taylor_solver.get_binterp(vac_facs=np.r_[1.0,])
        phi = np.linspace(-0.95, 0.95, 20)*np.pi/NFP
        pts = np.column_stack((0.1*np.ones(phi.shape), np.cos(phi), np.sin(phi)))
        b_eval = []
        for pt in pts:
            binterp_obj.cell.value = 0
            b_eval.append(binterp_obj.eval(pt).copy())
            assert binterp_obj.cell.value > 0
        b_exact = analytic_field(pts)
        err_eval = (np.linalg.norm(np.array(b_eval)-b_exact, axis=1)/np.linalg.norm(b_exact, axis=1)).max()
        #
        taylor_solver.setup_io(basepath='periodic_{0}'.format('pos' if copy_sign > 0 else 'neg'))
        taylor_solver.save_field(binterp_obj, 'B')
        plot_mesh = taylor_solver.build_XDMF()['marklin']['vmesh']
        r = plot_mesh.r
        b_exact = analytic_field(r)
        err = np.linalg.norm(plot_mesh.get_field('B')-b_exact, axis=1)/np.linalg.norm(b_exact, axis=1)
        periodic_face = abs(abs(np.arctan2(r[:,2], r[:,1])) - np.pi/NFP) < 1.E-5
        assert np.any(periodic_face)
        result = (err_eval, err.max(), err[periodic_face].max())
    except BaseException as e:
        print(e)
        result = None
    oftpy_dump_cov()
    mp_q.put(result)


@pytest.mark.coverage
@pytest.mark.parametrize("copy_sign", (1, -1))
def test_marklin_vac_periodic(copy_sign):
    '''Vacuum field evaluated and saved for plotting on a rotationally periodic domain, with the copied periodic
    points on either side of the domain'''
    results = mp_run(run_periodic, (copy_sign,))
    assert results is not None
    print("Relative errors (evaluated, saved, saved on periodic faces) = ", results)
    # Saved values are projected onto a coarse mesh, so nodal errors are larger (converges with resolution)
    assert results[0] < 1.E-2
    assert max(results[1:]) < 1.E-1
