#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: ITER free-boundary equilibrium, wall modes, linear stability, and equilibrium I/O
import os
import pytest
import numpy as np
from tokamaker_testing import (mp_run, validate_dict, validate_eqdsk, validate_ifile, ifile_errors, ITER_eq_dict, test_dir,
                               create_ITER_mesh, setup_ITER_gs, set_ITER_constraints, solve_ITER_eq)
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.util import mu0
from OpenFUSIONToolkit.TokaMaker.util import create_power_flux_fun


def run_ITER_case(mesh_resolution,fe_orders,test_type,helicity,mp_q):
    try:
        create_ITER_mesh(mesh_resolution)
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    mygs = None
    myOFT = OFT_env(nthreads=-1)
    # Several orders build several TokaMaker objects in one OFT environment (see test_ITER_concurrent)
    for fe_order in fe_orders:
        mygs_last = mygs
        # Negative helicity reverses the toroidal field
        mygs = setup_ITER_gs(myOFT,fe_order,F0=helicity*5.3*6.2)
        if test_type == 'wall_circuit':
            from OpenFUSIONToolkit.TokaMaker.util import WallModeCircuit, eval_poloidal_field
            wall = WallModeCircuit(mygs,10)
            # The modes diagonalize the conductors' inductance: largest off-diagonal linkage relative to the diagonal
            Lmat = np.array([wall.linkage(psi) for psi in wall.psi])
            offdiag = abs(Lmat-np.diag(np.diag(Lmat))).max()/np.diag(Lmat).max()
            # Mode currents held in a vacuum solve with the coils off reproduce the modes' own flux (MA-scale
            # currents: the vacuum solve leaves an absolute flux error of about 1E-5 Wb/rad)
            x = 1.E6*np.linspace(1.0,-1.0,10)
            mygs.set_coil_currents({})
            wall.set_currents(x)
            mygs.solve(vacuum=True)
            psi_err = np.linalg.norm(mygs.get_psi(False)-np.dot(x,wall.psi))/np.linalg.norm(np.dot(x,wall.psi))
            # Cell areas against TokaMaker's area integral; poloidal field of the solved flux against its B evaluator
            area_err = abs(mygs.get_cell_geometry()[0].sum()/mygs.compute_area_integral(np.ones(mygs.np))-1.0)
            pts = np.array([[4.0,0.0],[6.2,0.5],[8.0,-1.0],[5.5,3.0]])
            _, Br, Bz = eval_poloidal_field(mygs,mygs.get_psi(False),pts)
            field = mygs.get_field_eval('B')
            B_ref = np.array([field.eval(pt) for pt in pts])
            B_err = np.hypot(Br-B_ref[:,0],Bz-B_ref[:,2]).max()/np.hypot(B_ref[:,0],B_ref[:,2]).max()
            mp_q.put([{'Tau_w': wall.tau[:5], 'LR_err': abs(wall.L/wall.R/wall.tau-1.0).max(),
                       'offdiag': offdiag, 'psi_err': psi_err, 'area_err': area_err, 'B_err': B_err}])
            oftpy_dump_cov()
            return
        if test_type.startswith('eig'):
            if test_type == 'eig_dep':
                # Deprecated interface returns 1/tau as (real, imaginary) pairs
                eig_vals, _ = mygs.eig_wall(10)
                mp_q.put([{'Tau_w': 1.0/eig_vals[:5,0]}])
            else:
                eig_vals, _ = mygs.compute_wall_modes(10)
                mp_q.put([{'Tau_w': eig_vals[:5]}])
            oftpy_dump_cov()
            return
        set_ITER_constraints(mygs)
        try:
            EQ_obj, nl_its = solve_ITER_eq(mygs)
        except ValueError:
            mp_q.put(None)
            return
        if test_type.startswith('stab'):
            if test_type == 'stab_dep':
                eig_vals, eig_modes = mygs.eig_td(-1.E2,10,False)
                growth_rates = -eig_vals[:,0]
            else:
                growth_rates, eig_modes = mygs.compute_linear_stability(1.E2,10,False)
            # Seed a brief nonlinear evolution with 1% of the unstable (vertical) mode, with its sign fixed by the
            # largest mode amplitude above the magnetic axis
            _, Z0 = mygs.o_point
            psi0 = mygs.get_psi(False)
            upper = mygs.r[:,1] > Z0
            eig_sign = eig_modes[0,upper][abs(eig_modes[0,upper]).argmax()]
            psi_ic = psi0-0.01*eig_modes[0,:]*(mygs.psi_bounds[1]-mygs.psi_bounds[0])/eig_sign
            mygs.set_psi(psi_ic)
            mygs.set_saddles(None)
            mygs.set_isoflux(None)
            # Ten steps per e-folding time of the instability, run for one e-folding time
            dt = 0.1/abs(growth_rates[0])
            mygs.setup_td(dt,1.E-13,1.E-11)
            sim_time = 0.0
            for i in range(10):
                sim_time, _, _, _, _ = mygs.step_td(sim_time,dt)
            psi1 = mygs.get_psi(False)
            mp_q.put([{'gamma': growth_rates[:5], 'nl_change': np.linalg.norm(psi1-psi0)}])
            oftpy_dump_cov()
            return
        mygs.save_eqdsk('test.eqdsk',lcfs_pressure=6.E4)
        if test_type == 'io':
            # A reloaded equilibrium must already be converged (one nonlinear iteration)
            EQ_obj.save_TokaMaker('test_eq.h5')
            mygs.init_psi(6.3, 0.5, 2.0, 1.4, 0.0)
            mygs.replace_eq(source_file='test_eq.h5')
            EQ_obj = mygs.copy_eq()
            _, nl_its = mygs.solve(return_its=True)
        eq_info = EQ_obj.get_stats(li_normalization='ITER')
        Lmat = mygs.get_coil_Lmat()
        eq_info['LCS1'] = Lmat[mygs.coil_sets['CS1U']['id'],mygs.coil_sets['CS1U']['id']]
        eq_info['MCS1_plasma'] = Lmat[mygs.coil_sets['CS1U']['id'],-1]
        eq_info['Lplasma'] = Lmat[-1,-1]
        eq_info['nl_its'] = nl_its
        fsa = EQ_obj.get_fsa(psi=np.r_[0.25, 0.5, 0.9])
        for key in ('q', 'F', 'dV/dPsi', '<|grad psi|>', '<|grad psi|^2>', '<Bp^2>',
                    '<1/B^2>', 'R_min', 'R_max', 'Z_min', 'Z_max', 'R_at_Zmin', 'R_at_Zmax'):
            eq_info['fsa_' + key] = fsa[key].tolist()
    # Deleting the previous object exercises TokaMaker cleanup while another instance is live
    if mygs_last is not None:
        del mygs_last
    mygs.save_eqdsk('tokamaker.eqdsk',nr=64,nz=64,lcfs_pad=0.001)
    mygs.save_ifile('tokamaker.ifile',npsi=64,ntheta=64,lcfs_pad=0.001)
    mygs.save_ifile('tokamaker_ext.ifile',npsi=64,ntheta=64,lcfs_pad=0.001,profile_derivs=True,psi_bounds=True)
    eq_info.update(ifile_errors(mygs,'tokamaker_ext.ifile'))
    mygs.save_ifile('tokamaker_axis.ifile',npsi=64,ntheta=64,lcfs_pad=0.001,psi_bounds=True,profile_derivs=True,axis_pack=1.E-4)
    eq_info['ifile_psi_err_axis'] = ifile_errors(mygs,'tokamaker_axis.ifile')['ifile_psi_err']
    mp_q.put([eq_info])
    oftpy_dump_cov()


def ITER_eq_dict_helicity(helicity):
    eq_dict = ITER_eq_dict.copy()
    eq_dict['tflux'] *= helicity
    eq_dict['dflux'] *= helicity
    eq_dict['q_0'] *= helicity
    eq_dict['q_95'] *= helicity
    # `q` and `F` follow the sign of F0; the other `fsa_*` entries do not. The copy is shallow, so
    # rebind these lists rather than scaling them in place.
    eq_dict['fsa_q'] = [val*helicity for val in eq_dict['fsa_q']]
    eq_dict['fsa_F'] = [val*helicity for val in eq_dict['fsa_F']]
    return eq_dict


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3))
def test_ITER_eig(order):
    '''L/R decay times of the slowest ITER vacuum vessel eddy-current modes from the current and deprecated
    wall-mode interfaces, against reference values'''
    exp_dict = {
        'Tau_w': [6.619977E-01, 3.479492E-01, 2.554444E-01, 1.910381E-01, 1.782464E-01]
    }
    results = mp_run(run_ITER_case,(1.0,(order,),'eig',1.0))
    assert validate_dict(results,exp_dict)
    results = mp_run(run_ITER_case,(1.0,(order,),'eig_dep',1.0))
    assert validate_dict(results,exp_dict)


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3))
def test_ITER_wall_circuit(order):
    '''Lumped circuit of the ITER vacuum vessel from its wall modes (WallModeCircuit): mode time constants against
    the wall-mode reference values, diagonal mode inductance, L = tau R, and mode currents held in a vacuum solve;
    also the cell geometry and poloidal-field evaluation helpers'''
    exp_dict = {
        'Tau_w': [6.619977E-01, 3.479492E-01, 2.554444E-01, 1.910381E-01, 1.782464E-01]
    }
    results = mp_run(run_ITER_case,(1.0,(order,),'wall_circuit',1.0))
    assert validate_dict(results,exp_dict)
    assert results[0]['LR_err'] < 1.E-10
    assert results[0]['offdiag'] < 1.E-3
    assert results[0]['psi_err'] < 1.E-4
    assert results[0]['area_err'] < 1.E-10
    assert results[0]['B_err'] < 1.E-6


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3))
def test_ITER_stability(order):
    '''Linearized axisymmetric stability of the ITER equilibrium with the vessel (current and deprecated
    interfaces), then a short time-dependent run seeded with the unstable vertical mode; growth rates and the
    nonlinear flux change are compared to reference values'''
    exp_dict = {
        'gamma': [12.3620, -1.83981, -3.41613, -5.12470, -6.53393],
        'nl_change': [18.421737542246518, 27.49498837155886][order-2]
    }
    results = mp_run(run_ITER_case,(1.0,(order,),'stab',1.0),timeout=90)
    assert validate_dict(results,exp_dict)
    results = mp_run(run_ITER_case,(1.0,(order,),'stab_dep',1.0),timeout=90)
    assert validate_dict(results,exp_dict)


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3))
@pytest.mark.parametrize("helicity", (1.0,-1.0))
def test_ITER_eq(order,helicity):
    '''Free-boundary ITER H-mode equilibrium with shape, X-point, and coil regularization targets, for both
    toroidal field directions: global and flux-surface quantities, coil inductances, and the written gEQDSK and
    i-file are compared to reference values. The optional i-file records (FF', P', psi bounds) and axis packing
    are checked against the equilibrium itself'''
    from OpenFUSIONToolkit.TokaMaker.util import read_ifile
    eq_dict = ITER_eq_dict_helicity(helicity)
    eq_dict['l_i_std'] = 1.1532768229095525 # Both l_i forms are always returned
    eq_dict['l_i_iter'] = eq_dict['l_i']
    results = mp_run(run_ITER_case,(1.0,(order,),'',helicity))
    assert validate_dict(results,eq_dict)
    assert validate_eqdsk('tokamaker.eqdsk','ITER_test.eqdsk',helicity)
    assert validate_ifile('tokamaker.ifile','ITER_test.ifile',helicity)
    # Optional records are written only on request and leave the others unchanged
    ifile = read_ifile(os.path.join(test_dir,'tokamaker.ifile'))
    ifile_ext = read_ifile(os.path.join(test_dir,'tokamaker_ext.ifile'))
    assert ('ffp' not in ifile) and ('psi_bounds' not in ifile)
    assert all(np.array_equal(ifile[key],ifile_ext[key]) for key in ifile)
    # Records after the known ones are ignored (here a repeat of the last, 2-value record)
    with open(os.path.join(test_dir,'tokamaker_ext.ifile'),'rb') as fid:
        content = fid.read()
    with open(os.path.join(test_dir,'tokamaker_trail.ifile'),'wb') as fid:
        fid.write(content + content[-24:])
    ifile_trail = read_ifile(os.path.join(test_dir,'tokamaker_trail.ifile'))
    assert all(np.array_equal(ifile_ext[key],ifile_trail[key]) for key in ifile_ext)
    # i-file points lie on their flux surfaces; FF', P' and psi bounds match the equilibrium
    assert results[0]['ifile_psi_err'] < 1.E-10
    assert results[0]['ifile_ffp_err'] < 1.E-10
    assert results[0]['ifile_pp_err'] < 1.E-10
    assert results[0]['ifile_bounds_err'] < 1.E-12
    # Axis zone: first surface at axis_pack, spacing growing smoothly into the LCFS-packed points
    ifile_axis = read_ifile(os.path.join(test_dir,'tokamaker_axis.ifile'))
    x = (ifile_axis['psi']-ifile_axis['psi_bounds'][0])/(ifile_axis['psi_bounds'][1]-ifile_axis['psi_bounds'][0])
    dx = np.diff(x)
    assert abs(x[1]-1.E-4) < 1.E-10
    assert np.all(dx > 0) and np.max(dx[1:]/dx[:-1]) < 1.7
    assert results[0]['ifile_psi_err_axis'] < 1.E-10


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3))
@pytest.mark.parametrize("helicity", (1.0,-1.0))
def test_ITER_eq_io(order,helicity):
    '''ITER equilibrium saved to a TokaMaker file and loaded back with replace_eq: the reloaded state matches the
    reference and is already converged (one nonlinear iteration)'''
    eq_dict = ITER_eq_dict_helicity(helicity)
    eq_dict['nl_its'] = 1
    results = mp_run(run_ITER_case,(1.0,(order,),'io',helicity))
    assert validate_dict(results,eq_dict)


def test_ITER_concurrent():
    '''Two TokaMaker objects of different element order created in sequence in one OFT environment, with the
    first deleted while the second is live; the final equilibrium must match the reference'''
    results = mp_run(run_ITER_case,(1.0,(2,3),'',1.0))
    assert validate_dict(results,ITER_eq_dict)



def run_ITER_jfnk_case(pax_scale,mp_q):
    '''Solve the ITER equilibrium (axis pressure scaled by `pax_scale`) with the shape targets, from the same initial
    guess, with the Picard iteration (solve) and the JFNK solver (solve_jfnk), and report their differences. Then,
    from that solution, solve with the coils held fixed and a lower Ip target, which the Picard iteration does not
    converge for (vertical instability), and check the result is a converged Picard state (one iteration)'''
    try:
        create_ITER_mesh(1.0)
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    myOFT = OFT_env(nthreads=-1)
    mygs = setup_ITER_gs(myOFT,2)
    set_ITER_constraints(mygs,P0_target=6.2E5*pax_scale)
    mygs.settings.nl_tol = 1.E-10
    mygs.settings.maxits = 200
    mygs.update_settings()

    def get_state():
        stats = mygs.get_stats()
        coils, _ = mygs.get_coil_currents()
        return stats, np.array([coils[key] for key in sorted(coils)]), mygs.get_psi(False)

    results = {}
    try:
        # Shape targets (coil currents set by the target fit), both from the same initial guess
        solve_ITER_eq(mygs)
        picard_state = get_state()
        mygs.init_psi(6.3, 0.5, 2.0, 1.4, 0.0)
        _, results['nl_its'], _ = mygs.solve_jfnk(1.E-10,1.E-9,return_its=True)
        jfnk_state = get_state()
        results['Ip'] = jfnk_state[0]['Ip']
        results['psi_err'] = abs(jfnk_state[2]-picard_state[2]).max()/abs(picard_state[2]).max()
        results['coil_err'] = abs(jfnk_state[1]-picard_state[1]).max()/abs(picard_state[1]).max()
        results['stat_err'] = max(abs(jfnk_state[0][key]/picard_state[0][key]-1.0)
                                  for key in ('Ip','beta_pol','l_i','kappa','q_95'))
        # Fixed coils (no shape targets) with a lower Ip target
        mygs.set_isoflux(None)
        mygs.set_saddles(None)
        mygs.set_targets(Ip=14.E6,pax=6.2E5*pax_scale)
        mygs.solve_jfnk(1.E-10,1.E-9)
        fixed_state = get_state()
        results['fixed_Ip'] = fixed_state[0]['Ip']
        results['fixed_coil_err'] = abs(fixed_state[1]-jfnk_state[1]).max()/abs(jfnk_state[1]).max()
        _, results['fixed_picard_its'] = mygs.solve(return_its=True)
    except ValueError as e:
        print(e)
        mp_q.put(None)
        return
    mp_q.put([results])
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("pax_scale", (1.0,2.0))
def test_ITER_jfnk(pax_scale):
    '''Free-boundary ITER equilibrium with the static JFNK solver (solve_jfnk): with the shape targets it must match
    the Picard solution from the same initial guess, and with the coils held fixed it must give a converged Picard
    state. At twice the axis pressure the FF' scale is negative, where the Ip target must still be applied'''
    results = mp_run(run_ITER_jfnk_case,(pax_scale,),timeout=120)
    assert results is not None
    results = results[0]
    print(results)
    assert results['nl_its'] <= 6
    assert abs(results['Ip']/15.6E6-1.0) < 1.E-8
    assert results['psi_err'] < 1.E-7
    assert results['stat_err'] < 1.E-6
    assert results['coil_err'] < 1.E-6
    # Coil currents are held fixed without shape targets
    assert abs(results['fixed_Ip']/14.E6-1.0) < 1.E-8
    assert results['fixed_coil_err'] < 1.E-12
    assert results['fixed_picard_its'] == 1


def run_ITER_jfnk_iron_case(mp_q):
    '''Solve the ITER equilibrium with an iron core inside the central solenoid with the static JFNK solver
    (solve_jfnk), which sets the iron permeability from the flux in each residual evaluation, and report how far the
    result is from a converged state of the Picard iteration (solve), with the permeability left by solve_jfnk and
    after a relaxed permeability update (update_mu)'''
    try:
        create_ITER_mesh(1.0,filename='ITER_iron_mesh.h5',iron_core=True)
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    myOFT = OFT_env(nthreads=-1)
    mygs = setup_ITER_gs(myOFT,2,mesh_file='ITER_iron_mesh.h5')
    set_ITER_constraints(mygs)
    mygs.settings.nl_tol = 1.E-10
    mygs.settings.maxits = 200
    mygs.update_settings()

    def get_state():
        coils, _ = mygs.get_coil_currents()
        return mygs.get_psi(False), np.array([coils[key] for key in sorted(coils)])

    results = {}
    try:
        # Initial guess: Picard solution without iron (unit permeability) and one relaxed permeability update
        solve_ITER_eq(mygs)
        mygs.update_mu()
        _, results['nl_its'], _ = mygs.solve_jfnk(1.E-10,1.E-9,return_its=True)
        results['Ip'] = mygs.get_stats()['Ip']
        jfnk_psi, jfnk_coils = get_state()
        # Picard iteration with the permeability for the JFNK solution
        _, results['picard_its'] = mygs.solve(return_its=True)
        psi, coils = get_state()
        results['picard_psi_err'] = abs(psi-jfnk_psi).max()/abs(jfnk_psi).max()
        results['picard_coil_err'] = abs(coils-jfnk_coils).max()/abs(jfnk_coils).max()
        # Relaxed permeability update (unchanged at a self-consistent solution) and Picard iteration
        mygs.update_mu()
        _, results['mu_its'] = mygs.solve(return_its=True)
        psi, coils = get_state()
        results['mu_psi_err'] = abs(psi-jfnk_psi).max()/abs(jfnk_psi).max()
        results['mu_coil_err'] = abs(coils-jfnk_coils).max()/abs(jfnk_coils).max()
        # Fixed coils (no shape targets) with a lower Ip target, then the same Picard checks
        mygs.set_psi(jfnk_psi)
        mygs.set_isoflux(None)
        mygs.set_saddles(None)
        mygs.set_targets(Ip=14.E6,pax=6.2E5)
        _, start_coils = get_state()
        mygs.solve_jfnk(1.E-10,1.E-9)
        results['fixed_Ip'] = mygs.get_stats()['Ip']
        fixed_psi, fixed_coils = get_state()
        results['fixed_coil_err'] = abs(fixed_coils-start_coils).max()/abs(start_coils).max()
        _, results['fixed_picard_its'] = mygs.solve(return_its=True)
        results['fixed_picard_psi_err'] = abs(mygs.get_psi(False)-fixed_psi).max()/abs(fixed_psi).max()
        mygs.update_mu()
        _, results['fixed_mu_its'] = mygs.solve(return_its=True)
        results['fixed_mu_psi_err'] = abs(mygs.get_psi(False)-fixed_psi).max()/abs(fixed_psi).max()
    except ValueError as e:
        print(e)
        mp_q.put(None)
        return
    mp_q.put([results])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_ITER_jfnk_iron():
    '''Free-boundary ITER equilibrium with a (saturated) iron core with the static JFNK solver (solve_jfnk): the result
    must be a converged state of the Picard iteration (solve) with its permeability, and remain one after a permeability
    update (update_mu), so it is a self-consistent solution of the nonlinear permeability. The same holds with the
    coils held fixed and a lower Ip target'''
    results = mp_run(run_ITER_jfnk_iron_case,(),timeout=120)
    assert results is not None
    results = results[0]
    print(results)
    assert results['nl_its'] <= 6
    assert abs(results['Ip']/15.6E6-1.0) < 1.E-8
    assert results['picard_its'] == 1
    assert results['picard_psi_err'] < 1.E-8
    assert results['picard_coil_err'] < 1.E-8
    assert results['mu_its'] == 1
    assert results['mu_psi_err'] < 1.E-8
    assert results['mu_coil_err'] < 1.E-8
    assert abs(results['fixed_Ip']/14.E6-1.0) < 1.E-8
    assert results['fixed_coil_err'] < 1.E-12
    assert results['fixed_picard_its'] == 1
    assert results['fixed_picard_psi_err'] < 1.E-8
    assert results['fixed_mu_its'] == 1
    assert results['fixed_mu_psi_err'] < 1.E-8


def run_ITER_iron_anderson_case(mp_q):
    '''Solve the ITER equilibrium with an iron core inside the central solenoid with the accelerated outer
    permeability iteration (solve_iron) and with the static JFNK solver (solve_jfnk) from the same initial guess, and
    report their differences and how far the solve_iron result is from a converged state of the Picard iteration
    after an undamped permeability update. Also checks that the hybrid update without damping is a fixed point there'''
    try:
        create_ITER_mesh(1.0,filename='ITER_iron_mesh.h5',iron_core=True)
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    myOFT = OFT_env(nthreads=-1)
    mygs = setup_ITER_gs(myOFT,2,mesh_file='ITER_iron_mesh.h5')
    set_ITER_constraints(mygs)
    mygs.settings.nl_tol = 1.E-10
    mygs.settings.maxits = 200
    mygs.update_settings()

    def get_state():
        coils, _ = mygs.get_coil_currents()
        return mygs.get_psi(False), np.array([coils[key] for key in sorted(coils)])

    results = {}
    try:
        # Initial guess: Picard solution without iron (unit permeability)
        solve_ITER_eq(mygs)
        psi0 = mygs.get_psi(False)
        mu0 = mygs.get_mu()
        _, results['outer_its'], _ = mygs.solve_iron(tol=1.E-9,return_its=True)
        results['Ip'] = mygs.get_stats()['Ip']
        iron_psi, iron_coils = get_state()
        iron_mu = mygs.get_mu()
        # Undamped permeability updates (plain and hybrid) and Picard iteration
        mygs.update_mu(damping=0.0)
        _, results['mu_its'] = mygs.solve(return_its=True)
        psi, _ = get_state()
        results['mu_psi_err'] = abs(psi-iron_psi).max()/abs(iron_psi).max()
        mygs.update_mu(damping=0.0,hybrid=True)
        results['hybrid_mu_err'] = abs(mygs.get_mu()/iron_mu-1.0).max()
        # JFNK from the same initial guess (Picard solution with unit permeability), with the default solve_iron
        # warm-up and without it
        for tag, warmup in (('jfnk', 1.E-1), ('jfnk_nowarm', 0)):
            mygs.set_mu(mu0)
            mygs.set_psi(psi0)
            _, results[tag+'_its'], _ = mygs.solve_jfnk(1.E-10,1.E-9,return_its=True,iron_warmup=warmup)
            psi, coils = get_state()
            results[tag+'_psi_err'] = abs(psi-iron_psi).max()/abs(iron_psi).max()
            results[tag+'_coil_err'] = abs(coils-iron_coils).max()/abs(iron_coils).max()
            results[tag+'_mu_err'] = abs(mygs.get_mu()/iron_mu-1.0).max()
    except ValueError as e:
        print(e)
        mp_q.put(None)
        return
    mp_q.put([results])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_ITER_iron_anderson():
    '''Free-boundary ITER equilibrium with a (saturated) iron core with the accelerated outer permeability iteration
    (solve_iron): the result must be a converged state of the Picard iteration (solve) after a permeability update
    (update_mu), with or without the hybrid H/B form, and match the static JFNK solution (solve_jfnk) started from the
    Picard solution with unit permeability, with and without the solve_iron warm-up of solve_jfnk'''
    results = mp_run(run_ITER_iron_anderson_case,(),timeout=120)
    assert results is not None
    results = results[0]
    print(results)
    assert results['outer_its'] <= 20
    assert abs(results['Ip']/15.6E6-1.0) < 1.E-8
    assert results['mu_its'] <= 3
    assert results['mu_psi_err'] < 1.E-8
    assert results['hybrid_mu_err'] < 1.E-8
    for tag in ('jfnk', 'jfnk_nowarm'):
        assert results[tag+'_psi_err'] < 1.E-8
        assert results[tag+'_coil_err'] < 1.E-8
        assert results[tag+'_mu_err'] < 1.E-8
    assert results['jfnk_its'] <= results['jfnk_nowarm_its']

def run_ITER_jfnk_targets_case(case,mp_q):
    '''Solve the ITER equilibrium with one type of global target with the Picard iteration (solve) and the JFNK
    solver (solve_jfnk) from the same initial guess and report their differences. The Picard iteration does not
    converge from the initial guess with a Dflux target, so there the JFNK result is checked as a converged Picard
    state instead'''
    try:
        create_ITER_mesh(1.0)
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    myOFT = OFT_env(nthreads=-1)
    mygs = setup_ITER_gs(myOFT,2)
    set_ITER_constraints(mygs)
    mygs.settings.nl_tol = 1.E-10
    mygs.settings.maxits = 200
    if case == 'soft':
        mygs.settings.ffp_target_weight = 1.0/(0.01*15.6E6*mu0)
        mygs.settings.pp_target_weight = 1.0/(0.05*6.2E5*mu0)
    mygs.update_settings()

    def get_state():
        stats = mygs.get_stats()
        coils, _ = mygs.get_coil_currents()
        return stats, np.array([coils[key] for key in sorted(coils)]), mygs.get_psi(False)

    results = {}
    try:
        if case == 'Ip_ratio':
            mygs.set_targets(Ip=15.6E6,Ip_ratio=1.0)
        elif case == 'estore':
            mygs.set_targets(Ip=15.6E6,estore=2.67E8)
        elif case == 'R0':
            mygs.set_targets(Ip=15.6E6,R0=6.4)
        elif case == 'Dflux':
            mygs.set_targets(Ip=15.6E6,Dflux=1.69)
        if case == 'R0Z0_fixed':
            # Coils held fixed at the reference solution, with the axis position set by the VSC current and P' scale
            solve_ITER_eq(mygs)
            mygs.set_isoflux(None)
            mygs.set_saddles(None)
            mygs.set_targets(Ip=15.6E6,R0=6.25,Z0=0.45)
            psi_init = mygs.get_psi(False)
            mygs.solve()
            picard_state = get_state()
            mygs.set_psi(psi_init)
        elif case != 'Dflux':
            solve_ITER_eq(mygs)
            picard_state = get_state()
            mygs.init_psi(6.3, 0.5, 2.0, 1.4, 0.0)
        else:
            ffp_prof = create_power_flux_fun(40,1.5,2.0)
            pp_prof = create_power_flux_fun(40,4.0,1.0)
            mygs.set_profiles(ffp_prof=ffp_prof,pp_prof=pp_prof)
            mygs.init_psi(6.3, 0.5, 2.0, 1.4, 0.0)
        _, results['nl_its'], _ = mygs.solve_jfnk(1.E-10,1.E-9,return_its=True)
        jfnk_state = get_state()
        results['Ip'] = jfnk_state[0]['Ip']
        results['o_point'] = np.array(mygs.o_point)
        results['W_MHD'] = jfnk_state[0]['W_MHD']
        results['dflux'] = jfnk_state[0]['dflux']
        if case == 'Dflux':
            _, results['picard_its'] = mygs.solve(return_its=True)
            results['psi_err'] = abs(mygs.get_psi(False)-jfnk_state[2]).max()/abs(jfnk_state[2]).max()
        else:
            results['psi_err'] = abs(jfnk_state[2]-picard_state[2]).max()/abs(picard_state[2]).max()
            results['coil_err'] = abs(jfnk_state[1]-picard_state[1]).max()/abs(picard_state[1]).max()
            results['stat_err'] = max(abs(jfnk_state[0][key]/picard_state[0][key]-1.0)
                                      for key in ('Ip','beta_pol','l_i','kappa','q_95'))
    except ValueError as e:
        print(e)
        mp_q.put(None)
        return
    mp_q.put([results])
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("case", ('Ip_ratio','estore','R0','R0Z0_fixed','soft','Dflux'))
def test_ITER_jfnk_targets(case):
    '''Free-boundary ITER equilibrium with each type of global target with the static JFNK solver (solve_jfnk), which
    must match the Picard solution (or, with a Dflux target, give a converged Picard state)'''
    results = mp_run(run_ITER_jfnk_targets_case,(case,),timeout=120)
    assert results is not None
    results = results[0]
    print(results)
    assert results['nl_its'] <= 8
    if case != 'soft':
        assert abs(results['Ip']/15.6E6-1.0) < 1.E-8
    if case == 'estore':
        assert abs(results['W_MHD']/2.67E8-1.0) < 1.E-8
    elif case == 'R0':
        assert abs(results['o_point'][0]-6.4) < 1.E-8
    elif case == 'R0Z0_fixed':
        assert abs(results['o_point'][0]-6.25) < 1.E-8
        assert abs(results['o_point'][1]-0.45) < 1.E-8
    if case == 'Dflux':
        assert abs(results['dflux']/1.69-1.0) < 1.E-8
        assert results['picard_its'] <= 2
        assert results['psi_err'] < 1.E-8
    else:
        assert results['psi_err'] < 1.E-7
        assert results['stat_err'] < 1.E-6
        assert results['coil_err'] < 1.E-6
