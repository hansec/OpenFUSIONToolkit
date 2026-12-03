#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: MUG equilibrium export (`save_mug`) for isotropic and sloshing-ion anisotropic
# WHAM mirror equilibria. Verifies that isotropic exports omit `tokamaker/DP` and anisotropic exports
# write `tokamaker/P = (P_par + 2 P_perp)/3` and `tokamaker/DP = P_perp - P_par` matching nodal fields.
import os
import h5py
import numpy as np
from tokamaker_testing import mp_run
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.TokaMaker import TokaMaker
from OpenFUSIONToolkit.TokaMaker.meshing import load_gs_mesh
from OpenFUSIONToolkit.TokaMaker.util import create_power_flux_fun


def run_wham_aniso_mug(mp_q):
    iso_file = 'wham_iso_mug.h5'
    aniso_file = 'wham_aniso_mug.h5'
    try:
        myOFT = OFT_env(nthreads=-1)
        mygs = TokaMaker(myOFT)
        mesh_pts, mesh_lc, mesh_reg, coil_dict, cond_dict = load_gs_mesh('WHAM_mesh.h5')
        mygs.settings.mirror_mode = True
        mygs.settings.pm = False
        mygs.setup_model(mesh_pts, mesh_lc, mesh_reg, cond_dict=cond_dict, coil_dict=coil_dict, order=2)

        # Vacuum mirror field with mirror coils energized
        mygs.set_coil_currents({'mirror': -1.0, 'central': 0.0})
        EQ_vac = mygs.vac_solve()
        mygs.set_psi(EQ_vac.get_psi(False))

        # Isotropic WHAM equilibrium
        pp_prof = create_power_flux_fun(40, 4.0, 1.0)
        mygs.set_profiles(pp_prof=pp_prof)
        mygs.set_targets(Ip=1.E-6)
        mygs.init_psi()
        mygs.alam = 0.0
        mygs.settings.nl_tol = 1.E-7
        mygs.update_settings()
        mygs.set_targets(pax=3.2E3)
        EQ_iso = mygs.solve()
        EQ_iso.save_mug(iso_file)
        p_iso_nodal = EQ_iso.get_nodal_field('P')

        # Sloshing-ion anisotropic WHAM equilibrium (n = 2.0, b_turn = 2.0, z_throat = 0.98)
        mygs.set_mirror_slosh(2.0, 2.0, 0.98)
        mygs.set_targets(pax=2.788E4)
        mygs.settings.maxits = 10
        mygs.update_settings()
        EQ_slosh = mygs.solve()
        EQ_slosh.save_mug(aniso_file)
        p_par_nodal = EQ_slosh.get_nodal_field('P_par')
        p_perp_nodal = EQ_slosh.get_nodal_field('P_perp')

        # Inspect isotropic MUG transfer file
        with h5py.File(iso_file, 'r') as h5_iso:
            iso_keys = sorted(h5_iso['tokamaker'].keys())
            p_iso_mug = h5_iso['tokamaker/P'][:]
            fe_order_iso = int(h5_iso['tokamaker/FE_ORDER'][()].item())

        # Inspect anisotropic MUG transfer file
        with h5py.File(aniso_file, 'r') as h5_aniso:
            aniso_keys = sorted(h5_aniso['tokamaker'].keys())
            p_aniso_mug = h5_aniso['tokamaker/P'][:]
            dp_aniso_mug = h5_aniso['tokamaker/DP'][:]
            fe_order_aniso = int(h5_aniso['tokamaker/FE_ORDER'][()].item())

        p_iso_exp = (p_par_nodal + 2.0 * p_perp_nodal) / 3.0
        dp_exp = p_perp_nodal - p_par_nodal

        p_iso_rel_err = float(np.linalg.norm(p_iso_mug - p_iso_nodal) / np.linalg.norm(p_iso_nodal))
        p_aniso_rel_err = float(np.linalg.norm(p_aniso_mug - p_iso_exp) / np.linalg.norm(p_iso_exp))
        dp_aniso_rel_err = float(np.linalg.norm(dp_aniso_mug - dp_exp) / np.linalg.norm(dp_exp))

        mp_q.put({
            'iso_keys': iso_keys,
            'aniso_keys': aniso_keys,
            'fe_order_iso': fe_order_iso,
            'fe_order_aniso': fe_order_aniso,
            'p_iso_shape_ok': p_iso_mug.shape == p_iso_nodal.shape,
            'p_aniso_shape_ok': p_aniso_mug.shape == p_par_nodal.shape,
            'dp_aniso_shape_ok': dp_aniso_mug.shape == p_par_nodal.shape,
            'p_iso_rel_err': p_iso_rel_err,
            'p_aniso_rel_err': p_aniso_rel_err,
            'dp_aniso_rel_err': dp_aniso_rel_err,
            'p_aniso_max': float(np.max(np.abs(p_aniso_mug))),
            'dp_aniso_max': float(np.max(np.abs(dp_aniso_mug))),
        })
        oftpy_dump_cov()
    finally:
        for fname in (iso_file, aniso_file):
            if os.path.exists(fname):
                os.remove(fname)


def test_wham_aniso_mug_export():
    '''Solve isotropic and sloshing-ion anisotropic WHAM mirror equilibria (D. Endrizzi et al.,
    J. Plasma Phys. 89, 975890501 (2023); S. Frank et al., Phys. Plasmas (2026)) and export both
    via `save_mug`. Checks that the isotropic file writes the standard fields without `tokamaker/DP`,
    while the anisotropic file writes `tokamaker/P` and `tokamaker/DP` matching `(P_par + 2 P_perp)/3`
    and `P_perp - P_par` from `get_nodal_field`.'''
    result = mp_run(run_wham_aniso_mug, (), timeout=180)
    assert result is not None, "WHAM anisotropic MUG export worker failed or timed out"

    expected_base = {'BR', 'BT', 'BZ', 'FE_ORDER', 'P', 'PSI'}
    assert expected_base.issubset(set(result['iso_keys']))
    assert 'DP' not in result['iso_keys'], "Isotropic MUG export should not write tokamaker/DP"
    assert (expected_base | {'DP'}).issubset(set(result['aniso_keys']))
    assert result['fe_order_iso'] == 2
    assert result['fe_order_aniso'] == 2
    assert result['p_iso_shape_ok']
    assert result['p_aniso_shape_ok']
    assert result['dp_aniso_shape_ok']
    # Save_mug and get_nodal_field use the same FE projection, so P and DP should agree tightly
    assert result['p_iso_rel_err'] < 1.e-8, "Isotropic P mismatch: {0}".format(result['p_iso_rel_err'])
    assert result['p_aniso_rel_err'] < 1.e-8, "Anisotropic P mismatch: {0}".format(result['p_aniso_rel_err'])
    assert result['dp_aniso_rel_err'] < 1.e-8, "Anisotropic DP mismatch: {0}".format(result['dp_aniso_rel_err'])
    assert result['p_aniso_max'] > 1.e3
    assert result['dp_aniso_max'] > 1.e2
