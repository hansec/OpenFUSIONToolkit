#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# StellaMaker W7-X EIM free-boundary vacuum and Level-2 open-boundary regression tests
import pytest
from stellamaker_testing import (
    mp_run,
    run_w7x_freeb_level2,
    run_w7x_freeb_vacuum_and_coils,
)


@pytest.mark.coverage
def test_w7x_freeb_vacuum_and_coils():
    '''W7-X EIM free-boundary vacuum initialization (n_outer=0) via both load_coils() and
    set_coils() using util.read_makegrid_coils(). Checks exact agreement between file-loaded
    and array-loaded coil paths, vacuum magnetic axis R_ax0 ~ 5.949 m, and |iota_ax| ~ 0.855.'''
    res = mp_run(run_w7x_freeb_vacuum_and_coils, timeout=300)
    assert res is not None
    stats = res['stats']
    print(
        'W7X freeb vac: nseg={0} nfp={1} b_rel_diff={2:.2e} R_ax0={3:.4f} '
        'R_lcfs0={4:.4f} s_stoch={5:.4f} iota_ax={6:.4f}'.format(
            res['nseg'], res['nfp_coils'], res['b_rel_diff'], stats['R_ax0'],
            stats['R_lcfs0'], stats['s_stoch'], stats['iota_ax'],
        )
    )
    assert res['nseg'] > 100
    assert res['nfp_coils'] == 5
    # File-loaded and NumPy-array coil paths agree within CG Hodge tolerance
    assert res['b_rel_diff'] < 1.0e-8
    assert abs(stats['R_ax0'] - 5.949) < 0.015
    assert stats['R_lcfs0'] > stats['R_ax0']
    assert 0.0 < stats['s_stoch'] <= 1.0
    assert abs(abs(stats['iota_ax']) - 0.855) < 0.02


@pytest.mark.slow
def test_w7x_freeb_level2():
    '''W7-X EIM Level-2 open free-boundary equilibrium at order=2 (marker_order=3) with
    block_schur_fp32 and target_beta=1%. Checks open-boundary convergence (dBn_rel, alpha_img),
    volume-averaged beta, and outward Shafranov shift relative to the vacuum magnetic axis.'''
    res = mp_run(run_w7x_freeb_level2, timeout=600)
    assert res is not None
    stats = res['stats']
    print(
        'W7X freeb L2: n_outer={0} beta={1:.4f}% R_ax0={2:.4f} R_lcfs0={3:.4f} '
        's_stoch={4:.4f} dBn_rel={5:.3e} alpha_img={6:.3e} iota_ax={7:.4f}'.format(
            res['n_outer'], 100.0 * stats['beta_avg'], stats['R_ax0'], stats['R_lcfs0'],
            stats['s_stoch'], stats['dBn_rel'], stats['alpha_img'], stats['iota_ax'],
        )
    )
    assert 1 <= res['n_outer'] <= 4
    assert stats['dBn_rel'] < 2.0e-2
    assert abs(stats['alpha_img']) < 1.0e-2
    assert 0.005 < stats['beta_avg'] < 0.015
    assert stats['R_ax0'] > 5.955
    assert stats['R_lcfs0'] > stats['R_ax0']
    assert 0.0 < stats['s_stoch'] < 1.0
