#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# StellaMaker fixed-boundary W7-X EIM equilibrium regression tests
import pytest
from stellamaker_testing import (
    mp_run,
    run_w7x_fixed_p2,
    run_w7x_fixed_p3_monolithic,
)


@pytest.mark.coverage
def test_w7x_fixed_p2():
    '''Fast W7-X EIM fixed-boundary equilibrium at order=2 (marker_order=3) with block_schur_fp32
    and marker_lcfs closure. Verifies settings lock and Fortran round-trip, equilibrium metrics
    (<beta>, R_ax0, iota), 1D/2D/Poincare/interpolator queries, HDF5 checkpoint round-trip of B,
    and reset() followed by a second setup_model() in the same process.'''
    res = mp_run(run_w7x_fixed_p2, timeout=300)
    assert res is not None

    # Settings lock and Fortran round-trip
    assert res['lock_enforced']
    rt = res['settings_roundtrip']
    assert rt['profile_mode'] == 3
    assert rt['perp_ratio'] == pytest.approx(1.0e-5, rel=1.0e-12)
    assert rt['ns'] == 100
    assert rt['ntr'] == 60
    assert rt['nfp_trace'] == 200
    assert rt['n_outer'] == 3
    assert rt['divclean_freq'] == 2

    # Equilibrium convergence and global physics metrics
    stats = res['stats']
    print(
        'W7X p2: n_outer={0} beta={1:.4f}% R_ax0={2:.4f} Z_ax0={3:.4f} '
        'R_lcfs0={4:.4f} s_stoch={5:.4f} iota_ax={6:.4f} b_ckpt_diff={7:.2e} '
        'poinc_npts={8}'.format(
            res['n_outer'], 100.0 * stats['beta_avg'], stats['R_ax0'], stats['Z_ax0'],
            stats['R_lcfs0'], stats['s_stoch'], stats['iota_ax'], res['b_ckpt_diff'],
            res['poinc_npts'],
        )
    )
    assert 1 <= res['n_outer'] <= 3
    assert 0.008 < stats['beta_avg'] < 0.013
    assert abs(stats['R_ax0'] - 5.96) < 0.04
    assert abs(stats['Z_ax0']) < 0.02
    assert stats['R_lcfs0'] > stats['R_ax0']
    assert 0.0 < stats['s_stoch'] <= 1.0
    assert -0.92 < stats['iota_ax'] < -0.78

    # 1D profiles, 2D poloidal grid, 1D chord, and Poincare trace
    assert res['prof_len'] == 101
    for key in (
        's_grid', 's_psi', 's_psi_lcfs', 'V', 'Phi_tor',
        'iota', 'p', 'lam_bs', 'eps', 'ft', 'jdotB_bs',
    ):
        assert key in res['prof_keys']
    assert res['prof_p0'] > 1.0e4
    assert res['prof_V_end'] > 20.0
    assert res['grid2d_shape'] == (25, 25)
    assert res['grid2d_inside'] > 100
    assert res['grid2d_p_max'] > 1.0e4
    assert res['chord1d_shape'] == (40,)
    assert res['chord1d_inside'] > 10
    assert res['chord1d_p_max'] > 1.0e4
    assert res['poinc_npts'] > 100
    assert 0 in res['poinc_planes']

    # Field interpolators, checkpoint round-trip, and reset() + second setup
    assert res['b_ax_norm'] > 1.5
    assert res['p_ax'] > 1.0e4
    assert res['T_ax'] > 0.0
    assert res['b_ckpt_diff'] < 1.0e-10
    assert res['reset_cleared']
    assert res['second_setup_done']


@pytest.mark.slow
def test_w7x_fixed_p3_monolithic():
    '''Production W7-X EIM fixed-boundary equilibrium at order=3 (marker_order=4) with
    monolithic_fp32 and kperp_matched closure. Checks <beta> ~ 1.0%, force-balance residuals
    R_fb_core and R_fb_weak_gB2_core**2, and on-axis rotational transform.'''
    res = mp_run(run_w7x_fixed_p3_monolithic, timeout=600)
    assert res is not None
    stats = res['stats']
    print(
        'W7X p3 mono: n_outer={0} beta={1:.4f}% R_ax0={2:.4f} iota_ax={3:.4f} '
        'R_fb_core={4:.3e} R_fb_weak_gB2_core^2={5:.3e}'.format(
            res['n_outer'], 100.0 * stats['beta_avg'], stats['R_ax0'], stats['iota_ax'],
            stats['R_fb_core'], stats['R_fb_weak_gB2_core'] ** 2,
        )
    )
    assert 1 <= res['n_outer'] <= 4
    assert 0.0085 < stats['beta_avg'] < 0.012
    assert stats['R_fb_core'] < 3.0e-2
    assert 0.0 < stats['R_fb_weak_gB2_core'] ** 2 < 5.0e-7
    assert -0.86 <= stats['iota_ax'] <= -0.82
