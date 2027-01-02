#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# StellaMaker LI383 fixed-boundary equilibrium regression test with tabulated profiles and Ip control
from stellamaker_testing import mp_run, run_li383_kperp_matched


def test_li383_kperp_matched():
    '''LI383 equilibrium at order=2 (marker_order=3) with block_schur_fp32 and kperp_matched
    closure driven by NumPy tabulated p_prof and lam_prof inputs with closed-loop Ip feedback.
    Verifies target toroidal current (~ -174.5 kA), SOL pressure clamping on the midplane chord,
    and Poincare field-line tracing.'''
    res = mp_run(run_li383_kperp_matched, timeout=360)
    assert res is not None
    stats = res['stats']
    print(
        'LI383: n_outer={0} I_tor={1:.2f} kA beta={2:.4f}% R_ax0={3:.4f} '
        'R_lcfs0={4:.4f} s_stoch={5:.4f} p_max={6:.1f} Pa p_edge/p_max={7:.3e} '
        'poinc_npts={8}'.format(
            res['n_outer'], 1.0e-3 * stats['I_tor_tot'], 100.0 * stats['beta_avg'],
            stats['R_ax0'], stats['R_lcfs0'], stats['s_stoch'],
            res['chord_p_max'], abs(res['chord_p_outer_edge']) / max(res['chord_p_max'], 1.0),
            res['poinc_npts'],
        )
    )
    assert 1 <= res['n_outer'] <= 3
    # Closed-loop Ip controller tracks target_Itor = -174.472 kA
    assert abs(stats['I_tor_tot'] - (-174472.0)) < 25000.0
    assert 0.003 < stats['beta_avg'] < 0.02
    assert stats['R_lcfs0'] > stats['R_ax0']
    assert 0.0 < stats['s_stoch'] <= 1.0
    # Midplane chord shows strong core pressure with near-zero SOL pressure at outer edge
    assert res['chord_inside'] > 20
    assert res['chord_p_max'] > 1.0e4
    assert abs(res['chord_p_outer_edge']) < 0.05 * res['chord_p_max']
    assert res['poinc_npts'] > 100
