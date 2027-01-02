#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Shared helpers for StellaMaker Python interface tests: process runners and worker routines
import ctypes
import os
import sys
import traceback
import numpy as np

test_dir = os.path.abspath(os.path.dirname(__file__))
sys.path.append(os.path.abspath(os.path.join(test_dir, '..', '..')))
import oft_testing  # noqa: E402
from OpenFUSIONToolkit._interface import oftpy_dump_cov  # noqa: E402


def mp_run(target, args=(), timeout=300):
    '''Run `target` in its own process from the StellaMaker test folder (see `oft_testing.mp_run`)'''
    return oft_testing.mp_run(target, args, test_dir, timeout=timeout)


def run_w7x_fixed_p2(mp_q):
    '''Run fast W7-X fixed-boundary p=2 equilibrium and exercise settings, diagnostics,
    interpolators, checkpoint round-trip, and reset() + second setup in one process'''
    result = None
    ckpt_file = 'test_w7x_p2_ckpt.h5'
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.StellaMaker import StellaMaker
        from OpenFUSIONToolkit.StellaMaker._interface import (
            stellamaker_get_settings,
            stellamaker_settings_cstruct,
        )

        myOFT = OFT_env(nthreads=-1)
        sm = StellaMaker(myOFT)

        # Verify stella_settings attribute lock rejects unknown keys
        lock_enforced = False
        try:
            sm.settings.not_a_valid_setting = 123
        except AttributeError:
            lock_enforced = True

        sm.settings.set_solver_preset('block_schur_fp32')
        sm.settings.profile_mode = 'marker_lcfs'
        sm.settings.perp_ratio = 1.0e-5
        sm.settings.ns = 100
        sm.settings.ntr = 60
        sm.settings.nfp_trace = 200
        sm.settings.n_outer = 3
        sm.settings.nsteps_first = 3
        sm.settings.nsteps_inner = 3
        sm.settings.dt_relax = 2.0e-3
        sm.settings.dt_max = 2.0e-3
        sm.settings.ser_factor = 1.0
        sm.settings.divclean_freq = 2

        sm.setup_model(
            mesh_file='w7x_eim_b10_hex_h1_720.h5',
            grid_order=2,
            order=2,
            marker_order=3,
            nfp=5,
        )

        # Verify settings round-trip through Fortran stellamaker_get_settings
        c_rt = stellamaker_settings_cstruct()
        err_buf = myOFT.get_c_errorbuff()
        stellamaker_get_settings(sm._sm_ptr, ctypes.byref(c_rt), err_buf)
        if err_buf.value != b'':
            raise RuntimeError(err_buf.value.decode())
        settings_roundtrip = {
            'profile_mode': int(c_rt.profile_mode),
            'perp_ratio': float(c_rt.perp_ratio),
            'ns': int(c_rt.ns),
            'ntr': int(c_rt.ntr),
            'nfp_trace': int(c_rt.nfp_trace),
            'n_outer': int(c_rt.n_outer),
            'divclean_freq': int(c_rt.divclean_freq),
        }

        sm.init_vacuum(flux=2.10706, vac_R0=5.9685, vac_Z0=0.0)
        sm.set_profiles(
            prof_type=2,
            n0=1.0e20,
            n_edge=1.0e19,
            T0=1948.9,
            T_edge=100.0,
        )
        solve_res = sm.solve()
        stats = solve_res['stats']
        profs = sm.get_profiles()

        grid2d = sm.eval_poloidal_grid(phi=0.0, nr=25, nz=25)
        chord1d = sm.eval_poloidal_grid(phi=0.0, nr=40, z_chord=0.0)
        poinc = sm.trace_poincare(ntr=12, nfp_trace=40)

        # Evaluate 3D field interpolators at magnetic axis in OFT mesh coords (Z, X, Y)_dev
        ax_pt = np.array([stats['Z_ax0'], stats['R_ax0'], 0.0], dtype=np.float64)
        binterp = sm.get_binterp()
        pinterp = sm.get_pinterp()
        tinterp = sm.get_Tinterp()
        b_orig = binterp.eval(ax_pt)
        p_orig = pinterp.eval(ax_pt)
        t_orig = tinterp.eval(ax_pt)

        # Save checkpoint, reset, perform second setup in same process, and reload
        sm.save_checkpoint(ckpt_file)
        binterp.close()
        pinterp.close()
        tinterp.close()

        sm.reset()
        reset_cleared = (not sm._setup_done)

        sm.settings.set_solver_preset('block_schur_fp32')
        sm.setup_model(
            mesh_file='w7x_eim_b10_hex_h1_720.h5',
            grid_order=2,
            order=2,
            marker_order=3,
            nfp=5,
        )
        sm.load_checkpoint(ckpt_file)
        binterp2 = sm.get_binterp()
        b_reload = binterp2.eval(ax_pt)
        binterp2.close()
        b_ckpt_diff = float(np.linalg.norm(b_reload - b_orig))

        inside_2d = grid2d['inside'] > 0
        inside_1d = chord1d['inside'] > 0
        result = {
            'lock_enforced': lock_enforced,
            'settings_roundtrip': settings_roundtrip,
            'n_outer': solve_res['n_outer'],
            'stats': stats,
            'prof_len': int(profs['s_grid'].shape[0]),
            'prof_keys': sorted(profs.keys()),
            'prof_p0': float(profs['p'][0]),
            'prof_V_end': float(profs['V'][-1]),
            'grid2d_shape': tuple(grid2d['p'].shape),
            'grid2d_inside': int(np.count_nonzero(inside_2d)),
            'grid2d_p_max': float(np.max(grid2d['p'][inside_2d])),
            'chord1d_shape': tuple(chord1d['p'].shape),
            'chord1d_inside': int(np.count_nonzero(inside_1d)),
            'chord1d_p_max': float(np.max(chord1d['p'][inside_1d])),
            'poinc_npts': int(poinc['npts']),
            'poinc_planes': sorted(int(v) for v in np.unique(poinc['plane'])),
            'b_ax_norm': float(np.linalg.norm(b_orig)),
            'p_ax': float(p_orig),
            'T_ax': float(t_orig),
            'b_ckpt_diff': b_ckpt_diff,
            'reset_cleared': reset_cleared,
            'second_setup_done': bool(sm._setup_done),
        }
    except Exception:
        traceback.print_exc()
    finally:
        if os.path.exists(ckpt_file):
            try:
                os.remove(ckpt_file)
            except OSError:
                pass
    oftpy_dump_cov()
    mp_q.put(result)


def run_w7x_fixed_p3_monolithic(mp_q):
    '''Run production W7-X fixed-boundary p=3, marker_order=4 monolithic_fp32 solve'''
    result = None
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.StellaMaker import StellaMaker

        myOFT = OFT_env(nthreads=-1)
        sm = StellaMaker(myOFT)
        sm.settings.set_solver_preset('monolithic_fp32')
        sm.settings.profile_mode = 'kperp_matched'
        sm.settings.eval_j_proj = True
        sm.settings.perp_ratio = 1.0e-5
        sm.settings.ns = 100
        sm.settings.ntr = 60
        sm.settings.nfp_trace = 200
        sm.settings.n_outer = 4
        sm.settings.nsteps_first = 2
        sm.settings.nsteps_inner = 2
        sm.settings.dt_relax = 5.0e-3
        sm.settings.dt_max = 5.0e-3
        sm.settings.ser_factor = 1.0
        sm.settings.divclean_freq = 2

        sm.setup_model(
            mesh_file='w7x_eim_b10_hex_h1_720.h5',
            grid_order=2,
            order=3,
            marker_order=4,
            nfp=5,
        )
        sm.init_vacuum(flux=2.10706, vac_R0=5.9685, vac_Z0=0.0)
        sm.set_profiles(
            prof_type=2,
            n0=1.0e20,
            n_edge=1.0e19,
            T0=1948.9,
            T_edge=100.0,
        )
        solve_res = sm.solve()
        result = {
            'n_outer': solve_res['n_outer'],
            'stats': solve_res['stats'],
            'timings_prod': solve_res['timings_prod'],
        }
    except Exception:
        traceback.print_exc()
    oftpy_dump_cov()
    mp_q.put(result)


def run_li383_kperp_matched(mp_q):
    '''Run LI383 p=2 kperp_matched equilibrium with tabulated NumPy p/lambda profiles
    and closed-loop Ip feedback controller'''
    result = None
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.StellaMaker import StellaMaker
        from OpenFUSIONToolkit.StellaMaker.util import read_profile_table

        myOFT = OFT_env(nthreads=-1)
        sm = StellaMaker(myOFT)
        sm.settings.set_solver_preset('block_schur_fp32')
        sm.settings.profile_mode = 'kperp_matched'
        sm.settings.perp_ratio = 1.0e-6
        sm.settings.marker_core_cut = 0.65
        sm.settings.ns = 120
        sm.settings.ntr = 80
        sm.settings.nfp_trace = 300
        sm.settings.n_outer = 3
        sm.settings.nsteps_first = 3
        sm.settings.nsteps_inner = 3
        sm.settings.dt_relax = 2.0e-3
        sm.settings.dt_max = 2.0e-3
        sm.settings.ser_factor = 1.0
        sm.settings.divclean_freq = 2

        sm.setup_model(
            mesh_file='li383_hex_912_curved.h5',
            grid_order=2,
            order=2,
            marker_order=3,
            nfp=3,
        )
        sm.init_vacuum(flux=0.514386, vac_R0=1.57812, vac_Z0=0.0)

        # Exercise both dict and tuple NumPy tabular profile forms
        s_p, p_vals = read_profile_table('li383_p_prof.dat')
        s_l, lam_vals = read_profile_table('li383_lam_prof.dat')
        sm.set_profiles(
            p_prof={'x': s_p, 'y': p_vals},
            lam_prof=(s_l, lam_vals),
            ext_prof_on_psi=True,
            target_Itor=-174472.0,
            fix_Ip_target=True,
        )

        solve_res = sm.solve()
        chord = sm.eval_poloidal_grid(phi=0.0, nr=80, z_chord=0.0)
        poinc = sm.trace_poincare(ntr=16, nfp_trace=60)

        inside = chord['inside'] > 0
        p_in = chord['p'][inside]
        result = {
            'n_outer': solve_res['n_outer'],
            'stats': solve_res['stats'],
            'chord_inside': int(np.count_nonzero(inside)),
            'chord_p_max': float(np.max(p_in)),
            'chord_p_outer_edge': float(p_in[-1]),
            'chord_p_inner_edge': float(p_in[0]),
            'poinc_npts': int(poinc['npts']),
        }
    except Exception:
        traceback.print_exc()
    oftpy_dump_cov()
    mp_q.put(result)


def run_w7x_freeb_vacuum_and_coils(mp_q):
    '''Run W7-X free-boundary vacuum initialization via both load_coils() and set_coils()'''
    result = None
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.StellaMaker import StellaMaker
        from OpenFUSIONToolkit.StellaMaker.util import read_makegrid_coils

        myOFT = OFT_env(nthreads=-1)
        sm = StellaMaker(myOFT)
        sm.settings.set_solver_preset('block_schur_fp32')
        sm.settings.profile_mode = 'marker_lcfs'
        sm.settings.freeb_mode = 2
        sm.settings.vac_R0 = 5.95
        sm.settings.vac_Z0 = 0.0
        sm.settings.ns = 80
        sm.settings.ntr = 48
        sm.settings.nfp_trace = 160
        sm.settings.n_outer = 0

        sm.setup_model(
            mesh_file='w7x_eim_freeb_hex.h5',
            grid_order=2,
            order=2,
            marker_order=3,
            nfp=5,
        )

        # Path 1: load_coils from MAKEGRID file
        probe_pt = np.array([0.0, 5.95, 0.0], dtype=np.float64)
        sm.load_coils('coils_w7x_eim.dat')
        sm.init_freeb_vacuum(freeb_mode=2)
        b_int = sm.get_binterp()
        b_load = b_int.eval(probe_pt)
        b_int.close()

        # Path 2: set_coils from NumPy arrays parsed by util.read_makegrid_coils
        r1, r2, cur, nfp_coils = read_makegrid_coils('coils_w7x_eim.dat')
        sm.set_coils(r1, r2, cur)
        sm.init_freeb_vacuum(freeb_mode=2)
        b_int2 = sm.get_binterp()
        b_set = b_int2.eval(probe_pt)
        b_int2.close()
        res_set = sm.solve()
        stats = res_set['stats']

        result = {
            'stats': stats,
            'b_load': b_load.tolist(),
            'b_set': b_set.tolist(),
            'b_rel_diff': float(np.linalg.norm(b_set - b_load) / max(np.linalg.norm(b_load), 1.0e-30)),
            'nseg': int(r1.shape[0]),
            'nfp_coils': int(nfp_coils),
        }
    except Exception:
        traceback.print_exc()
    oftpy_dump_cov()
    mp_q.put(result)


def run_w7x_freeb_level2(mp_q):
    '''Run W7-X Level-2 open free-boundary finite-beta solve'''
    result = None
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.StellaMaker import StellaMaker

        myOFT = OFT_env(nthreads=-1)
        sm = StellaMaker(myOFT)
        sm.settings.set_solver_preset('block_schur_fp32')
        sm.settings.profile_mode = 'kperp_matched'
        sm.settings.freeb_mode = 2
        sm.settings.eta_vac_ratio = 15.0
        sm.settings.marker_core_cut = 0.65
        sm.settings.target_beta = 0.01
        sm.settings.vac_R0 = 5.95
        sm.settings.vac_Z0 = 0.0
        sm.settings.perp_ratio = 1.0e-5
        sm.settings.ns = 80
        sm.settings.ntr = 48
        sm.settings.nfp_trace = 160
        sm.settings.n_outer = 4
        sm.settings.nsteps_first = 3
        sm.settings.nsteps_inner = 3
        sm.settings.dt_relax = 2.0e-3
        sm.settings.dt_max = 2.0e-3
        sm.settings.ser_factor = 1.0
        sm.settings.divclean_freq = 2

        sm.setup_model(
            mesh_file='w7x_eim_freeb_hex.h5',
            grid_order=2,
            order=2,
            marker_order=3,
            nfp=5,
        )
        sm.load_coils('coils_w7x_eim.dat')
        sm.init_freeb_vacuum(freeb_mode=2)
        sm.set_profiles(
            prof_type=2,
            n0=1.0e20,
            n_edge=1.0e19,
            T0=1948.9,
            T_edge=100.0,
        )
        solve_res = sm.solve()
        result = {
            'n_outer': solve_res['n_outer'],
            'stats': solve_res['stats'],
            'timings_prod': solve_res['timings_prod'],
        }
    except Exception:
        traceback.print_exc()
    oftpy_dump_cov()
    mp_q.put(result)
