#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! Fortran interface definitions for StellaMaker

@authors Chris Hansen
@date January 2027
@ingroup doxy_oft_python
'''
import numpy
from .._interface import *

## @cond
class stellamaker_settings_cstruct(c_struct):
    _fields_ = [
        # Real (c_double) parameters (31 fields)
        ("perp_ratio", c_double),
        ("dt_relax", c_double),
        ("dt_max", c_double),
        ("ser_factor", c_double),
        ("bs_omega", c_double),
        ("aa_beta", c_double),
        ("nl_tol_max", c_double),
        ("nl_tol_min", c_double),
        ("si_min", c_double),
        ("fb_tol", c_double),
        ("bs_tol", c_double),
        ("dB_tol", c_double),
        ("target_beta", c_double),
        ("target_Eth", c_double),
        ("helical_bs_cut", c_double),
        ("marker_core_cut", c_double),
        ("trace_phi_frac", c_double),
        ("vac_R0", c_double),
        ("vac_Z0", c_double),
        ("eta_vac_ratio", c_double),
        ("freeb_omega", c_double),
        ("freeb_init_lcfs_s", c_double),
        ("freeb_fix_lcfs_s", c_double),
        ("freeb_seed_Ip", c_double),
        ("freeb_seed_R", c_double),
        ("freeb_seed_a", c_double),
        ("kperp_min_fac", c_double),
        ("kperp_max_fac", c_double),
        ("kperp_env_hw", c_double),
        ("kperp_mask_max", c_double),
        ("kperp_omega", c_double),
        # Integer (c_int) parameters (14 fields)
        ("profile_mode", c_int),
        ("ns", c_int),
        ("ntr", c_int),
        ("nfp_trace", c_int),
        ("n_outer", c_int),
        ("nsteps_inner", c_int),
        ("nsteps_first", c_int),
        ("divclean_freq", c_int),
        ("aa_depth", c_int),
        ("freeb_mode", c_int),
        ("freeb_start_iter", c_int),
        ("kperp_n_passes", c_int),
        ("booz_mmax", c_int),
        ("booz_nmax", c_int),
        # Logical (c_bool) parameters (22 fields)
        ("enable_bootstrap", c_bool),
        ("freeze_lam_bs", c_bool),
        ("helical_bs_flatten", c_bool),
        ("marker_use_mg", c_bool),
        ("eval_j_proj", c_bool),
        ("use_psi_profile", c_bool),
        ("taper_edge", c_bool),
        ("reset_V", c_bool),
        ("inexact_nl", c_bool),
        ("adaptive_nl_tol", c_bool),
        ("si_pre_only", c_bool),
        ("verbose_inner", c_bool),
        ("pm", c_bool),
        ("kperp_hold_p0", c_bool),
        ("kperp_uniform_q", c_bool),
        ("kperp_lcfs_clamp", c_bool),
        ("kperp_mask_islands", c_bool),
        ("kperp_mask_sol", c_bool),
        ("kperp_fixed_aniso", c_bool),
        ("extract_boozer", c_bool),
        ("booz_stel_sym", c_bool),
        ("booz_hanning", c_bool),
    ]


class stellamaker_stats_cstruct(c_struct):
    _fields_ = [
        # Real (c_double) statistics (52 fields)
        ("beta_avg", c_double),
        ("I_tor_tot", c_double),
        ("I_bs_pred", c_double),
        ("E_mag", c_double),
        ("E_th", c_double),
        ("E_kin", c_double),
        ("V_tot", c_double),
        ("V_lcfs", c_double),
        ("V_open", c_double),
        ("s_lcfs", c_double),
        ("Phi_t", c_double),
        ("Phi_lcfs", c_double),
        ("R_ax0", c_double),
        ("Z_ax0", c_double),
        ("R_out0", c_double),
        ("R_lcfs0", c_double),
        ("s_stoch", c_double),
        ("a_eff", c_double),
        ("iota_ax", c_double),
        ("iota_mid", c_double),
        ("iota_edge", c_double),
        ("R_fb_all", c_double),
        ("R_fb_perp", c_double),
        ("R_fb_par", c_double),
        ("R_fb_core", c_double),
        ("R_fb_edge", c_double),
        ("R_fb_isl", c_double),
        ("R_fb_vac", c_double),
        ("R_fb_mag", c_double),
        ("R_fb_mag_core", c_double),
        ("R_fb_gB2", c_double),
        ("R_fb_gB2_core", c_double),
        ("R_fb_weak_p", c_double),
        ("R_fb_weak_p_core", c_double),
        ("R_fb_weak_gB2", c_double),
        ("R_fb_weak_gB2_core", c_double),
        ("R_fb_proj", c_double),
        ("R_fb_proj_core", c_double),
        ("J_core_frac", c_double),
        ("J_edge_frac", c_double),
        ("J_isl_ratio", c_double),
        ("J_vac_ratio", c_double),
        ("J_sol_ratio", c_double),
        ("F_qs_rel", c_double),
        ("F_qs_sax", c_double),
        ("jdotB_match", c_double),
        ("bs_res", c_double),
        ("dB_rel", c_double),
        ("dBn_rel", c_double),
        ("alpha_img", c_double),
        ("T_max", c_double),
        ("T0", c_double),
        # Integer (c_int) statistics (6 fields)
        ("n_tr_good", c_int),
        ("ntr", c_int),
        ("ns", c_int),
        ("lits_cum", c_int),
        ("nlits_cum", c_int),
        ("n_outer_done", c_int),
    ]


# 1. stellamaker_alloc(sm_ptr, error_str)
stellamaker_alloc = ctypes_subroutine(
    oftpy_lib.stellamaker_alloc,
    [c_void_ptr_ptr, c_char_p],
)

# 2. stellamaker_destroy(sm_ptr, error_str)
stellamaker_destroy = ctypes_subroutine(
    oftpy_lib.stellamaker_destroy,
    [c_void_p, c_char_p],
)

# 3. stellamaker_setup(sm_ptr, mesh_ptr, order, marker_order, minlev, nfp, qs_N, xml_ptr, error_str)
stellamaker_setup = ctypes_subroutine(
    oftpy_lib.stellamaker_setup,
    [c_void_p, c_void_p, c_int, c_int, c_int, c_int, c_int, c_void_p, c_char_p],
)

# 4. stellamaker_set_settings(sm_ptr, settings, error_str)
stellamaker_set_settings = ctypes_subroutine(
    oftpy_lib.stellamaker_set_settings,
    [c_void_p, ctypes.POINTER(stellamaker_settings_cstruct), c_char_p],
)

# 5. stellamaker_get_settings(sm_ptr, settings, error_str)
stellamaker_get_settings = ctypes_subroutine(
    oftpy_lib.stellamaker_get_settings,
    [c_void_p, ctypes.POINTER(stellamaker_settings_cstruct), c_char_p],
)

# 6. stellamaker_init_vacuum(sm_ptr, flux, vac_R0, vac_Z0, error_str)
stellamaker_init_vacuum = ctypes_subroutine(
    oftpy_lib.stellamaker_init_vacuum,
    [c_void_p, c_double, c_double, c_double, c_char_p],
)

# 7. stellamaker_load_coils(sm_ptr, coils_file, R0_B0_tf, error_str)
stellamaker_load_coils = ctypes_subroutine(
    oftpy_lib.stellamaker_load_coils,
    [c_void_p, c_char_p, c_double, c_char_p],
)

# 8. stellamaker_set_coils(sm_ptr, nseg, r1_ptr, r2_ptr, cur_ptr, R0_B0_tf, error_str)
stellamaker_set_coils = ctypes_subroutine(
    oftpy_lib.stellamaker_set_coils,
    [c_void_p, c_int, c_void_p, c_void_p, c_void_p, c_double, c_char_p],
)

# 9. stellamaker_init_freeb_vacuum(sm_ptr, freeb_mode, error_str)
stellamaker_init_freeb_vacuum = ctypes_subroutine(
    oftpy_lib.stellamaker_init_freeb_vacuum,
    [c_void_p, c_int, c_char_p],
)

# 10. stellamaker_init_vmec3d(sm_ptr, vmec_file, error_str)
stellamaker_init_vmec3d = ctypes_subroutine(
    oftpy_lib.stellamaker_init_vmec3d,
    [c_void_p, c_char_p, c_char_p],
)

# 11. stellamaker_add_tok2d(sm_ptr, tok2d_file, error_str)
stellamaker_add_tok2d = ctypes_subroutine(
    oftpy_lib.stellamaker_add_tok2d,
    [c_void_p, c_char_p, c_char_p],
)

# 12. stellamaker_load_checkpoint(sm_ptr, filename, restart_order, error_str)
stellamaker_load_checkpoint = ctypes_subroutine(
    oftpy_lib.stellamaker_load_checkpoint,
    [c_void_p, c_char_p, c_int, c_char_p],
)

# 13. stellamaker_save_checkpoint(sm_ptr, filename, error_str)
stellamaker_save_checkpoint = ctypes_subroutine(
    oftpy_lib.stellamaker_save_checkpoint,
    [c_void_p, c_char_p, c_char_p],
)

# 14. stellamaker_set_analytic_profile(sm_ptr, prof_type, n0, n_edge, T0, T_edge, Zeff, Zion, alpha_T, taper_p_edge, s_taper_p, error_str)
stellamaker_set_analytic_profile = ctypes_subroutine(
    oftpy_lib.stellamaker_set_analytic_profile,
    [c_void_p, c_int, c_double, c_double, c_double, c_double, c_double, c_double, c_double, c_bool, c_double, c_char_p],
)

# 15. stellamaker_set_p_profile(sm_ptr, npts, s_ptr, p_ptr, on_psi, error_str)
stellamaker_set_p_profile = ctypes_subroutine(
    oftpy_lib.stellamaker_set_p_profile,
    [c_void_p, c_int, c_void_p, c_void_p, c_bool, c_char_p],
)

# 16. stellamaker_set_lam_profile(sm_ptr, npts, s_ptr, lam_ptr, target_Itor, fix_Ip_target, ip_ctrl_omega, ext_lam_scale, error_str)
stellamaker_set_lam_profile = ctypes_subroutine(
    oftpy_lib.stellamaker_set_lam_profile,
    [c_void_p, c_int, c_void_p, c_void_p, c_double, c_bool, c_double, c_double, c_char_p],
)

# 17. stellamaker_set_transport_profiles(sm_ptr, npts_k, sk_ptr, k_ptr, npts_q, sq_ptr, q_ptr, error_str)
stellamaker_set_transport_profiles = ctypes_subroutine(
    oftpy_lib.stellamaker_set_transport_profiles,
    [c_void_p, c_int, c_void_p, c_void_p, c_int, c_void_p, c_void_p, c_char_p],
)

# 18. stellamaker_set_eccd(sm_ptr, cd_I_target, cd_s0, cd_sigma, error_str)
stellamaker_set_eccd = ctypes_subroutine(
    oftpy_lib.stellamaker_set_eccd,
    [c_void_p, c_double, c_double, c_double, c_char_p],
)

# 19. stellamaker_solve(sm_ptr, n_outer_done, converged, timings_prod, timings_nonprod, error_str)
stellamaker_solve = ctypes_subroutine(
    oftpy_lib.stellamaker_solve,
    [c_void_p, c_int_ptr, c_bool_ptr, ctypes_numpy_array(numpy.float64, 1), ctypes_numpy_array(numpy.float64, 1), c_char_p],
)

# 20. stellamaker_get_stats(sm_ptr, stats, error_str)
stellamaker_get_stats = ctypes_subroutine(
    oftpy_lib.stellamaker_get_stats,
    [c_void_p, ctypes.POINTER(stellamaker_stats_cstruct), c_char_p],
)

# 21. stellamaker_get_profiles(sm_ptr, ns_in, s_grid, s_psi, V, Phi_tor, iota, p_prof, lam_bs, eps, ft, jdotB_bs, error_str)
stellamaker_get_profiles = ctypes_subroutine(
    oftpy_lib.stellamaker_get_profiles,
    [c_void_p, c_int, c_void_p, c_void_p, c_void_p, c_void_p, c_void_p, c_void_p, c_void_p, c_void_p, c_void_p, c_void_p, c_char_p],
)

# 22. stellamaker_trace_poincare(sm_ptr, ntr_in, nfp_tr_in, phi_launch, eval_p, eval_T, max_pts, npts_out, r_out, z_out, p_out, T_out, line_out, plane_out, poinc_prefix, error_str)
stellamaker_trace_poincare = ctypes_subroutine(
    oftpy_lib.stellamaker_trace_poincare,
    [c_void_p, c_int, c_int, c_double, c_bool, c_bool, c_int, c_int_ptr, c_void_p, c_void_p, c_void_p, c_void_p, c_void_p, c_void_p, c_char_p, c_char_p],
)

# 23. stellamaker_eval_poloidal_grid(sm_ptr, phi_plane, nr, nz, z_chord, R_out, Z_out, inside_out, BR_out, Bphi_out, BZ_out, p_out, T_out, error_str)
stellamaker_eval_poloidal_grid = ctypes_subroutine(
    oftpy_lib.stellamaker_eval_poloidal_grid,
    [c_void_p, c_double, c_int, c_int, c_double, c_void_p, c_void_p, c_void_p, c_void_p, c_void_p, c_void_p, c_void_p, c_void_p, c_char_p],
)

# 24. stellamaker_get_field_interp(sm_ptr, field_id, int_ptr, error_str)
stellamaker_get_field_interp = ctypes_subroutine(
    oftpy_lib.stellamaker_get_field_interp,
    [c_void_p, c_int, c_void_ptr_ptr, c_char_p],
)

# 25. stellamaker_apply_field_interp(sm_ptr, int_ptr, field_id, pt, val, cell, error_str)
stellamaker_apply_field_interp = ctypes_subroutine(
    oftpy_lib.stellamaker_apply_field_interp,
    [c_void_p, c_void_p, c_int, ctypes_numpy_array(numpy.float64, 1), ctypes_numpy_array(numpy.float64, 1), c_int_ptr, c_char_p],
)

# 26. stellamaker_setup_io(sm_ptr, basepath, legacy_hdf5, error_str)
stellamaker_setup_io = ctypes_subroutine(
    oftpy_lib.stellamaker_setup_io,
    [c_void_p, c_char_p, c_bool, c_char_p],
)

# 27. stellamaker_save_xdmf(sm_ptr, error_str)
stellamaker_save_xdmf = ctypes_subroutine(
    oftpy_lib.stellamaker_save_xdmf,
    [c_void_p, c_char_p],
)
## @endcond
