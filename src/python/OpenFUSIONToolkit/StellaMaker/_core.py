#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! Core definitions for StellaMaker 3D MHD equilibrium functionality

@authors Chris Hansen
@date January 2027
@ingroup doxy_oft_python
'''
import os
import numbers
import weakref
import numpy
from ._interface import *
from .util import read_profile_table
from ..io import build_XDMF


## Mapping from Python profile mode strings to Fortran `profile_mode` integer enum
_PROFILE_MODE_MAP = {
    'kperp_matched': 0,
    'direct_transport': 1,
    'transport_target': 2,
    'marker_lcfs': 3,
    'standard': 3,
    'fixed_conduction': 4,
}

## Mapping from Python LU package names to Fortran `oft_lusolver` package identifiers
_LU_PACKAGE_MAP = {
    'strumpack': 'strumpack',
    'umfpack': 'umfpack',
    'superlu': 'super',
    'super': 'super',
    'superd': 'superd',
    'mkl': 'mkl',
    'mumps': 'mumps',
    'lapack': 'lapack',
}

## Valid Block-Schur factorization types
_SCHUR_TYPES = ('lower', 'upper', 'ldu', 'diag')


def _fmt_fortran_bool(val):
    '''! Format a Python boolean as a Fortran namelist/XML logical (`T` or `F`)'''
    return 'T' if bool(val) else 'F'


def _parse_profile_input(prof, name):
    '''! Normalize a 1D profile input to contiguous `(s, val)` `float64` arrays

    Accepts `None`, a path to a 2-column `.dat` text file, a TokaMaker-style
    dictionary `{'x': s_arr, 'y': val_arr}`, or a 2-tuple `(s_arr, val_arr)`.

    @param prof Profile specification or `None`
    @param name Profile name for diagnostic messages
    @result Tuple `(s_arr, val_arr)` of 1D contiguous `float64` arrays, or `(None, None)`
    '''
    if prof is None:
        return None, None
    if isinstance(prof, (str, os.PathLike)):
        s_arr, v_arr = read_profile_table(os.fspath(prof))
    elif isinstance(prof, dict):
        if ('x' not in prof) or ('y' not in prof):
            raise KeyError('Profile dict "{0}" must contain keys "x" and "y"'.format(name))
        s_arr = numpy.ascontiguousarray(prof['x'], dtype=numpy.float64)
        v_arr = numpy.ascontiguousarray(prof['y'], dtype=numpy.float64)
    elif isinstance(prof, (tuple, list)) and len(prof) == 2:
        s_arr = numpy.ascontiguousarray(prof[0], dtype=numpy.float64)
        v_arr = numpy.ascontiguousarray(prof[1], dtype=numpy.float64)
    else:
        raise TypeError(
            'Profile "{0}" must be a file path, dict {{"x", "y"}}, or (s, val) tuple'.format(name)
        )
    if s_arr.ndim != 1 or v_arr.ndim != 1 or s_arr.shape[0] != v_arr.shape[0]:
        raise ValueError('Profile "{0}" arrays must be 1D with matching lengths'.format(name))
    if s_arr.shape[0] < 2:
        raise ValueError('Profile "{0}" must contain at least 2 points'.format(name))
    return s_arr, v_arr


class stella_settings:
    r'''! StellaMaker equilibrium and linear/nonlinear solver settings class'''
    def __init__(self):
        #--- Equilibrium / marker-T / closure / free-boundary / bootstrap / tracing
        # Real parameters (31 fields matching stellamaker_settings_type)
        ## Anisotropic marker/pressure diffusion ratio kperp/kpar
        self.perp_ratio = 1.0e-5
        ## Initial Backward Euler relaxation timestep [s]
        self.dt_relax = 5.0e-3
        ## Maximum SER timestep [s] (<= dt_relax disables SER)
        self.dt_max = 5.0e-3
        ## Multiplicative SER timestep growth factor
        self.ser_factor = 1.0
        ## Bootstrap Picard under-relaxation factor
        self.bs_omega = 0.5
        ## Anderson mixing parameter (<= 0 uses bs_omega)
        self.aa_beta = -1.0
        ## Coarsest inexact Newton tolerance
        self.nl_tol_max = 1.0e-4
        ## Tightest inexact Newton tolerance
        self.nl_tol_min = 1.0e-7
        ## Optional xmhd_si override (< 0 disables)
        self.si_min = -1.0
        ## Force-balance convergence tolerance (<= 0 disables)
        self.fb_tol = 1.0e-2
        ## Bootstrap residual convergence tolerance
        self.bs_tol = 1.0e-2
        ## Relative magnetic-field change convergence tolerance
        self.dB_tol = 1.0e-4
        ## Target volume-averaged beta fraction (< 0 disables)
        self.target_beta = -1.0
        ## Target stored thermal energy [J] (<= 0 disables)
        self.target_Eth = 0.0
        ## Island-flattening |grad T| threshold for lam_bs
        self.helical_bs_cut = 0.5
        ## Optional 2nd-pass core marker source cutoff in (0, 1)
        self.marker_core_cut = 0.0
        ## Launch toroidal plane fraction of one field period (2*pi/nfp)
        self.trace_phi_frac = 0.0
        ## Reference major radius R0 [m] for vacuum/free-boundary initialization
        self.vac_R0 = 1.5
        ## Reference vertical position Z0 [m] for vacuum/free-boundary initialization
        self.vac_Z0 = 0.0
        ## Free-boundary SOL/vacuum resistivity multiplier
        self.eta_vac_ratio = 15.0
        ## Under-relaxation for Level-2 free-boundary update
        self.freeb_omega = 0.5
        ## Fallback initial s_lcfs before closed surfaces form
        self.freeb_init_lcfs_s = 0.75
        ## Fixed s_lcfs override (< 0 enables dynamic detection)
        self.freeb_fix_lcfs_s = -1.0
        ## Optional Bennett seed toroidal current [A] for tokamak startup
        self.freeb_seed_Ip = 0.0
        ## Seed center major radius [m]
        self.freeb_seed_R = 1.50
        ## Seed Bennett core radius [m]
        self.freeb_seed_a = 0.30
        ## Lower clamp factor in kperp_matched mode
        self.kperp_min_fac = 0.02
        ## Upper clamp factor in kperp_matched mode
        self.kperp_max_fac = 100.0
        ## Local upper-envelope half-window in s_Phi
        self.kperp_env_hw = 0.06
        ## Maximum kperp in masked island/SOL bands
        self.kperp_mask_max = 5.0e-5
        ## Log-space outer under-relaxation on kperp(s_Phi)
        self.kperp_omega = 0.5

        # Integer / mode parameters (14 fields matching stellamaker_settings_type)
        ## Pressure closure mode ('kperp_matched', 'direct_transport', 'transport_target', 'marker_lcfs', 'fixed_conduction')
        self.profile_mode = 'kperp_matched'
        ## Number of 1D flux-surface bins
        self.ns = 100
        ## Number of traced field lines
        self.ntr = 60
        ## Field-line tracing length in field periods
        self.nfp_trace = 200
        ## Maximum number of outer Picard iterations
        self.n_outer = 8
        ## Inner Backward Euler steps per outer iteration
        self.nsteps_inner = 2
        ## Inner Backward Euler steps on outer iteration 1
        self.nsteps_first = 2
        ## Divergence-cleaning frequency in outer iterations
        self.divclean_freq = 2
        ## Anderson acceleration history depth (0 = plain Picard)
        self.aa_depth = 0
        ## Free-boundary mode (0=fixed-boundary, 1=Level-1 shell, 2=Level-2 open Biot-Savart)
        self.freeb_mode = 0
        ## First outer iteration for Level-2 boundary updates
        self.freeb_start_iter = 1
        ## Calibration passes in kperp_matched mode
        self.kperp_n_passes = 5
        ## Maximum Boozer poloidal mode number m
        self.booz_mmax = 6
        ## Maximum Boozer toroidal mode number |n|
        self.booz_nmax = 6

        # Logical parameters (22 fields matching stellamaker_settings_type)
        ## Enable self-consistent Redl-Landreman bootstrap current
        self.enable_bootstrap = False
        ## Freeze lambda_bs during solve
        self.freeze_lam_bs = False
        ## Suppress lambda_bs inside islands via |grad T|
        self.helical_bs_flatten = False
        ## Use p-MG preconditioner in marker T solve
        self.marker_use_mg = False
        ## Compute L2-projected continuous J and weak force balance
        self.eval_j_proj = False
        ## Evaluate analytic kinetic profiles on s_psi
        self.use_psi_profile = True
        ## Smoothly taper bootstrap current near edge
        self.taper_edge = False
        ## Reset velocity V to zero at start of each outer iteration
        self.reset_V = False
        ## Residual-slaved inexact inner Newton tolerance
        self.inexact_nl = False
        ## Stage-adaptive inner Newton tolerance
        self.adaptive_nl_tol = True
        ## Apply semi-implicit stabilization in preconditioner only
        self.si_pre_only = False
        ## Print per-step inner Backward Euler diagnostics
        self.verbose_inner = False
        ## Print detailed linear/nonlinear solver progress
        self.pm = False
        ## Hold core peak pressure near p_ref(0)
        self.kperp_hold_p0 = False
        ## Use uniform nested heating source Q
        self.kperp_uniform_q = True
        ## Volumetric SPD p=0 clamp outside traced T_LCFS
        self.kperp_lcfs_clamp = True
        ## Elevate diffusivity in traced interior island bands
        self.kperp_mask_islands = True
        ## Elevate diffusivity in SOL instead of LCFS clamp
        self.kperp_mask_sol = False
        ## Scale both kpar and kperp at fixed anisotropy 1/perp_ratio
        self.kperp_fixed_aniso = True
        ## Extract field-line Boozer spectrum on final trace
        self.extract_boozer = False
        ## Assume stellarator symmetry in Boozer extraction
        self.booz_stel_sym = True
        ## Use Hanning-windowed O(1/L^3) iota/c0 regression
        self.booz_hanning = True

        #--- Inner MHD & XML preconditioner settings
        ## Preconditioner structure ('monolithic' or 'block_schur')
        self.pre_mode = 'monolithic'
        ## Direct LU package ('strumpack', 'umfpack', 'superlu')
        self.lu_package = 'strumpack'
        ## Use single-precision (FP32) LU factorization?
        self.single_prec = True
        ## Apply MC64 row permutation before LU factorization?
        self.row_perm = False
        ## Block-Schur factorization type ('lower', 'upper', 'ldu', 'diag')
        self.schur_type = 'lower'
        ## Scaling factor on parabolized velocity Schur complement
        self.sv_scale = 1.0
        ## Semi-implicit Alfven stabilization coefficient
        self.xmhd_si = 0.0
        ## Semi-implicit acoustic stabilization coefficient
        self.xmhd_si_sound = 0.0
        ## Plasma resistivity [m^2/s]
        self.eta = 1.0
        ## Kinematic fluid viscosity [m^2/s]
        self.nu_visc = 10.0
        ## Rayleigh velocity drag coefficient [1/s]
        self.xmhd_drag = 10.0
        ## Subgrid velocity stabilization coefficient
        self.xmhd_v_subgrid = 1.5e-3
        ## Ion mass number (in proton masses)
        self.mu_ion = 200.0
        ## Inner MHD nominal timestep [s]
        self.dt = 5.0e-3
        ## Linear solver absolute tolerance
        self.lin_tol = 1.0e-8
        ## Linear solver relative tolerance
        self.lin_rtol = 1.0e-10
        ## Nonlinear Newton solver tolerance
        self.nl_tol = 1.0e-7
        ## GMRES Krylov restart length
        self.gmres_ninner = 100
        ## GMRES maximum linear iterations
        self.gmres_maxits = 250
        ## Preconditioner refresh frequency in time steps
        self.xmhd_prefreq = 20
        ## Nonlinear iteration threshold for preconditioner refactorization
        self.nl_update = 8
        ## Use Eisenstat-Walker forcing term for inexact Newton?
        self.ew_forcing = True
        ## Maximum Eisenstat-Walker forcing parameter eta_max
        self.ew_eta_max = 0.35
        ## Subdomain partition counts `(B, V, S)` for local preconditioners
        self.xmhd_nparts = (1, 1, 1)
        ## Magnetic boundary condition ('bc', 'all', etc.)
        self.bbc = 'bc'
        ## Velocity boundary condition ('all', 'n', etc.)
        self.vbc = 'all'
        ## Viscosity operator formulation ('kin' or 'iso')
        self.visc_type = 'kin'

        # Internal tracking for explicit kperp_lcfs_clamp override
        self._kperp_lcfs_clamp_explicit = False
        # Must be added last to lock attributes
        self._initialized = True

    def __setattr__(self, name, value):
        if (name not in self.__dict__) and hasattr(self, '_initialized'):
            raise AttributeError("Cannot add new attribute '{0}' to stella_settings".format(name))
        super().__setattr__(name, value)
        if name == 'kperp_lcfs_clamp' and hasattr(self, '_initialized'):
            super().__setattr__('_kperp_lcfs_clamp_explicit', True)

    def set_solver_preset(self, preset):
        r'''! Apply a named inner MHD & preconditioner solver preset

        Supported presets:
        - `'monolithic_fp32'`: Default production monolithic LU (FP32) with Rayleigh drag
        - `'monolithic_fp64'`: Monolithic LU (FP64) with Rayleigh drag
        - `'block_schur_fp32'`: Block-Schur lower LU (FP32) with semi-implicit stabilization and SER
        - `'block_schur_fp64'`: Block-Schur lower LU (FP64) with semi-implicit stabilization and SER

        @param preset Preset name string
        '''
        key = str(preset).strip().lower()
        if key in ('monolithic_fp32', 'monolithic_fp64'):
            self.pre_mode = 'monolithic'
            self.single_prec = (key == 'monolithic_fp32')
            self.row_perm = False
            self.xmhd_si = 0.0
            self.xmhd_si_sound = 0.0
            self.nu_visc = 10.0
            self.xmhd_drag = 10.0
            self.xmhd_v_subgrid = 1.5e-3
            self.dt = 5.0e-3
            self.dt_relax = 5.0e-3
            self.dt_max = 5.0e-3
            self.ser_factor = 1.0
            self.nsteps_first = 2
            self.nsteps_inner = 2
        elif key in ('block_schur_fp32', 'block_schur_fp64'):
            self.pre_mode = 'block_schur'
            self.single_prec = (key == 'block_schur_fp32')
            self.row_perm = False
            self.schur_type = 'lower'
            self.sv_scale = 1.0
            self.xmhd_si = 0.25
            self.xmhd_si_sound = 0.0
            self.nu_visc = 150.0
            self.xmhd_drag = 0.0
            self.dt = 2.0e-3
            self.dt_relax = 2.0e-3
            self.dt_max = 6.0e-3
            self.ser_factor = 1.3
            self.nsteps_first = 4
            self.nsteps_inner = 4
        else:
            raise ValueError(
                'Unknown solver preset "{0}" (expected "monolithic_fp32", "monolithic_fp64", '
                '"block_schur_fp32", or "block_schur_fp64")'.format(preset)
            )

    def get_c_struct(self):
        r'''! Build C struct representation of settings for the StellaMaker Fortran API

        @result Populated @ref OpenFUSIONToolkit.StellaMaker._interface.stellamaker_settings_cstruct instance
        '''
        if isinstance(self.profile_mode, str):
            pm_key = self.profile_mode.strip().lower()
            if pm_key not in _PROFILE_MODE_MAP:
                raise ValueError(
                    'Invalid profile_mode "{0}" (expected one of {1})'.format(
                        self.profile_mode, ', '.join(sorted(_PROFILE_MODE_MAP.keys()))
                    )
                )
            pm_int = _PROFILE_MODE_MAP[pm_key]
        elif isinstance(self.profile_mode, numbers.Integral) and not isinstance(self.profile_mode, (bool, numpy.bool_)):
            pm_int = int(self.profile_mode)
            if pm_int < 0 or pm_int > 4:
                raise ValueError('Integer profile_mode must be in 0..4')
        else:
            raise ValueError('profile_mode must be a valid mode string or integer in 0..4')
        if int(self.ns) < 4 or int(self.ntr) < 4:
            raise ValueError('Both ns and ntr must be >= 4')
        if int(self.freeb_mode) not in (0, 1, 2):
            raise ValueError('freeb_mode must be 0 (fixed), 1 (Level-1), or 2 (Level-2)')

        lcfs_clamp_use = bool(self.kperp_lcfs_clamp)
        if bool(self.kperp_mask_sol) and (not self._kperp_lcfs_clamp_explicit):
            lcfs_clamp_use = False

        c_struct_instance = stellamaker_settings_cstruct()
        # Real (c_double) fields
        c_struct_instance.perp_ratio = float(self.perp_ratio)
        c_struct_instance.dt_relax = float(self.dt_relax)
        c_struct_instance.dt_max = float(self.dt_max)
        c_struct_instance.ser_factor = float(self.ser_factor)
        c_struct_instance.bs_omega = float(self.bs_omega)
        c_struct_instance.aa_beta = float(self.aa_beta)
        c_struct_instance.nl_tol_max = float(self.nl_tol_max)
        c_struct_instance.nl_tol_min = float(self.nl_tol_min)
        c_struct_instance.si_min = float(self.si_min)
        c_struct_instance.fb_tol = float(self.fb_tol)
        c_struct_instance.bs_tol = float(self.bs_tol)
        c_struct_instance.dB_tol = float(self.dB_tol)
        c_struct_instance.target_beta = float(self.target_beta)
        c_struct_instance.target_Eth = float(self.target_Eth)
        c_struct_instance.helical_bs_cut = float(self.helical_bs_cut)
        c_struct_instance.marker_core_cut = float(self.marker_core_cut)
        c_struct_instance.trace_phi_frac = float(self.trace_phi_frac)
        c_struct_instance.vac_R0 = float(self.vac_R0)
        c_struct_instance.vac_Z0 = float(self.vac_Z0)
        c_struct_instance.eta_vac_ratio = float(self.eta_vac_ratio)
        c_struct_instance.freeb_omega = float(self.freeb_omega)
        c_struct_instance.freeb_init_lcfs_s = float(self.freeb_init_lcfs_s)
        c_struct_instance.freeb_fix_lcfs_s = float(self.freeb_fix_lcfs_s)
        c_struct_instance.freeb_seed_Ip = float(self.freeb_seed_Ip)
        c_struct_instance.freeb_seed_R = float(self.freeb_seed_R)
        c_struct_instance.freeb_seed_a = float(self.freeb_seed_a)
        c_struct_instance.kperp_min_fac = float(self.kperp_min_fac)
        c_struct_instance.kperp_max_fac = float(self.kperp_max_fac)
        c_struct_instance.kperp_env_hw = float(self.kperp_env_hw)
        c_struct_instance.kperp_mask_max = float(self.kperp_mask_max)
        c_struct_instance.kperp_omega = float(self.kperp_omega)
        # Integer (c_int) fields
        c_struct_instance.profile_mode = pm_int
        c_struct_instance.ns = int(self.ns)
        c_struct_instance.ntr = int(self.ntr)
        c_struct_instance.nfp_trace = int(self.nfp_trace)
        c_struct_instance.n_outer = int(self.n_outer)
        c_struct_instance.nsteps_inner = int(self.nsteps_inner)
        c_struct_instance.nsteps_first = int(self.nsteps_first)
        c_struct_instance.divclean_freq = int(self.divclean_freq)
        c_struct_instance.aa_depth = int(self.aa_depth)
        c_struct_instance.freeb_mode = int(self.freeb_mode)
        c_struct_instance.freeb_start_iter = int(self.freeb_start_iter)
        c_struct_instance.kperp_n_passes = int(self.kperp_n_passes)
        c_struct_instance.booz_mmax = int(self.booz_mmax)
        c_struct_instance.booz_nmax = int(self.booz_nmax)
        # Logical (c_bool) fields
        c_struct_instance.enable_bootstrap = bool(self.enable_bootstrap)
        c_struct_instance.freeze_lam_bs = bool(self.freeze_lam_bs)
        c_struct_instance.helical_bs_flatten = bool(self.helical_bs_flatten)
        c_struct_instance.marker_use_mg = bool(self.marker_use_mg)
        c_struct_instance.eval_j_proj = bool(self.eval_j_proj)
        c_struct_instance.use_psi_profile = bool(self.use_psi_profile)
        c_struct_instance.taper_edge = bool(self.taper_edge)
        c_struct_instance.reset_V = bool(self.reset_V)
        c_struct_instance.inexact_nl = bool(self.inexact_nl)
        c_struct_instance.adaptive_nl_tol = bool(self.adaptive_nl_tol)
        c_struct_instance.si_pre_only = bool(self.si_pre_only)
        c_struct_instance.verbose_inner = bool(self.verbose_inner)
        c_struct_instance.pm = bool(self.pm)
        c_struct_instance.kperp_hold_p0 = bool(self.kperp_hold_p0)
        c_struct_instance.kperp_uniform_q = bool(self.kperp_uniform_q)
        c_struct_instance.kperp_lcfs_clamp = lcfs_clamp_use
        c_struct_instance.kperp_mask_islands = bool(self.kperp_mask_islands)
        c_struct_instance.kperp_mask_sol = bool(self.kperp_mask_sol)
        c_struct_instance.kperp_fixed_aniso = bool(self.kperp_fixed_aniso)
        c_struct_instance.extract_boozer = bool(self.extract_boozer)
        c_struct_instance.booz_stel_sym = bool(self.booz_stel_sym)
        c_struct_instance.booz_hanning = bool(self.booz_hanning)
        return c_struct_instance

    def build_xmhd_namelist(self):
        r'''! Build dictionary for `oft_env.oft_in_groups['xmhd_options']`

        @result Dictionary mapping Fortran `xmhd_options` namelist keys to formatted string values
        '''
        if len(self.xmhd_nparts) != 3:
            raise ValueError('xmhd_nparts must be a 3-element tuple/list of integers')
        return {
            'xmhd_jcb': 'T',
            'xmhd_advec': 'F',
            'xmhd_adv_den': 'F',
            'xmhd_adv_temp': 'F',
            'xmhd_hall': 'F',
            'xmhd_ohmic': 'F',
            'xmhd_visc_heat': 'F',
            'xmhd_brag': 'F',
            'xmhd_upwind': 'F',
            'xmhd_therm_equil': 'F',
            'xmhd_mfnk': 'T',
            'xmhd_diss_centered': 'T',
            'xmhd_si': '{0:.12e}'.format(float(self.xmhd_si)),
            'xmhd_si_sound': '{0:.12e}'.format(float(self.xmhd_si_sound)),
            'xmhd_drag': '{0:.12e}'.format(float(self.xmhd_drag)),
            'xmhd_v_subgrid': '{0:.12e}'.format(float(self.xmhd_v_subgrid)),
            'ew_forcing': _fmt_fortran_bool(self.ew_forcing),
            'ew_eta_max': '{0:.12e}'.format(float(self.ew_eta_max)),
            'bbc': "'{0}'".format(self.bbc),
            'vbc': "'{0}'".format(self.vbc),
            'nbc': "'n'",
            'tbc': "'d'",
            'visc_type': "'{0}'".format(self.visc_type),
            'mu_ion': '{0:.12e}'.format(float(self.mu_ion)),
            'dt': '{0:.12e}'.format(float(self.dt)),
            'eta': '{0:.12e}'.format(float(self.eta)),
            'eta_temp': '-1.0',
            'nu_visc': '{0:.12e}'.format(float(self.nu_visc)),
            'nu_par': '-1.0',
            'lin_tol': '{0:.12e}'.format(float(self.lin_tol)),
            'lin_rtol': '{0:.12e}'.format(float(self.lin_rtol)),
            'nl_tol': '{0:.12e}'.format(float(self.nl_tol)),
            'gmres_ninner': '{0:d}'.format(int(self.gmres_ninner)),
            'gmres_maxits': '{0:d}'.format(int(self.gmres_maxits)),
            'xmhd_prefreq': '{0:d}'.format(int(self.xmhd_prefreq)),
            'nl_update': '{0:d}'.format(int(self.nl_update)),
            'xmhd_nparts': '{0:d},{1:d},{2:d}'.format(
                int(self.xmhd_nparts[0]), int(self.xmhd_nparts[1]), int(self.xmhd_nparts[2])
            ),
        }

    def build_pre_xml(self):
        r'''! Build XML preconditioner string for the inner 5-field `(B, V)` MHD solver

        @result XML string containing `<oft><xmhd><pre ...>...</pre></xmhd></oft>`
        '''
        mode = str(self.pre_mode).strip().lower()
        if mode not in ('monolithic', 'block_schur'):
            raise ValueError(
                'Invalid pre_mode "{0}" (expected "monolithic" or "block_schur")'.format(self.pre_mode)
            )
        pkg_key = str(self.lu_package).strip().lower()
        if pkg_key not in _LU_PACKAGE_MAP:
            raise ValueError(
                'Invalid lu_package "{0}" (expected one of {1})'.format(
                    self.lu_package, ', '.join(sorted(_LU_PACKAGE_MAP.keys()))
                )
            )
        pkg = _LU_PACKAGE_MAP[pkg_key]
        row_perm_str = _fmt_fortran_bool(self.row_perm)
        sp_str = _fmt_fortran_bool(self.single_prec)

        def _lu_body(indent):
            lines = [
                '{0}<package>{1}</package>'.format(indent, pkg),
                '{0}<row_perm>{1}</row_perm>'.format(indent, row_perm_str),
                '{0}<single_prec>{1}</single_prec>'.format(indent, sp_str),
            ]
            if pkg == 'strumpack':
                lines.append('{0}<strumpack>'.format(indent))
                lines.append('{0}  <comp_type>none</comp_type>'.format(indent))
                lines.append('{0}</strumpack>'.format(indent))
            return '\n'.join(lines)

        if mode == 'monolithic':
            return (
                '<oft>\n'
                '  <xmhd>\n'
                '    <pre type="lu">\n'
                '{0}\n'
                '    </pre>\n'
                '  </xmhd>\n'
                '</oft>\n'
            ).format(_lu_body('      '))

        stype = str(self.schur_type).strip().lower()
        if stype not in _SCHUR_TYPES:
            raise ValueError(
                'Invalid schur_type "{0}" (expected one of {1})'.format(
                    self.schur_type, ', '.join(_SCHUR_TYPES)
                )
            )
        solver_body = _lu_body('          ')
        return (
            '<oft>\n'
            '  <xmhd>\n'
            '    <pre type="block_schur">\n'
            '      <schur_type>{0}</schur_type>\n'
            '      <sv_scale>{1:.12g}</sv_scale>\n'
            '      <b_pre>\n'
            '        <solver type="lu">\n'
            '{2}\n'
            '        </solver>\n'
            '      </b_pre>\n'
            '      <v_pre>\n'
            '        <solver type="lu">\n'
            '{2}\n'
            '        </solver>\n'
            '      </v_pre>\n'
            '    </pre>\n'
            '  </xmhd>\n'
            '</oft>\n'
        ).format(stype, float(self.sv_scale), solver_body)


class StellaMaker_field_interpolator:
    '''! Interpolation class for StellaMaker 3D equilibrium fields'''
    def __init__(self, stellamaker_obj, int_ptr, field_id, dim):
        '''! Initialize interpolation object

        @param stellamaker_obj Parent StellaMaker instance
        @param int_ptr Opaque pointer to Fortran interpolation object
        @param field_id Field selector (1=B, 2=J, 3=p, 4=T)
        @param dim Field dimension (3 for vector B/J, 1 for scalar p/T)
        '''
        self.cell = c_int(-1)
        self.field_id = int(field_id)
        self.dim = int(dim)
        self._val = numpy.zeros((3,), dtype=numpy.float64)
        self.stellamaker_obj = stellamaker_obj
        self._int_ptr = int_ptr

    def close(self):
        '''! Explicitly release the underlying Fortran interpolation object'''
        if (not self._int_ptr) or (self.stellamaker_obj is None):
            return
        if not self.stellamaker_obj._sm_ptr:
            self._int_ptr = c_void_p()
            return
        pt_dummy = numpy.zeros((3,), dtype=numpy.float64)
        error_string = self.stellamaker_obj._oft_env.get_c_errorbuff()
        stellamaker_apply_field_interp(
            self.stellamaker_obj._sm_ptr,
            self._int_ptr,
            -self.field_id,
            pt_dummy,
            self._val,
            ctypes.byref(self.cell),
            error_string,
        )
        self._int_ptr = c_void_p()

    def __del__(self):
        '''! Destroy underlying Fortran interpolation object'''
        try:
            self.close()
        except Exception:
            pass

    def eval(self, pt):
        '''! Evaluate field at a single 3D point in OFT mesh coordinates

        @param pt Evaluation point `[3]` in OFT mesh coordinates `(x, y, z) = (Z, X, Y)_dev`
        @result 3-element NumPy array for vector fields (`B`, `J`) or scalar `float` for (`p`, `T`)
        '''
        if not self._int_ptr:
            raise RuntimeError('Field interpolator has been closed')
        pt_arr = numpy.ascontiguousarray(pt, dtype=numpy.float64)
        if pt_arr.shape != (3,):
            raise ValueError('Evaluation point must have shape (3,)')
        error_string = self.stellamaker_obj._oft_env.get_c_errorbuff()
        stellamaker_apply_field_interp(
            self.stellamaker_obj._sm_ptr,
            self._int_ptr,
            self.field_id,
            pt_arr,
            self._val,
            ctypes.byref(self.cell),
            error_string,
        )
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())
        if self.dim == 1:
            return float(self._val[0])
        return self._val.copy()

    def eval_points(self, pts):
        '''! Evaluate field over an array of 3D points in OFT mesh coordinates

        @param pts Evaluation points with shape `(N, 3)`
        @result NumPy array of shape `(N, 3)` for vector fields or `(N,)` for scalar fields
        '''
        pts_arr = numpy.ascontiguousarray(pts, dtype=numpy.float64)
        if pts_arr.ndim != 2 or pts_arr.shape[1] != 3:
            raise ValueError('Evaluation points must have shape (N, 3)')
        npts = pts_arr.shape[0]
        if self.dim == 1:
            out = numpy.zeros((npts,), dtype=numpy.float64)
            for i in range(npts):
                out[i] = self.eval(pts_arr[i])
        else:
            out = numpy.zeros((npts, 3), dtype=numpy.float64)
            for i in range(npts):
                out[i, :] = self.eval(pts_arr[i])
        return out


class StellaMaker:
    '''! StellaMaker 3D MHD equilibrium solver class'''
    def __init__(self, oft_env):
        '''! Initialize StellaMaker object

        @param oft_env OFT runtime environment object (See @ref OpenFUSIONToolkit._core.OFT_env "OFT_env")
        '''
        ## OFT execution environment
        self._oft_env = oft_env
        ## Internal StellaMaker Fortran object pointer
        self._sm_ptr = c_void_p()
        ## Internal volume mesh pointer
        self._mesh_ptr = c_void_p()
        ## Internal XML preconditioner root pointer
        self._xml_ptr = c_void_p()
        ## Number of regions in loaded mesh
        self.nregs = -1
        ## MHD finite element polynomial order
        self.order = None
        ## Marker temperature finite element polynomial order
        self.marker_order = None
        ## Number of toroidal field periods
        self.nfp = None
        ## Quasi-symmetry helicity N
        self.qs_N = 0
        ## Whether setup_model() has completed
        self._setup_done = False
        ## Whether XDMF I/O has been initialized
        self._io_ready = False
        ## I/O basepath for XDMF output
        self._io_basepath = '.'
        ## Weak references to active field interpolators for safe teardown
        self._interps = []
        ## General StellaMaker and inner MHD solver settings
        self.settings = stella_settings()
        # Allocate Fortran StellaMaker handle
        self._alloc()

    def _alloc(self):
        '''! Allocate the underlying Fortran StellaMaker wrapper instance'''
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_alloc(ctypes.byref(self._sm_ptr), error_string)
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())

    def _close_interps(self):
        '''! Close any still-alive field interpolators before destroying Fortran state'''
        for ref in self._interps:
            interp = ref()
            if interp is not None:
                interp.close()
        self._interps = []

    def reset(self):
        '''! Destroy underlying Fortran state to allow setting up a new mesh or instance'''
        self._close_interps()
        if self._sm_ptr:
            error_string = self._oft_env.get_c_errorbuff()
            stellamaker_destroy(self._sm_ptr, error_string)
            if error_string.value != b'':
                raise RuntimeError(error_string.value.decode())
            self._sm_ptr = c_void_p()
        self._mesh_ptr = c_void_p()
        self._xml_ptr = c_void_p()
        self.nregs = -1
        self.order = None
        self.marker_order = None
        self.nfp = None
        self.qs_N = 0
        self._setup_done = False
        self._io_ready = False
        self._io_basepath = '.'
        self.settings = stella_settings()

    def __del__(self):
        '''! Release underlying Fortran StellaMaker object on garbage collection'''
        try:
            self._close_interps()
            if getattr(self, '_sm_ptr', None) and self._sm_ptr:
                error_string = self._oft_env.get_c_errorbuff()
                stellamaker_destroy(self._sm_ptr, error_string)
                self._sm_ptr = c_void_p()
        except Exception:
            pass

    def setup_model(self, mesh_file=None, r=None, lc=None, reg=None, grid_order=2, order=3,
                    marker_order=None, nfp=5, qs_N=0, minlev=-1, periodic=True, xml_filename=None):
        r'''! Load a 3D rotationally periodic volume mesh and initialize StellaMaker FE spaces

        A mesh should be specified either via `mesh_file` (native OFT HDF5 format)
        or in-memory arrays `(r, lc[, reg])`. Any preconditioner preset or inner MHD
        parameters configured on `self.settings` prior to this call are written to
        the runtime `xmhd_options` namelist and preconditioner XML.

        @param mesh_file Path to native OFT 3D periodic mesh HDF5 file
        @param r Mesh vertex coordinates `[np, 3]` (alternative to `mesh_file`)
        @param lc Mesh cell connectivity `[nc, npc]` (base zero, alternative to `mesh_file`)
        @param reg Mesh cell region IDs `[nc]` (base one, optional)
        @param grid_order Mesh geometry representation order (1: linear, 2: quadratic)
        @param order Finite element polynomial order for MHD fields (default: 3)
        @param marker_order Decoupled Lagrange FE order for marker T (defaults to `order + 1`
        when `order >= 2`, or pass `0`/`order` to couple with `order`)
        @param nfp Number of toroidal field periods (default: 5)
        @param qs_N Quasi-symmetry helicity N (default: 0)
        @param minlev Minimum multigrid level (-1 disables multigrid)
        @param periodic Apply rotational periodicity stored in `mesh_file`? (default: True)
        @param xml_filename Optional path to custom XML preconditioner file (if `None`,
        generated automatically from `self.settings.build_pre_xml()`)
        '''
        if self._setup_done:
            raise ValueError('Model already setup, call "reset()" before loading a new mesh')
        if not self._sm_ptr:
            self._alloc()
        if periodic and (mesh_file is None):
            raise ValueError('"periodic=True" requires a native mesh_file')
        if marker_order is None:
            marker_order_use = int(order) + 1 if int(order) >= 2 else 0
        else:
            marker_order_use = int(marker_order)

        # Configure namelist groups (mesh + xmhd_options) before loading mesh
        self._oft_env.oft_in_groups['xmhd_options'] = self.settings.build_xmhd_namelist()
        nregs = c_int()
        if mesh_file is not None:
            if (r is not None) or (lc is not None) or (reg is not None):
                raise ValueError('Specify either "mesh_file" or ("r", "lc", "reg"), not both')
            if not os.path.exists(mesh_file):
                raise FileNotFoundError('Mesh file "{0}" does not exist'.format(mesh_file))
            np_dummy = c_int(-1)
            rfake = numpy.ones((1, 1), dtype=numpy.float64)
            lcfake = numpy.ones((1, 1), dtype=numpy.int32)
            regfake = numpy.ones((1,), dtype=numpy.int32)
            self._oft_env.oft_in_groups['mesh_options'] = {
                'cad_type': '0',
                'nlevels': '1',
                'nbase': '1',
                'grid_order': '{0:d}'.format(int(grid_order)),
            }
            self._oft_env.oft_in_groups['native_mesh_options'] = {
                'filename': '"{0}"'.format(mesh_file),
                'reflect': 'F',
                'ref_periodic': _fmt_fortran_bool(periodic),
            }
            self._oft_env.update_oft_in()
            oft_setup_vmesh(
                np_dummy, rfake, np_dummy, np_dummy, lcfake, regfake,
                ctypes.byref(nregs), ctypes.byref(self._mesh_ptr),
            )
        elif r is not None:
            if lc is None:
                raise ValueError('"lc" must be provided when specifying "r"')
            r_arr = numpy.ascontiguousarray(r, dtype=numpy.float64)
            lc_arr = numpy.ascontiguousarray(lc, dtype=numpy.int32)
            if r_arr.ndim != 2 or r_arr.shape[1] != 3:
                raise ValueError('Point list "r" must have shape (np, 3)')
            if lc_arr.ndim != 2:
                raise ValueError('Cell list "lc" must be 2D')
            np_c = c_int(r_arr.shape[0])
            npc_c = c_int(lc_arr.shape[1])
            nc_c = c_int(lc_arr.shape[0])
            if reg is None:
                reg_arr = numpy.ones((nc_c.value,), dtype=numpy.int32)
            else:
                reg_arr = numpy.ascontiguousarray(reg, dtype=numpy.int32)
            self._oft_env.update_oft_in()
            oft_setup_vmesh(
                np_c, r_arr, npc_c, nc_c, lc_arr + 1, reg_arr,
                ctypes.byref(nregs), ctypes.byref(self._mesh_ptr),
            )
        else:
            raise ValueError('Either "mesh_file" or ("r", "lc") must be provided')
        self.nregs = nregs.value

        # Load XML preconditioner definition (custom or generated from settings)
        self._xml_ptr = c_void_p()
        if xml_filename is None:
            tmp_xml = self._oft_env.unique_tmpfile('sm_pre.xml')
            try:
                with open(tmp_xml, 'w') as fid:
                    fid.write(self.settings.build_pre_xml())
                oftpy_load_xml(self._oft_env.path2c(tmp_xml), ctypes.byref(self._xml_ptr))
            finally:
                if os.path.exists(tmp_xml):
                    try:
                        os.remove(tmp_xml)
                    except OSError:
                        pass
        else:
            if not os.path.exists(xml_filename):
                raise FileNotFoundError('XML file "{0}" does not exist'.format(xml_filename))
            oftpy_load_xml(self._oft_env.path2c(xml_filename), ctypes.byref(self._xml_ptr))
        if not self._xml_ptr:
            raise RuntimeError('Failed to parse XML preconditioner definition')

        # Construct FE spaces and equilibrium diagnostic state
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_setup(
            self._sm_ptr,
            self._mesh_ptr,
            int(order),
            marker_order_use,
            int(minlev),
            int(nfp),
            int(qs_N),
            self._xml_ptr,
            error_string,
        )
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())

        self.order = int(order)
        self.marker_order = marker_order_use if marker_order_use > 0 else int(order)
        self.nfp = int(nfp)
        self.qs_N = int(qs_N)
        self._setup_done = True
        self.update_settings()

    def update_settings(self):
        '''! Synchronize `self.settings` with the Fortran solver and `xmhd_options` namelist'''
        if not self._sm_ptr:
            raise RuntimeError('StellaMaker instance is not allocated')
        c_settings = self.settings.get_c_struct()
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_set_settings(self._sm_ptr, ctypes.byref(c_settings), error_string)
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())
        self._oft_env.oft_in_groups['xmhd_options'] = self.settings.build_xmhd_namelist()
        self._oft_env.update_oft_in()

    def init_vacuum(self, flux, vac_R0, vac_Z0=0.0):
        '''! Initialize fixed-boundary magnetic field with a harmonic vacuum toroidal flux mode

        @param flux Toroidal magnetic flux [Wb]
        @param vac_R0 Reference magnetic axis major radius R0 [m]
        @param vac_Z0 Reference magnetic axis vertical coordinate Z0 [m] (default: 0.0)
        '''
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_init_vacuum(
            self._sm_ptr, float(flux), float(vac_R0), float(vac_Z0), error_string
        )
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())
        self.settings.vac_R0 = float(vac_R0)
        self.settings.vac_Z0 = float(vac_Z0)
        self.settings.freeb_mode = 0

    def load_coils(self, coils_file, R0_B0_tf=0.0):
        '''! Load 3D MAKEGRID/SIMSOPT coil filaments from file for free-boundary initialization

        @param coils_file Path to MAKEGRID `coils.*` file (empty string or `None` for TF-only)
        @param R0_B0_tf Optional axisymmetric toroidal field term `R0 * B0` [T*m] (default: 0.0)
        '''
        fname = '' if coils_file is None else os.fspath(coils_file)
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_load_coils(
            self._sm_ptr, self._oft_env.path2c(fname), float(R0_B0_tf), error_string
        )
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())

    def set_coils(self, r1, r2, cur, R0_B0_tf=0.0):
        '''! Set 3D coil filament segments directly from NumPy arrays in device `(X, Y, Z)` [m]

        @param r1 Segment start points with shape `(nseg, 3)` [m]
        @param r2 Segment end points with shape `(nseg, 3)` [m]
        @param cur Segment currents with shape `(nseg,)` [A]
        @param R0_B0_tf Optional axisymmetric toroidal field term `R0 * B0` [T*m] (default: 0.0)
        '''
        r1_arr = numpy.ascontiguousarray(r1, dtype=numpy.float64)
        r2_arr = numpy.ascontiguousarray(r2, dtype=numpy.float64)
        cur_arr = numpy.ascontiguousarray(cur, dtype=numpy.float64)
        if r1_arr.ndim != 2 or r1_arr.shape[1] != 3:
            raise ValueError('"r1" must have shape (nseg, 3)')
        if r2_arr.shape != r1_arr.shape:
            raise ValueError('"r2" must match shape of "r1" (nseg, 3)')
        if cur_arr.ndim != 1 or cur_arr.shape[0] != r1_arr.shape[0]:
            raise ValueError('"cur" must have shape (nseg,)')
        nseg = r1_arr.shape[0]
        r1_ptr = r1_arr.ctypes.data_as(c_void_p) if nseg > 0 else c_void_p()
        r2_ptr = r2_arr.ctypes.data_as(c_void_p) if nseg > 0 else c_void_p()
        cur_ptr = cur_arr.ctypes.data_as(c_void_p) if nseg > 0 else c_void_p()
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_set_coils(
            self._sm_ptr, int(nseg), r1_ptr, r2_ptr, cur_ptr, float(R0_B0_tf), error_string
        )
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())

    def init_freeb_vacuum(self, freeb_mode=2):
        '''! Initialize free-boundary vacuum magnetic field via exact Hodge decomposition of coils

        @param freeb_mode Free-boundary mode (`1`: Level-1 conducting shell, `2`: Level-2 open Biot-Savart)
        '''
        self.settings.freeb_mode = int(freeb_mode)
        self.update_settings()
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_init_freeb_vacuum(self._sm_ptr, int(freeb_mode), error_string)
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())

    def init_vmec(self, vmec_bin_file):
        '''! Initialize fixed-boundary magnetic field from a periodic 3D VMEC binary field grid

        @param vmec_bin_file Path to binary VMEC `(BR, Bphi, BZ)` grid file
        '''
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_init_vmec3d(
            self._sm_ptr, self._oft_env.path2c(os.fspath(vmec_bin_file)), error_string
        )
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())
        self.settings.freeb_mode = 0

    def add_tokamaker_field(self, tok2d_file):
        '''! Superpose an axisymmetric 2D TokaMaker plasma field onto the free-boundary vacuum field

        @param tok2d_file Path to 2D TokaMaker `(BR, Bphi, BZ)` field table
        '''
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_add_tok2d(
            self._sm_ptr, self._oft_env.path2c(os.fspath(tok2d_file)), error_string
        )
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())

    def load_checkpoint(self, filename, restart_order=0):
        '''! Load equilibrium state (`B`, optional `V`, `lam_bs_1d`) from an HDF5 checkpoint

        @param filename Path to HDF5 checkpoint file
        @param restart_order Source FE order for prolongation (`0` or `self.order` for direct load)
        '''
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_load_checkpoint(
            self._sm_ptr, self._oft_env.path2c(os.fspath(filename)), int(restart_order), error_string
        )
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())

    def save_checkpoint(self, filename):
        '''! Save current equilibrium fields (`B`, `V`, `T`, `p`, `lam_bs_1d`) to an HDF5 checkpoint

        @param filename Output HDF5 checkpoint path
        '''
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_save_checkpoint(
            self._sm_ptr, self._oft_env.path2c(os.fspath(filename)), error_string
        )
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())

    def set_profiles(self, prof_type=2, n0=1.0e20, n_edge=1.0e19, T0=1948.9, T_edge=100.0,
                     Zeff=1.0, Zion=1.0, alpha_T=0.5, taper_p_edge=False, s_taper_p=0.9,
                     p_prof=None, lam_prof=None, ext_prof_on_psi=True, target_Itor=0.0,
                     fix_Ip_target=False, ip_ctrl_omega=0.5, ext_lam_scale=1.0,
                     kperp_prof=None, q_prof=None, eccd=None):
        r'''! Configure kinetic pressure, parallel current, transport, and ECCD profiles

        Tabular profile arguments (`p_prof`, `lam_prof`, `kperp_prof`, `q_prof`) each accept:
        - a TokaMaker-style dict `{'x': s_arr, 'y': val_arr}`,
        - a `(s_arr, val_arr)` tuple of 1D arrays, or
        - a path to a 2-column ASCII `.dat` profile file.

        @param prof_type Analytic profile family (`1`: P1, `2`: P2, `3`: P3)
        @param n0 Core electron density [m^-3]
        @param n_edge Edge electron density [m^-3]
        @param T0 Core temperature [eV]
        @param T_edge Edge temperature floor [eV]
        @param Zeff Effective ion charge
        @param Zion Main ion charge
        @param alpha_T Temperature exponent (P3)
        @param taper_p_edge Apply smooth C^2 edge pressure taper?
        @param s_taper_p Taper onset coordinate in normalized flux `s`
        @param p_prof Optional tabular target pressure profile `p(s)` [Pa]
        @param lam_prof Optional tabular parallel current profile `lambda(s)` [A/(T*m^2)]
        @param ext_prof_on_psi Tabular `p_prof` defined on `s_psi` (`True`) or `s_T` (`False`)?
        @param target_Itor Optional target total toroidal current [A]
        @param fix_Ip_target Enable closed-loop Ip feedback controller?
        @param ip_ctrl_omega Damping gain for closed-loop Ip feedback controller
        @param ext_lam_scale Scale factor for external inductive lambda profile
        @param kperp_prof Optional tabular `kperp/kpar(s_Phi)` profile for direct transport
        @param q_prof Optional tabular heating source `Q(s_Phi)` profile
        @param eccd Optional Gaussian ECCD dict `{'I_target': ..., 's0': ..., 'sigma': ...}`
        '''
        # 1. Analytic kinetic profile baseline
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_set_analytic_profile(
            self._sm_ptr,
            int(prof_type),
            float(n0),
            float(n_edge),
            float(T0),
            float(T_edge),
            float(Zeff),
            float(Zion),
            float(alpha_T),
            bool(taper_p_edge),
            float(s_taper_p),
            error_string,
        )
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())

        # 2. Optional tabular pressure profile
        sp_arr, p_arr = _parse_profile_input(p_prof, 'p_prof')
        if sp_arr is not None:
            error_string = self._oft_env.get_c_errorbuff()
            stellamaker_set_p_profile(
                self._sm_ptr,
                int(sp_arr.shape[0]),
                sp_arr.ctypes.data_as(c_void_p),
                p_arr.ctypes.data_as(c_void_p),
                bool(ext_prof_on_psi),
                error_string,
            )
            if error_string.value != b'':
                raise RuntimeError(error_string.value.decode())

        # 3. Optional tabular parallel current profile and Ip controller
        sl_arr, lam_arr = _parse_profile_input(lam_prof, 'lam_prof')
        npts_l = int(sl_arr.shape[0]) if sl_arr is not None else 0
        sl_ptr = sl_arr.ctypes.data_as(c_void_p) if sl_arr is not None else c_void_p()
        lam_ptr = lam_arr.ctypes.data_as(c_void_p) if lam_arr is not None else c_void_p()
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_set_lam_profile(
            self._sm_ptr,
            npts_l,
            sl_ptr,
            lam_ptr,
            float(target_Itor),
            bool(fix_Ip_target),
            float(ip_ctrl_omega),
            float(ext_lam_scale),
            error_string,
        )
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())

        # 4. Optional transport tables kperp(s_Phi) and Q(s_Phi)
        sk_arr, k_arr = _parse_profile_input(kperp_prof, 'kperp_prof')
        sq_arr, q_arr = _parse_profile_input(q_prof, 'q_prof')
        npts_k = int(sk_arr.shape[0]) if sk_arr is not None else 0
        npts_q = int(sq_arr.shape[0]) if sq_arr is not None else 0
        sk_ptr = sk_arr.ctypes.data_as(c_void_p) if sk_arr is not None else c_void_p()
        k_ptr = k_arr.ctypes.data_as(c_void_p) if k_arr is not None else c_void_p()
        sq_ptr = sq_arr.ctypes.data_as(c_void_p) if sq_arr is not None else c_void_p()
        q_ptr = q_arr.ctypes.data_as(c_void_p) if q_arr is not None else c_void_p()
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_set_transport_profiles(
            self._sm_ptr, npts_k, sk_ptr, k_ptr, npts_q, sq_ptr, q_ptr, error_string
        )
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())

        # 5. Optional Gaussian ECCD current drive
        if eccd is not None:
            if not isinstance(eccd, dict) or ('I_target' not in eccd):
                raise ValueError('eccd must be a dict containing at least "I_target"')
            cd_I = float(eccd['I_target'])
            cd_s0 = float(eccd.get('s0', 0.25))
            cd_sigma = float(eccd.get('sigma', 0.08))
        else:
            cd_I = 0.0
            cd_s0 = 0.25
            cd_sigma = 0.08
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_set_eccd(self._sm_ptr, cd_I, cd_s0, cd_sigma, error_string)
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())

    def solve(self):
        '''! Run the 3D MHD fixed-point equilibrium outer Picard/Anderson solve

        Synchronizes `self.settings` before invoking the Fortran solver.

        @result Dictionary with keys:
          - `'converged'` (`bool`): whether convergence tolerances were met
          - `'n_outer'` (`int`): number of outer iterations completed
          - `'timings_prod'` (`dict`): production stage wall times [s]
          - `'timings_nonprod'` (`dict`): diagnostic/post-processing wall times [s]
          - `'stats'` (`dict`): global equilibrium scalar diagnostics from `get_stats()`
        '''
        self.update_settings()
        n_outer_done = c_int(0)
        converged = c_bool(False)
        t_prod = numpy.zeros((8,), dtype=numpy.float64)
        t_nonprod = numpy.zeros((5,), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_solve(
            self._sm_ptr,
            ctypes.byref(n_outer_done),
            ctypes.byref(converged),
            t_prod,
            t_nonprod,
            error_string,
        )
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())
        return {
            'converged': bool(converged.value),
            'n_outer': int(n_outer_done.value),
            'timings_prod': {
                'total': float(t_prod[0]),
                'setup': float(t_prod[1]),
                'mhd': float(t_prod[2]),
                'freeb': float(t_prod[3]),
                'marker_T': float(t_prod[4]),
                'topo_trace': float(t_prod[5]),
                'p_solve': float(t_prod[6]),
                'boot_bin': float(t_prod[7]),
            },
            'timings_nonprod': {
                'total': float(t_nonprod[0]),
                'loop_diag': float(t_nonprod[1]),
                'post_poinc': float(t_nonprod[2]),
                'post_chord': float(t_nonprod[3]),
                'post_eval_io': float(t_nonprod[4]),
            },
            'stats': self.get_stats(),
        }

    def get_stats(self):
        '''! Retrieve global equilibrium scalar metrics

        @result Dictionary mapping all `stellamaker_stats_type` field names to Python scalars
        '''
        stats_c = stellamaker_stats_cstruct()
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_get_stats(self._sm_ptr, ctypes.byref(stats_c), error_string)
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())
        out = {}
        for fname, ftype in stellamaker_stats_cstruct._fields_:
            val = getattr(stats_c, fname)
            out[fname] = int(val) if ftype is c_int else float(val)
        return out

    def get_profiles(self):
        '''! Retrieve 1D flux-surface equilibrium profiles of length `ns + 1`

        @result Dictionary of 1D `float64` NumPy arrays: `s_grid`, `s_psi`,
        `s_psi_lcfs` (unclipped toroidal flux normalized to the equilibrium
        LCFS toroidal flux, with `0.0` at the axis, `1.0` at the LCFS, and
        `> 1.0` in the open SOL / chaotic edge), `V`, `Phi_tor`, `iota`, `p`,
        `lam_bs`, `eps`, `ft`, `jdotB_bs`
        '''
        stats = self.get_stats()
        ns = int(stats['ns'])
        nlen = ns + 1
        s_grid = numpy.zeros((nlen,), dtype=numpy.float64)
        s_psi = numpy.zeros((nlen,), dtype=numpy.float64)
        vol = numpy.zeros((nlen,), dtype=numpy.float64)
        phi_tor = numpy.zeros((nlen,), dtype=numpy.float64)
        iota = numpy.zeros((nlen,), dtype=numpy.float64)
        p_prof = numpy.zeros((nlen,), dtype=numpy.float64)
        lam_bs = numpy.zeros((nlen,), dtype=numpy.float64)
        eps = numpy.zeros((nlen,), dtype=numpy.float64)
        ft = numpy.zeros((nlen,), dtype=numpy.float64)
        jdotb_bs = numpy.zeros((nlen,), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_get_profiles(
            self._sm_ptr,
            ns,
            s_grid.ctypes.data_as(c_void_p),
            s_psi.ctypes.data_as(c_void_p),
            vol.ctypes.data_as(c_void_p),
            phi_tor.ctypes.data_as(c_void_p),
            iota.ctypes.data_as(c_void_p),
            p_prof.ctypes.data_as(c_void_p),
            lam_bs.ctypes.data_as(c_void_p),
            eps.ctypes.data_as(c_void_p),
            ft.ctypes.data_as(c_void_p),
            jdotb_bs.ctypes.data_as(c_void_p),
            error_string,
        )
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())
        phi_t = abs(float(stats['Phi_t']))
        s_stoch = float(stats['s_stoch'])
        if (0.0 < s_stoch < 0.9999) and (phi_t > 1.0e-30):
            phi_lcfs_eff = abs(s_stoch) * phi_t
        elif abs(float(stats['Phi_lcfs'])) > 1.0e-30:
            phi_lcfs_eff = abs(float(stats['Phi_lcfs']))
        else:
            phi_lcfs_eff = phi_t
        s_psi_lcfs = numpy.abs(phi_tor) / max(phi_lcfs_eff, 1.0e-30)
        return {
            's_grid': s_grid,
            's_psi': s_psi,
            's_psi_lcfs': s_psi_lcfs,
            'V': vol,
            'Phi_tor': phi_tor,
            'iota': iota,
            'p': p_prof,
            'lam_bs': lam_bs,
            'eps': eps,
            'ft': ft,
            'jdotB_bs': jdotb_bs,
        }

    def trace_poincare(self, ntr=None, nfp_trace=None, phi_launch=0.0,
                       eval_p=True, eval_T=True, poinc_prefix=None):
        '''! Trace magnetic field lines and return Poincare punctures in memory

        Returned `line` (`0..ntr-1`) and `plane` (`0..2`, corresponding to
        `phi = 0`, `pi/(2*nfp)`, and `pi/nfp`) are 0-based indices.

        @param ntr Number of field lines to launch (`None` uses active state `ntr`)
        @param nfp_trace Number of field periods to trace (`None` uses `self.settings.nfp_trace`)
        @param phi_launch Launch toroidal angle [rad] (default: 0.0)
        @param eval_p Evaluate FE pressure `p` at punctures? (default: True)
        @param eval_T Evaluate FE marker `T` at punctures? (default: True)
        @param poinc_prefix Optional ASCII output prefix (default: `None`, memory-only)
        @result Dictionary `{'R', 'Z', 'p', 'T', 'line', 'plane', 'npts'}`
        '''
        ntr_eff = int(self.get_stats()['ntr']) if ntr is None else int(ntr)
        nfp_eff = int(self.settings.nfp_trace) if nfp_trace is None else int(nfp_trace)
        max_pts = ntr_eff * nfp_eff * 3 + 1024
        r_out = numpy.zeros((max_pts,), dtype=numpy.float64)
        z_out = numpy.zeros((max_pts,), dtype=numpy.float64)
        p_out = numpy.zeros((max_pts,), dtype=numpy.float64)
        t_out = numpy.zeros((max_pts,), dtype=numpy.float64)
        line_out = numpy.zeros((max_pts,), dtype=numpy.int32)
        plane_out = numpy.zeros((max_pts,), dtype=numpy.int32)
        npts_out = c_int(0)
        prefix_str = '' if poinc_prefix is None else os.fspath(poinc_prefix)
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_trace_poincare(
            self._sm_ptr,
            ntr_eff,
            nfp_eff,
            float(phi_launch),
            bool(eval_p),
            bool(eval_T),
            int(max_pts),
            ctypes.byref(npts_out),
            r_out.ctypes.data_as(c_void_p),
            z_out.ctypes.data_as(c_void_p),
            p_out.ctypes.data_as(c_void_p),
            t_out.ctypes.data_as(c_void_p),
            line_out.ctypes.data_as(c_void_p),
            plane_out.ctypes.data_as(c_void_p),
            self._oft_env.path2c(prefix_str),
            error_string,
        )
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())
        npts = int(npts_out.value)
        return {
            'R': r_out[:npts].copy(),
            'Z': z_out[:npts].copy(),
            'p': p_out[:npts].copy(),
            'T': t_out[:npts].copy(),
            'line': (line_out[:npts] - 1).copy(),
            'plane': (plane_out[:npts] - 1).copy(),
            'npts': npts,
        }

    def eval_poloidal_grid(self, phi=0.0, nr=100, nz=100, z_chord=None):
        '''! Evaluate exact FE fields `(BR, Bphi, BZ, p, T)` on a 2D poloidal `(R, Z)` grid or 1D chord

        When `nz == 1` (or `z_chord` is specified), a 1D radial chord at `Z = z_chord`
        is evaluated and 2D field arrays are squeezed to 1D `(nr,)`.

        @param phi Toroidal plane angle [rad] (default: 0.0)
        @param nr Number of radial grid points (default: 100)
        @param nz Number of vertical grid points (`1` for 1D chord; default: 100)
        @param z_chord Optional vertical coordinate [m] forcing a 1D chord (`nz = 1`)
        @result Dictionary `{'R', 'Z', 'inside', 'BR', 'Bphi', 'BZ', 'p', 'T'}` with
        2D arrays of shape `(nz, nr)` (or 1D `(nr,)` when `nz == 1`)
        '''
        nr_use = int(nr)
        if z_chord is not None:
            nz_use = 1
            z_chord_val = float(z_chord)
        else:
            nz_use = int(nz)
            z_chord_val = 0.0
        if nr_use < 1 or nz_use < 1:
            raise ValueError('nr and nz must both be >= 1')
        r_out = numpy.zeros((nr_use,), dtype=numpy.float64)
        z_out = numpy.zeros((nz_use,), dtype=numpy.float64)
        inside_out = numpy.zeros((nz_use, nr_use), dtype=numpy.int32)
        br_out = numpy.zeros((nz_use, nr_use), dtype=numpy.float64)
        bphi_out = numpy.zeros((nz_use, nr_use), dtype=numpy.float64)
        bz_out = numpy.zeros((nz_use, nr_use), dtype=numpy.float64)
        p_out = numpy.zeros((nz_use, nr_use), dtype=numpy.float64)
        t_out = numpy.zeros((nz_use, nr_use), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_eval_poloidal_grid(
            self._sm_ptr,
            float(phi),
            nr_use,
            nz_use,
            z_chord_val,
            r_out.ctypes.data_as(c_void_p),
            z_out.ctypes.data_as(c_void_p),
            inside_out.ctypes.data_as(c_void_p),
            br_out.ctypes.data_as(c_void_p),
            bphi_out.ctypes.data_as(c_void_p),
            bz_out.ctypes.data_as(c_void_p),
            p_out.ctypes.data_as(c_void_p),
            t_out.ctypes.data_as(c_void_p),
            error_string,
        )
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())
        if nz_use == 1:
            return {
                'R': r_out,
                'Z': z_out,
                'inside': inside_out[0, :],
                'BR': br_out[0, :],
                'Bphi': bphi_out[0, :],
                'BZ': bz_out[0, :],
                'p': p_out[0, :],
                'T': t_out[0, :],
            }
        return {
            'R': r_out,
            'Z': z_out,
            'inside': inside_out,
            'BR': br_out,
            'Bphi': bphi_out,
            'BZ': bz_out,
            'p': p_out,
            'T': t_out,
        }

    def _get_field_interp(self, field_id, dim):
        '''! Create a registered field interpolator for a given Fortran `field_id`'''
        int_ptr = c_void_p()
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_get_field_interp(self._sm_ptr, int(field_id), ctypes.byref(int_ptr), error_string)
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())
        interp = StellaMaker_field_interpolator(self, int_ptr, field_id, dim)
        self._interps.append(weakref.ref(interp))
        return interp

    def get_binterp(self):
        '''! Create a 3D FE interpolator for magnetic field `B` [T]

        @result @ref StellaMaker_field_interpolator instance
        '''
        return self._get_field_interp(1, 3)

    def get_jinterp(self):
        '''! Create a 3D FE interpolator for current density `J = curl(B) / mu0` [A/m^2]

        @result @ref StellaMaker_field_interpolator instance
        '''
        return self._get_field_interp(2, 3)

    def get_pinterp(self):
        '''! Create a 3D FE interpolator for scalar plasma pressure `p` [Pa]

        @result @ref StellaMaker_field_interpolator instance
        '''
        return self._get_field_interp(3, 1)

    def get_Tinterp(self):
        '''! Create a 3D FE interpolator for scalar flux-surface marker `T`

        @result @ref StellaMaker_field_interpolator instance
        '''
        return self._get_field_interp(4, 1)

    def save_xdmf(self, basepath='.', legacy_hdf5=False):
        '''! Initialize XDMF output (if needed) and save `B`, `J`, `V`, `p`, `T`, `lam_bs` fields

        @param basepath Output directory for XDMF/HDF5 plot files (default: `'.'`)
        @param legacy_hdf5 Use legacy HDF5 format (required for VisIt)? (default: False)
        '''
        if (basepath is None) or (basepath == '.') or (basepath == ''):
            basepath_c = self._oft_env.path2c('')
            io_base = '.'
        else:
            path_str = os.fspath(basepath)
            if not path_str.endswith('/'):
                path_str += '/'
            io_base = path_str[:-1]
            basepath_c = self._oft_env.path2c(path_str)
        if (not self._io_ready) or (io_base != self._io_basepath):
            error_string = self._oft_env.get_c_errorbuff()
            stellamaker_setup_io(self._sm_ptr, basepath_c, c_bool(legacy_hdf5), error_string)
            if error_string.value != b'':
                raise RuntimeError(error_string.value.decode())
            self._io_basepath = io_base
            self._io_ready = True
        error_string = self._oft_env.get_c_errorbuff()
        stellamaker_save_xdmf(self._sm_ptr, error_string)
        if error_string.value != b'':
            raise RuntimeError(error_string.value.decode())

    def build_XDMF(self, repeat_static=False, pretty=False):
        '''! Build XDMF metadata files for saved StellaMaker 3D visualization output

        @param repeat_static Repeat static fields (0-th timestep) in all timesteps?
        @param pretty Use pretty printing (indentation) in XDMF files?
        @result Opened `XDMF_plot_file` object
        '''
        return build_XDMF(path=self._io_basepath, repeat_static=repeat_static, pretty=pretty)

    def plot_poincare(self, fig, ax, poinc=None, plane=0, color_by='p',
                      cmap='inferno', s=1.0, colorbar=True, **kwargs):
        '''! Plot a Poincare puncture cross-section on `(fig, ax)`

        @param fig Matplotlib Figure instance
        @param ax Matplotlib Axes instance
        @param poinc Optional output dictionary from `trace_poincare()` (computed if `None`)
        @param plane Zero-based Poincare plane index (`0`: `phi=0`, `1`: `pi/(2*nfp)`,
        `2`: `pi/nfp`, or `None` to plot all planes)
        @param color_by Key in `poinc` used for point coloring (`'p'`, `'T'`, `'line'`, or `None`)
        @param cmap Matplotlib colormap name (default: `'inferno'`)
        @param s Marker size in points^2 (default: 1.0)
        @param colorbar Add a colorbar when `color_by` is active? (default: True)
        @param kwargs Additional keyword arguments forwarded to `ax.scatter`
        @result Matplotlib `PathCollection` scatter artist
        '''
        if poinc is None:
            poinc = self.trace_poincare()
        if plane is not None:
            mask = (poinc['plane'] == int(plane))
        else:
            mask = numpy.ones((poinc['npts'],), dtype=bool)
        r_pts = poinc['R'][mask]
        z_pts = poinc['Z'][mask]
        scatter_kwargs = dict(kwargs)
        scatter_kwargs.setdefault('edgecolors', 'none')
        if color_by is not None:
            if color_by not in poinc:
                raise KeyError('color_by="{0}" not found in Poincare dictionary'.format(color_by))
            c_vals = poinc[color_by][mask]
            sc = ax.scatter(r_pts, z_pts, c=c_vals, cmap=cmap, s=s, **scatter_kwargs)
            if colorbar:
                cbar_labels = {
                    'p': 'p [Pa]',
                    'T': 'Marker T',
                    'line': 'Field line index',
                }
                cbar = fig.colorbar(sc, ax=ax)
                cbar.set_label(cbar_labels.get(color_by, str(color_by)))
        else:
            sc = ax.scatter(r_pts, z_pts, s=s, **scatter_kwargs)
        ax.set_xlabel('R [m]')
        ax.set_ylabel('Z [m]')
        ax.set_aspect('equal', adjustable='box')
        return sc

    def plot_profiles(self, fig, ax, profs=None, quantity='iota',
                      x_coord='s_psi_lcfs', show_lcfs=True, **kwargs):
        '''! Plot a 1D flux-surface equilibrium profile on `(fig, ax)`

        @param fig Matplotlib Figure instance
        @param ax Matplotlib Axes instance
        @param profs Optional output dictionary from `get_profiles()` (queried if `None`)
        @param quantity Profile key to plot (e.g. `'iota'`, `'p'`, `'lam_bs'`, `'ft'`, `'V'`)
        @param x_coord Radial coordinate key (`'s_psi_lcfs'`, `'s_psi'`, or `'s_grid'`)
        @param show_lcfs Draw a vertical dashed LCFS marker at `x = 1.0` when `x_coord == 's_psi_lcfs'`
        extends beyond `1.02`? (default: True)
        @param kwargs Additional keyword arguments forwarded to `ax.plot`
        @result List of Matplotlib `Line2D` artists
        '''
        if profs is None:
            profs = self.get_profiles()
        if quantity not in profs:
            raise KeyError('quantity="{0}" not found in profiles dictionary'.format(quantity))
        if x_coord in profs:
            x_vals = numpy.asarray(profs[x_coord], dtype=numpy.float64)
        elif x_coord == 's_psi_lcfs':
            if 'Phi_tor' in profs:
                phi_arr = numpy.abs(numpy.asarray(profs['Phi_tor'], dtype=numpy.float64))
                phi_lcfs_eff = float(numpy.max(phi_arr)) if phi_arr.size > 0 else 0.0
                if self._setup_done and self._sm_ptr:
                    stats = self.get_stats()
                    phi_t = abs(float(stats['Phi_t']))
                    s_stoch = float(stats['s_stoch'])
                    if (0.0 < s_stoch < 0.9999) and (phi_t > 1.0e-30):
                        phi_lcfs_eff = abs(s_stoch) * phi_t
                    elif abs(float(stats['Phi_lcfs'])) > 1.0e-30:
                        phi_lcfs_eff = abs(float(stats['Phi_lcfs']))
                    elif phi_t > 1.0e-30:
                        phi_lcfs_eff = phi_t
                x_vals = phi_arr / max(phi_lcfs_eff, 1.0e-30)
            elif 's_psi' in profs:
                x_vals = numpy.asarray(profs['s_psi'], dtype=numpy.float64)
            else:
                raise KeyError('x_coord="s_psi_lcfs" not found in profiles dictionary')
        else:
            raise KeyError('x_coord="{0}" not found in profiles dictionary'.format(x_coord))
        lines = list(ax.plot(x_vals, profs[quantity], **kwargs))
        if show_lcfs and (x_coord == 's_psi_lcfs') and (x_vals.size > 0) and (float(numpy.max(x_vals)) > 1.02):
            ax.axvline(1.0, color='0.35', linestyle='--', linewidth=1.2, label='LCFS')
        x_labels = {
            's_psi_lcfs': 'Normalized toroidal flux Phi / Phi_LCFS',
            's_psi': 'Normalized toroidal flux s_psi',
            's_grid': 'Normalized marker coordinate s_T',
        }
        y_labels = {
            'iota': 'Rotational transform iota',
            'p': 'Pressure p [Pa]',
            'lam_bs': 'Bootstrap lambda [A/(T m^2)]',
            'V': 'Volume V [m^3]',
            'Phi_tor': 'Toroidal flux Phi_tor [Wb]',
            'eps': 'Inverse aspect ratio eps',
            'ft': 'Trapped fraction f_t',
            'jdotB_bs': '<J_bs . B> [T A/m^2]',
        }
        ax.set_xlabel(x_labels.get(x_coord, str(x_coord)))
        ax.set_ylabel(y_labels.get(quantity, str(quantity)))
        return lines

    def plot_midplane(self, fig, ax, chord=None, coord='rho_lcfs', R_ax=None, R_lcfs=None,
                      normalize=True, show_T=True, show_lcfs=True, **kwargs):
        '''! Plot midplane radial pressure (and optionally marker T) chord on `(fig, ax)`

        @param fig Matplotlib Figure instance
        @param ax Matplotlib Axes instance
        @param chord Optional 1D output dict from `eval_poloidal_grid(..., nz=1, z_chord=0.0)`
        @param coord Radial coordinate (`'rho_lcfs'` for LCFS-normalized outboard radius,
        or `'R'` for physical major radius [m]; default: `'rho_lcfs'`)
        @param R_ax Optional magnetic axis major radius [m] override for `'rho_lcfs'`
        @param R_lcfs Optional outboard LCFS major radius [m] override for `'rho_lcfs'`
        @param normalize Normalize `p` and `T` to unit peak value? (default: True)
        @param show_T Overlay normalized marker `T` profile? (default: True)
        @param show_lcfs Draw a vertical dashed LCFS marker at `rho_lcfs = 1.0` when the
        chord extends beyond `1.02`? (default: True)
        @param kwargs Additional keyword arguments forwarded to `ax.plot` for pressure
        @result List of Matplotlib `Line2D` artists
        '''
        if coord not in ('rho_lcfs', 'R'):
            raise ValueError('Invalid coord "{0}" (expected "rho_lcfs" or "R")'.format(coord))
        if chord is None:
            chord = self.eval_poloidal_grid(phi=0.0, nr=200, nz=1, z_chord=0.0)
        inside = numpy.asarray(chord['inside'])
        mask = (inside > 0) if numpy.any(inside > 0) else numpy.ones_like(chord['R'], dtype=bool)
        r_vals = numpy.asarray(chord['R'], dtype=numpy.float64)[mask]
        p_vals = numpy.asarray(chord['p'], dtype=numpy.float64)[mask]
        t_vals = numpy.asarray(chord['T'], dtype=numpy.float64)[mask]
        p_ref = float(numpy.max(numpy.abs(p_vals))) if p_vals.size > 0 else 0.0
        t_ref = float(numpy.max(numpy.abs(t_vals))) if t_vals.size > 0 else 0.0

        drew_lcfs = False
        if coord == 'rho_lcfs':
            stats = None
            if ((R_ax is None) or (R_lcfs is None)) and self._setup_done and self._sm_ptr:
                stats = self.get_stats()
            if R_ax is not None:
                r_ax_use = float(R_ax)
            elif (stats is not None) and (float(stats['R_ax0']) > 0.0):
                r_ax_use = float(stats['R_ax0'])
            elif t_vals.size > 0:
                r_ax_use = float(r_vals[int(numpy.argmax(t_vals))])
            else:
                r_ax_use = 0.0
            if R_lcfs is not None:
                r_lcfs_use = float(R_lcfs)
            elif (stats is not None) and (float(stats['R_lcfs0']) > r_ax_use):
                r_lcfs_use = float(stats['R_lcfs0'])
            elif r_vals.size > 0:
                r_lcfs_use = float(numpy.max(r_vals))
            else:
                r_lcfs_use = r_ax_use + 1.0
            ob = (r_vals >= r_ax_use)
            x_vals = (r_vals[ob] - r_ax_use) / max(r_lcfs_use - r_ax_use, 1.0e-12)
            p_plot = p_vals[ob].copy()
            t_plot = t_vals[ob].copy()
            x_label = 'Normalized outboard radius (R - R_ax) / (R_LCFS - R_ax)'
        else:
            x_vals = r_vals
            p_plot = p_vals.copy()
            t_plot = t_vals.copy()
            x_label = 'R [m]'

        if normalize and (p_ref > 0.0):
            p_plot = p_plot / p_ref
        p_kwargs = dict(kwargs)
        p_kwargs.setdefault('label', 'p / p_max' if normalize else 'p [Pa]')
        artists = list(ax.plot(x_vals, p_plot, **p_kwargs))
        if show_T:
            if normalize and (t_ref > 0.0):
                t_plot = t_plot / t_ref
            artists.extend(ax.plot(x_vals, t_plot, '--', label='T / T_max' if normalize else 'T'))
        if (coord == 'rho_lcfs') and show_lcfs and (x_vals.size > 0) and (float(numpy.max(x_vals)) > 1.02):
            ax.axvline(1.0, color='0.35', linestyle='--', linewidth=1.2, label='LCFS')
            drew_lcfs = True
        if show_T or drew_lcfs:
            ax.legend()
        ax.set_xlabel(x_label)
        ax.set_ylabel('Normalized profile' if normalize else 'Pressure p [Pa]')
        return artists
