#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# MUG tests: anisotropic pressure (CGL/double-adiabatic + collisional isotropization) in 3-D xMHD
# on a triply periodic box. Exercises parallel and perpendicular CGL sound waves, perpendicular fast
# magnetosonic waves, anisotropy-modified shear Alfven waves, the firehose instability, and
# collisional isotropization (constant and Braginskii/Kogan rates), in both nonlinear and linear runs.
import os
import h5py
import numpy as np
import pytest
from mug_testing import run_OFT
test_dir = os.path.abspath(os.path.dirname(__file__))

# Physical constants (matching mhd_utils.F90)
mu0 = 4.e-7 * np.pi
proton_mass = 1.672621777e-27
elec_charge = 1.602176565e-19
mu_ion = 2.0
te_factor = 1.0
m_ion = mu_ion * proton_mass
cp = (1.0 + te_factor) * elec_charge / m_ion
lam = 2.0
k_wave = 2.0 * np.pi / lam
n0_default = 1.e19
t0_default = 10.0
delta_default = 1.e-4

# Input file template for test_MUG_aniso
oft_in_template = """
&runtime_options
 ppn=1
 debug=0
 test_run=T
 use_petsc=F
/

&mesh_options
 meshname='cube'
 cad_type=92
 nlevels=1
 nbase=1
 grid_order=1
/

&cube_options
 mesh_type={mesh_type}
 ni=1,1,4
 rscale=1.,1.,2.
 shift=-0.5,-0.5,-1.
 ref_per=T,T,T
/

&test_aniso_options
 order=2
 minlev=2
 mode='{mode}'
 linear={linear}
 do_plot={do_plot}
 delta={delta:.8e}
 n0={n0:.8e}
 t0={t0:.8e}
 ta0={ta0:.8e}
 b0={b0:.8e}
 te_factor={te_factor:.8e}
 mu_ion={mu_ion:.8e}
/

&xmhd_options
 xmhd_aniso=T
 xmhd_aniso_coll={aniso_coll}
 xmhd_jcb={jcb}
 xmhd_advec=F
 xmhd_adv_den={adv_den}
 xmhd_adv_temp=T
 xmhd_hall=F
 xmhd_ohmic=F
 xmhd_visc_heat=F
 xmhd_upwind=F
 xmhd_diss_centered=T
 xmhd_lin_euler_start=T
 bbc='bc'
 vbc='all'
 dt={dt:.12e}
 eta=1.e-6
 nu_visc=0.
 d_dens=0.
 kappa_par=0.,0.
 kappa_perp=0.,0.
 nu_iso={nu_iso:.12e}
 te_factor={te_factor:.8e}
 mu_ion={mu_ion:.8e}
 nsteps={nsteps}
 rst_freq={rst_freq}
 lin_tol=1.E-13
 nl_tol=1.E-6
 nclean=5000
 rst_ind=0
 maxextrap=2
 ittarget=100
/

&xmhd_plot_options
 t0=0.
 dt=-1.
 rst_start=0
 rst_end={nsteps}
/
"""

LINEAR_PARAMS = (
    False,
    pytest.param(True, marks=pytest.mark.linear),
)


def braginskii_iso_rate(n, T, mu=mu_ion):
    '''Braginskii/Kogan ion isotropization rate nu_iso = 6 / (5 tau_i) matching mhd_utils::ion_iso_rate.'''
    log_lam = 24.0 - np.log(np.sqrt(n / 1.e6) / T)
    tau_i = 2.09e13 * (T ** 1.5) * np.sqrt(mu) / (n * log_lam)
    return 1.2 / tau_i


def run_aniso_case(mode, dt, nsteps, linear=False, t0=t0_default, ta0=0.0, b0=0.1,
                   n0=n0_default, jcb=True, adv_den=True, nu_iso=0.0,
                   aniso_coll=False, do_plot=False, delta=delta_default, mesh_type=1):
    '''Write `oft.in` and execute `./test_MUG_aniso` with the single-level direct-LU XML solver.'''
    os.chdir(test_dir)
    rst_freq = nsteps if do_plot else nsteps + 10
    with open('oft.in', 'w+') as fid:
        fid.write(oft_in_template.format(
            mesh_type=mesh_type,
            mode=mode,
            linear='T' if linear else 'F',
            do_plot='T' if do_plot else 'F',
            delta=delta,
            n0=n0,
            t0=t0,
            ta0=ta0,
            b0=b0,
            te_factor=te_factor,
            mu_ion=mu_ion,
            aniso_coll='T' if aniso_coll else 'F',
            jcb='T' if jcb else 'F',
            adv_den='T' if adv_den else 'F',
            dt=dt,
            nu_iso=nu_iso,
            nsteps=nsteps,
            rst_freq=rst_freq,
        ))
    return run_OFT("./test_MUG_aniso oft.in oft_in_xmhd.xml", 1, 600)


def validate_aniso_plot(linear=False, steps_exp=2):
    '''Check that `oft_xdmf.0001.h5` contains the expected time steps and `Ta` (plus `Ta0` for linear runs).'''
    step_count = 0
    ta_found = False
    ta0_found = False
    with h5py.File('oft_xdmf.0001.h5', 'r') as h5_file:
        assert 'mug' in h5_file, '"mug" plot group missing from oft_xdmf.0001.h5'
        for _, mesh_obj in h5_file['mug'].items():
            if mesh_obj['TYPE'][()] > 30:
                for i in range(9999):
                    timestep = mesh_obj.get('{0:04d}'.format(i), None)
                    if timestep is None:
                        break
                    step_count += 1
                    if 'Ta' in timestep:
                        ta_found = True
                    if 'Ta0' in timestep:
                        ta0_found = True
    assert step_count == steps_exp, "Expected {0} plot steps, got {1}".format(steps_exp, step_count)
    assert ta_found, "Anisotropic temperature field 'Ta' missing from XDMF output"
    if linear:
        assert ta0_found, "Equilibrium anisotropy field 'Ta0' missing from linear XDMF output"


@pytest.mark.parametrize("linear", LINEAR_PARAMS)
def test_cgl_par_sound_iso_bg(linear):
    '''Parallel CGL sound wave on an isotropic background (Ta0 = 0), advanced one full period at
    c_{s,par} = sqrt(3 c_p T_0). Verifies the 1-D parallel polytropic index gamma_par = 3 and dynamic
    generation of temperature anisotropy dTa / dT = -3 (Guo, Tang, and McDevitt, Phys. Plasmas 21,
    102512 (2014)).'''
    t0 = t0_default
    ta0 = 0.0
    c_par = np.sqrt(3.0 * cp * t0)
    nsteps = 100
    dt = (lam / c_par) / nsteps
    assert run_aniso_case('par_sound', dt, nsteps, linear=linear, t0=t0, ta0=ta0, jcb=False)
    errs = np.loadtxt('aniso.results')
    # Quadratic tets on 4 cells/wavelength have ~2% spatial dispersion error over 1 period
    assert errs.shape == (4,)
    assert np.all(np.isfinite(errs))
    assert np.all(errs < 5.e-2), "Parallel CGL sound (iso bg) errors too high: {0}".format(errs)


@pytest.mark.parametrize("linear", LINEAR_PARAMS)
def test_cgl_par_sound_aniso_bg(linear):
    '''Parallel CGL sound wave on an anisotropic background (Ta0 = +0.5 T0), advanced one full period
    at c_{s,par} = sqrt(3 c_p T_{par,0}). Also runs xmhd_plot and verifies `Ta` (and `Ta0` in linear
    mode) are written to `oft_xdmf.0001.h5`.'''
    t0 = t0_default
    ta0 = 0.5 * t0
    t_par0 = t0 - (2.0 / 3.0) * ta0
    c_par = np.sqrt(3.0 * cp * t_par0)
    nsteps = 100
    dt = (lam / c_par) / nsteps
    # Hexahedra avoid coarse tilted-tet transverse coupling when T_perp0 != T_par0
    assert run_aniso_case('par_sound', dt, nsteps, linear=linear, t0=t0, ta0=ta0,
                          jcb=False, do_plot=True, mesh_type=2)
    errs = np.loadtxt('aniso.results')
    assert errs.shape == (4,)
    assert np.all(np.isfinite(errs))
    assert np.all(errs < 5.e-2), "Parallel CGL sound (aniso bg) errors too high: {0}".format(errs)
    validate_aniso_plot(linear=linear, steps_exp=3)


@pytest.mark.parametrize("linear", LINEAR_PARAMS)
def test_cgl_perp_sound(linear):
    '''Perpendicular CGL sound wave (k perp B0, magnetic field held fixed) on an anisotropic background
    (Ta0 = +0.5 T0), advanced one full period at c_perp = sqrt(2 c_p T_{perp,0}). Verifies gamma_perp = 2
    and dTa / dT = +3/2.'''
    t0 = t0_default
    ta0 = 0.5 * t0
    t_perp0 = t0 + (1.0 / 3.0) * ta0
    c_perp = np.sqrt(2.0 * cp * t_perp0)
    nsteps = 100
    dt = (lam / c_perp) / nsteps
    assert run_aniso_case('perp_sound', dt, nsteps, linear=linear, t0=t0, ta0=ta0, jcb=False)
    errs = np.loadtxt('aniso.results')
    assert errs.shape == (4,)
    assert np.all(np.isfinite(errs))
    assert np.all(errs < 5.e-2), "Perpendicular CGL sound errors too high: {0}".format(errs)


@pytest.mark.parametrize("linear", LINEAR_PARAMS)
def test_cgl_perp_fast(linear):
    '''Perpendicular CGL fast magnetosonic wave (k perp B0, magnetic field advanced) at beta ~ 1 with
    Ta0 = +0.5 T0, advanced one full period at c_f = sqrt(v_A^2 + 2 c_p T_{perp,0}). Verifies coupled
    magnetic compression and perpendicular CGL pressure response.'''
    t0 = t0_default
    ta0 = 0.5 * t0
    # Choose B0 = 0.01 T so v_A^2 ~ 2 c_p T_perp0 (beta_perp ~ 0.94)
    b0 = 0.01
    t_perp0 = t0 + (1.0 / 3.0) * ta0
    va2 = (b0 ** 2) / (mu0 * m_ion * n0_default)
    c_fast = np.sqrt(va2 + 2.0 * cp * t_perp0)
    nsteps = 120
    dt = (lam / c_fast) / nsteps
    assert run_aniso_case('perp_fast', dt, nsteps, linear=linear, t0=t0, ta0=ta0, b0=b0, jcb=True)
    errs = np.loadtxt('aniso.results')
    assert errs.shape == (5,)
    assert np.all(np.isfinite(errs))
    # H(curl) order-2 on 4 tets/wavelength has ~4-5% spatial error for B, ~2% for Lagrange fields
    assert np.all(errs[:4] < 5.e-2), "Perpendicular CGL fast (n,T,Ta,V) errors too high: {0}".format(errs)
    assert errs[4] < 8.e-2, "Perpendicular CGL fast B error too high: {0}".format(errs[4])


@pytest.mark.parametrize("linear", LINEAR_PARAMS)
def test_cgl_alfven_pos(linear):
    '''CGL shear Alfven wave with positive pressure anisotropy (P_perp > P_par, Ta0 = +T0), advanced
    one half period at v_{A,eff} = sqrt(v_A^2 + c_p Ta0) > v_A. Verifies the anisotropy speed-up of
    parallel shear Alfven waves.'''
    t0 = t0_default
    ta0 = t0
    b0 = 0.01
    va2 = (b0 ** 2) / (mu0 * m_ion * n0_default)
    va_eff = np.sqrt(va2 + cp * ta0)
    nsteps = 100
    dt = (0.5 * lam / va_eff) / nsteps
    assert run_aniso_case('alfven', dt, nsteps, linear=linear, t0=t0, ta0=ta0, b0=b0, jcb=True)
    errs = np.loadtxt('aniso.results')
    assert errs.shape == (2,)
    assert np.all(np.isfinite(errs))
    assert errs[0] < 8.e-2, "CGL Alfven (Ta0 > 0) B error too high: {0}".format(errs[0])
    assert errs[1] < 5.e-2, "CGL Alfven (Ta0 > 0) V error too high: {0}".format(errs[1])


@pytest.mark.parametrize("linear", LINEAR_PARAMS)
def test_cgl_alfven_neg(linear):
    '''CGL shear Alfven wave with negative pressure anisotropy (P_par > P_perp, Ta0 = -T0) below the
    firehose threshold, advanced one half period at v_{A,eff} = sqrt(v_A^2 + c_p Ta0) < v_A. Verifies
    the anisotropy slow-down of parallel shear Alfven waves.'''
    t0 = t0_default
    ta0 = -t0
    b0 = 0.01
    va2 = (b0 ** 2) / (mu0 * m_ion * n0_default)
    va_eff = np.sqrt(va2 + cp * ta0)
    nsteps = 100
    dt = (0.5 * lam / va_eff) / nsteps
    assert run_aniso_case('alfven', dt, nsteps, linear=linear, t0=t0, ta0=ta0, b0=b0, jcb=True)
    errs = np.loadtxt('aniso.results')
    assert errs.shape == (2,)
    assert np.all(np.isfinite(errs))
    assert errs[0] < 8.e-2, "CGL Alfven (Ta0 < 0) B error too high: {0}".format(errs[0])
    assert errs[1] < 5.e-2, "CGL Alfven (Ta0 < 0) V error too high: {0}".format(errs[1])


@pytest.mark.parametrize("linear", LINEAR_PARAMS)
def test_cgl_firehose(linear):
    '''Parallel firehose instability (beta_par - beta_perp > 2) initialized in the pure growing
    eigenmode and advanced one e-folding time t = 1 / gamma_FH. Compares Fourier mode projections of
    dB_x and dV_x against the exact growth factor exp(1) and eigenmode phase.'''
    t0 = t0_default
    ta0 = -1.5 * t0
    b0 = 0.005
    va2 = (b0 ** 2) / (mu0 * m_ion * n0_default)
    gamma_fh = k_wave * np.sqrt(-va2 - cp * ta0)
    nsteps = 100
    dt = (1.0 / gamma_fh) / nsteps
    assert run_aniso_case('firehose', dt, nsteps, linear=linear, t0=t0, ta0=ta0, b0=b0, jcb=True)
    proj = np.loadtxt('aniso.results')
    assert proj.shape == (2, 2)
    assert np.all(np.isfinite(proj))
    exp_growth = np.exp(1.0)
    b_sin, b_cos = proj[0, :]
    v_sin, v_cos = proj[1, :]
    # Pure growing eigenmode: dB_x/(delta B0) = +e^(gamma t) sin(kz), dV_x/(delta gamma/k) = -e^(gamma t) cos(kz)
    tol = 2.e-2
    assert abs(b_sin - exp_growth) / exp_growth < tol, \
        "Firehose dB_x sin growth mismatch: expected {0:.6f}, got {1:.6f}".format(exp_growth, b_sin)
    assert abs(b_cos) / exp_growth < tol, "Spurious firehose dB_x cos component: {0:.6f}".format(b_cos)
    assert abs(v_cos + exp_growth) / exp_growth < tol, \
        "Firehose dV_x cos growth mismatch: expected {0:.6f}, got {1:.6f}".format(-exp_growth, v_cos)
    assert abs(v_sin) / exp_growth < tol, "Spurious firehose dV_x sin component: {0:.6f}".format(v_sin)


@pytest.mark.parametrize("linear,coll", (
    (False, False),
    pytest.param(True, False, marks=pytest.mark.linear),
    (False, True),
))
def test_aniso_iso_relax(linear, coll):
    '''Spatially uniform collisional isotropization of Ta at constant T, using either a fixed rate
    `nu_iso` (nonlinear and linear) or the Braginskii/Kogan ion collision rate `xmhd_aniso_coll=T`
    (nonlinear). Checks that Ta / Ta0 matches exp(-nu_iso * t) and isotropic T remains conserved.'''
    t0 = t0_default
    ta0 = 0.5 * t0
    if coll:
        nu_eff = braginskii_iso_rate(n0_default, t0, mu_ion)
        nu_const = 0.0
    else:
        nu_eff = 1.e4
        nu_const = nu_eff
    nsteps = 50
    dt = (1.0 / nu_eff) / nsteps
    assert run_aniso_case('iso_relax', dt, nsteps, linear=linear, t0=t0, ta0=ta0,
                          jcb=False, adv_den=False, nu_iso=nu_const, aniso_coll=coll)
    res = np.loadtxt('aniso.results')
    assert res.shape == (2,)
    assert np.all(np.isfinite(res))
    ta_ratio, t_ratio = res
    exp_ratio = np.exp(-1.0)
    assert abs(ta_ratio - exp_ratio) < 1.e-3, \
        "Isotropization decay mismatch: expected {0:.6f}, got {1:.6f}".format(exp_ratio, ta_ratio)
    assert abs(t_ratio - 1.0) < 1.e-8, \
        "Isotropic temperature not conserved during isotropization: T/T0 = {0:.12f}".format(t_ratio)
