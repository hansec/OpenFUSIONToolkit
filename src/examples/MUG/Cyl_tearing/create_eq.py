#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Create the pressureless paramagnetic pinch equilibrium used by the MUG
# cylindrical tearing mode example (MUG_cyl_tearing) and print the growth rate
# predicted by the asymptotic (constant-psi) resistive tearing dispersion relation.
#
# The equilibrium follows Section 4.1 of Sovinec et al., J. Comput. Phys. 195,
# 355 (2004). The parallel current is driven by a uniform axial electric field
# in a plasma with uniform resistivity, J = sigma*(E.b)*b (Bickerton's
# paramagnetic pinch), so that mu0*J = lambda*B with
#   lambda(r) = lambda_0*B_0*B_z/|B|^2
# where B_0 = B_z(0). With uniform resistivity this is a steady state of the
# resistive MHD equations. The field is found by integrating
#   dB_z/dr = -lambda*B_theta,   d(r*B_theta)/dr = r*lambda*B_z
# from the axis to the conducting wall at r = a. The density and temperature
# are uniform, so the equilibrium has no pressure gradient.
#
# The tearing stability index Delta' for the (m,n) mode is computed by
# integrating Newcomb's equation (zero pressure) from the axis and from the wall
# to the resonant surface. The growth rate then follows from the dispersion
# relation of Coppi, Greene and Johnson (Nucl. Fusion 6, 101, 1966), Eq. (17)
# of Sovinec et al.
#
# The wall radius "a" and equivalent major radius "R0" must match the mesh. The
# provided mesh uses a=1 and R0=5/9 (L=10*pi/9), so only "lam0a", "B0", "n0",
# "T0" and "S" can be changed without also creating a new mesh. However,
# changing "lam0a" also moves the resonant surface, which should then be
# matched by the radial packing of the mesh.
#
# Output file format (MUG_cyl_tearing "eq_file"): the first line holds the
# number of points, followed by the predicted growth rate [1/s], the Alfven
# time [s], Delta'*a, the resonant surface radius [m] and the Lundquist number
# (used by plot_growth.py and plot_mode.py, ignored by MUG_cyl_tearing), and then
# one line per point with
#   r [m], B_theta [T], B_z [T], n [m^-3], T [eV]
#------------------------------------------------------------------------------
import argparse
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import gamma as gamma_func

mu0 = np.pi*4.E-7
proton_mass = 1.672621777E-27

parser = argparse.ArgumentParser(description="Create MUG cylindrical tearing mode equilibrium")
parser.add_argument("--lam0a", type=float, default=3.0, help="Normalized on-axis current density, mu0*J(0)*a/B(0)")
parser.add_argument("--m", type=int, default=1, help="Poloidal mode number")
parser.add_argument("--n", type=int, default=1, help="Axial mode number (k = -n/R0)")
parser.add_argument("--a", type=float, default=1.0, help="Wall radius [m] (must match mesh)")
parser.add_argument("--R0", type=float, default=5.0/9.0, help="Equivalent major radius, L/(2*pi) [m] (must match mesh)")
parser.add_argument("--B0", type=float, default=1.0, help="Axial magnetic field on axis [T]")
parser.add_argument("--n0", type=float, default=1.E20, help="Density [m^-3]")
parser.add_argument("--T0", type=float, default=10.0, help="Temperature [eV] (uniform, not evolved)")
parser.add_argument("--S", type=float, default=1.E5, help="Lundquist number, a*V_A(0)/eta")
parser.add_argument("--Pm", type=float, default=1.E-3, help="Magnetic Prandtl number, nu/eta")
parser.add_argument("--mu_ion", type=float, default=2.0, help="Ion mass [amu]")
parser.add_argument("--npts", type=int, default=1000, help="Number of radial points")
parser.add_argument("--out_file", type=str, default="tearing_eq.dat", help="Output file")
parser.add_argument("--plot", action="store_true", default=False, help="Plot profiles")
args = parser.parse_args()

#------------------------------------------------------------------------------
# Equilibrium
#------------------------------------------------------------------------------
lam0 = args.lam0a/args.a


def eq_rhs(r, y):
    Bz, Bt = y
    lam = lam0*args.B0*Bz/(Bz**2 + Bt**2)
    return [-lam*Bt, lam*Bz - Bt/r]


# Start slightly off axis using the leading order series (B_theta = lambda_0*B_0*r/2)
r_start = 1.E-6*args.a
r_end = 1.02*args.a  # Extend slightly past the wall for interpolation
eq_sol = solve_ivp(eq_rhs, [r_start, r_end], [args.B0, lam0*args.B0*r_start/2.0],
                   method='DOP853', rtol=1.E-12, atol=1.E-14*args.B0, dense_output=True)


def eq_fields(r):
    '''Return B_z, B_theta, dB_z/dr and dB_theta/dr at radius r (r > 0)'''
    Bz, Bt = eq_sol.sol(r)
    lam = lam0*args.B0*Bz/(Bz**2 + Bt**2)
    return Bz, Bt, -lam*Bt, lam*Bz - Bt/r


r = np.linspace(0.0, r_end, args.npts)
Bz = np.zeros(r.shape)
Btheta = np.zeros(r.shape)
Bz[0] = args.B0
Bz[1:], Btheta[1:] = eq_sol.sol(r[1:])
dens = args.n0*np.ones(r.shape)
temp = args.T0*np.ones(r.shape)

# Safety factor, q = r*B_z/(R0*B_theta)
q = np.zeros(r.shape)
q[1:] = r[1:]*Bz[1:]/(args.R0*Btheta[1:])
q[0] = 2.0/(lam0*args.R0)


def q_func(rad):
    Bz_tmp, Bt_tmp = eq_sol.sol(rad)
    return rad*Bz_tmp/(args.R0*Bt_tmp)


# Resonant surface, q(r_s) = m/n
q_res = args.m/args.n
rs = brentq(lambda rad: q_func(rad) - q_res, 1.E-3*args.a, args.a)
drs = 1.E-6*args.a
dqdr = (q_func(rs+drs) - q_func(rs-drs))/(2.0*drs)

#------------------------------------------------------------------------------
# Tearing stability index from Newcomb's equation (zero pressure)
#   d/dr(f*dxi/dr) - g*xi = 0
# with f = r*F^2/k0^2, k0^2 = k^2 + m^2/r^2, F = k*B_z + m*B_theta/r and
#   g = (k0^2*r^2 - 1)/(k0^2*r^2)*r*F^2 + 2*k^2/(r*k0^4)*(k^2*B_z^2 - m^2*B_theta^2/r^2)
# Delta' is the jump in the logarithmic derivative of b_r = F*xi across r_s.
#------------------------------------------------------------------------------
k = -args.n/args.R0


def newcomb_coeffs(rad):
    Bz_tmp, Bt_tmp, dBz, dBt = eq_fields(rad)
    k02 = k**2 + (args.m/rad)**2
    F = k*Bz_tmp + args.m*Bt_tmp/rad
    dF = k*dBz + args.m*(dBt/rad - Bt_tmp/rad**2)
    f = rad*F**2/k02
    g = (k02*rad**2 - 1.0)/(k02*rad**2)*rad*F**2 \
        + 2.0*k**2/(rad*k02**2)*(k**2*Bz_tmp**2 - (args.m*Bt_tmp/rad)**2)
    return f, g, F, dF


def newcomb_rhs(rad, y):
    # y = [xi, f*dxi/dr]
    f, g, _, _ = newcomb_coeffs(rad)
    return [y[1]/f, g*y[0]]


def br_logderiv(rad, y):
    # b_r = F*xi, db_r/dr = dF*xi + F*dxi/dr
    f, _, F, dF = newcomb_coeffs(rad)
    return (dF*y[0] + F*y[1]/f)/(F*y[0])


# Inner solution, regular at the axis (xi ~ r^(m-1))
r_in = 1.E-4*args.a
xi0 = r_in**(args.m-1)
f0, _, _, _ = newcomb_coeffs(r_in)
y_in = [xi0, f0*(args.m-1)*r_in**(args.m-2)]
# Outer solution, xi = 0 at the wall
y_out = [0.0, 1.0]
eps_vals = rs*np.logspace(-3.0, -5.0, 9)
sol_in = solve_ivp(newcomb_rhs, [r_in, rs-eps_vals[-1]], y_in, method='DOP853',
                   rtol=1.E-12, atol=1.E-30, dense_output=True)
sol_out = solve_ivp(newcomb_rhs, [args.a, rs+eps_vals[-1]], y_out, method='DOP853',
                    rtol=1.E-12, atol=1.E-30, dense_output=True)
dp_eps = np.array([br_logderiv(rs+eps, sol_out.sol(rs+eps)) - br_logderiv(rs-eps, sol_in.sol(rs-eps))
                   for eps in eps_vals])
# Remove remaining O(eps*ln(eps)) and O(eps) terms with a least-squares fit
fit_mat = np.vstack([np.ones(eps_vals.shape), eps_vals*np.log(eps_vals), eps_vals]).T
Deltap = np.linalg.lstsq(fit_mat, dp_eps, rcond=None)[0][0]

#------------------------------------------------------------------------------
# Growth rate from the constant-psi dispersion relation (Eq. 17 of Sovinec et al.)
#------------------------------------------------------------------------------
rho0 = args.n0*args.mu_ion*proton_mass
V_A = args.B0/np.sqrt(mu0*rho0)
tau_A = args.a/V_A
eta = args.a*V_A/args.S
nu = args.Pm*eta
Bz_s, _ = eq_sol.sol(rs)
gam_ref = np.power(2.0*gamma_func(1.25)/(np.pi*gamma_func(0.75))*Deltap, 0.8) \
    * np.power((args.m*dqdr/(args.R0*q_res**2))**2, 0.2) \
    * np.power(Bz_s/np.sqrt(mu0*rho0), 0.4)*np.power(eta, 0.6)

print("Equilibrium parameters")
print("  a/R0       = {0:.4f}".format(args.a/args.R0))
print("  q(0), q(a) = {0:.4f}, {1:.4f}".format(q[0], q_func(args.a)))
print("  I_p        = {0:.4E} [A]".format(2.0*np.pi*args.a*eq_sol.sol(args.a)[1]/mu0))
print("  V_A        = {0:.4E} [m/s]".format(V_A))
print("  tau_A      = {0:.4E} [s]".format(tau_A))
print("Tearing mode (m={0}, n={1})".format(args.m, args.n))
print("  r_s/a      = {0:.4f}".format(rs/args.a))
print("  Delta'*a   = {0:.4f}".format(Deltap*args.a))
print("Resistive parameters (S = {0:.3E}, Pm = {1:.3E})".format(args.S, args.Pm))
print("  eta        = {0:.4E} [m^2/s]".format(eta))
print("  nu_visc    = {0:.4E} [m^2/s]".format(nu))
print("  gamma*tau_A = {0:.4E}".format(gam_ref*tau_A))
print("  gamma       = {0:.4E} [1/s]".format(gam_ref))

with open(args.out_file, 'w+') as fid:
    fid.write('{0} {1:.6E} {2:.6E} {3:.6E} {4:.6E} {5:.6E}\n'.format(args.npts, gam_ref, tau_A,
                                                                     Deltap*args.a, rs, args.S))
    for i in range(args.npts):
        fid.write('{0:.12E} {1:.12E} {2:.12E} {3:.12E} {4:.12E}\n'.format(r[i], Btheta[i], Bz[i], dens[i], temp[i]))

if args.plot:
    import matplotlib.pyplot as plt
    lam = lam0*args.B0*Bz/(Bz**2 + Btheta**2)
    fig, ax = plt.subplots(3, 1, sharex=True)
    ax[0].plot(r, Bz, label=r'$B_z$')
    ax[0].plot(r, Btheta, label=r'$B_{\theta}$')
    ax[0].set_ylabel('B [T]')
    ax[0].legend()
    ax[1].plot(r, q)
    ax[1].axhline(q_res, color='k', linestyle='--')
    ax[1].set_ylabel('q')
    ax[2].plot(r, lam*args.a)
    ax[2].set_ylabel(r'$\mu_0 a J_{\parallel} / B$')
    ax[2].set_xlabel('r [m]')
    for ax_tmp in ax:
        ax_tmp.axvline(rs, color='k', linestyle=':')
    ax[2].set_xlim(0.0, args.a)
    plt.show()
