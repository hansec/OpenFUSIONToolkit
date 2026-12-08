#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Plot the structure of the tearing mode from a MUG_cyl_tearing plot run
# (plot_run=T), using the probe signals in the z=0 plane (b_probes.hist,
# v_probes.hist and probe_pts.dat) and the plot files (oft_xdmf.*.h5).
#
# Top: radial profiles of the m=1 component of the perturbed radial velocity,
# axial velocity and radial magnetic field (compare to Fig. 4(a,b) of Sovinec et
# al., J. Comput. Phys. 195, 355 (2004)). Bottom: perturbed axial velocity in the
# z=0 plane (left) and on a ring just outside the resonant surface (right,
# compare to Fig. 4(c,d) of Sovinec et al.).
#
# Usage: python plot_mode.py [--eq_file tearing_eq.dat] [--save MUG_cyl_tearing_ex-Mode.png]
#------------------------------------------------------------------------------
import argparse
import glob
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from OpenFUSIONToolkit.io import XDMF_plot_file, histfile

parser = argparse.ArgumentParser(description="Plot mode structure of tearing mode in MUG_cyl_tearing")
parser.add_argument("--eq_file", type=str, default="tearing_eq.dat", help="Equilibrium file (from create_eq.py)")
parser.add_argument("--save", type=str, default=None, help="Save figure to file")
args = parser.parse_args()

# Resonant surface location from the header of the equilibrium file
with open(args.eq_file, 'r') as fid:
    header = fid.readline().split()
rs = float(header[4]) if len(header) > 4 else None

# Probe locations: polar grid (nr radii x nth angles) followed by a ring
with open('probe_pts.dat', 'r') as fid:
    npts, nr, nth, nring = [int(val) for val in fid.readline().split()]
pts = np.loadtxt('probe_pts.dat', skiprows=1)
theta_pts = np.arctan2(pts[:, 1], pts[:, 0])


def cyl_components(vec):
    '''Convert Cartesian vectors at the probe locations to (r, theta, z) components'''
    vr = vec[:, 0]*np.cos(theta_pts) + vec[:, 1]*np.sin(theta_pts)
    vt = -vec[:, 0]*np.sin(theta_pts) + vec[:, 1]*np.cos(theta_pts)
    return vr, vt, vec[:, 2]


Bprobe = np.asarray(histfile('b_probes.hist')['B'])[-1, :].reshape((-1, 3))
Vprobe = np.asarray(histfile('v_probes.hist')['V'])[-1, :].reshape((-1, 3))
Br, _, _ = cyl_components(Bprobe)
Vr, _, Vz = cyl_components(Vprobe)

# m=1 component on the polar grid (each component is shown with its own phase)
rad = np.sqrt(pts[:nr, 0]**2 + pts[:nr, 1]**2)
theta_grid = theta_pts[:nr*nth].reshape((nth, nr))


def m1_profile(vals):
    coef = 2.0*np.mean(vals[:nr*nth].reshape((nth, nr))*np.exp(-1j*theta_grid), axis=0)
    phase = np.angle(coef[np.argmax(np.abs(coef))])
    prof = np.real(coef*np.exp(-1j*phase))
    return prof/np.abs(prof).max()


fig = plt.figure(figsize=(12, 7.5), constrained_layout=True)
gs = fig.add_gridspec(2, 3)
for i, (vals, label) in enumerate(((Vr, r'$V_r$'), (Vz, r'$V_z$'), (Br, r'$B_r$'))):
    ax = fig.add_subplot(gs[0, i])
    ax.plot(rad, m1_profile(vals))
    if rs is not None:
        ax.axvline(rs, color='k', linestyle=':', linewidth=1)
    ax.axhline(0.0, color='k', linewidth=0.5)
    ax.set_xlim(0.0, rad.max())
    ax.set_xlabel('r [m]')
    ax.set_ylabel(r'{0} ($m = 1$) [norm.]'.format(label))
    ax.grid(True)

# Axial velocity in the z=0 plane from the plot files (all processes)
xy = []
Vvals = []
for filename in sorted(glob.glob('oft_xdmf.*.h5')):
    mesh = XDMF_plot_file(filename)['mug']['vmesh']
    mask = np.abs(mesh.r[:, 2]) < 1.E-8
    xy.append(mesh.r[mask, :2])
    Vvals.append(mesh.get_field('V', timestep=len(mesh.times)-1)[mask, :])
    plot_time = mesh.times[-1]
xy, inds = np.unique(np.round(np.vstack(xy), 10), axis=0, return_index=True)
Vz_plane = np.vstack(Vvals)[inds, 2]
Vz_plane /= np.abs(Vz_plane).max()
ax = fig.add_subplot(gs[1, 0])
tri = mtri.Triangulation(xy[:, 0], xy[:, 1])
clf = ax.tricontourf(tri, Vz_plane, levels=np.linspace(-1.0, 1.0, 41), cmap='RdBu_r')
fig.colorbar(clf, ax=ax, label=r'$\delta V_z$ [norm.]')
theta_ring = theta_pts[nr*nth:]
r_ring = np.sqrt(pts[-1, 0]**2 + pts[-1, 1]**2)
if rs is not None:
    ax.plot(rs*np.cos(theta_ring), rs*np.sin(theta_ring), 'k:', linewidth=1)
ax.plot(r_ring*np.cos(theta_ring), r_ring*np.sin(theta_ring), 'k--', linewidth=1)
ax.set_aspect('equal')
ax.set_xlabel('x [m]')
ax.set_ylabel('y [m]')
ax.set_title(r'$z = 0$, t = {0:.2f} ms'.format(plot_time*1.E3))

# Axial velocity on the ring just outside the resonant surface
ax = fig.add_subplot(gs[1, 1:3])
Vz_ring = Vz[nr*nth:]
Vz_ring /= np.abs(Vz_ring).max()
theta_ring = np.mod(theta_ring, 2.0*np.pi)
ax.plot(theta_ring/(2.0*np.pi), Vz_ring, 'o', markersize=3, label='MUG')
# m=1 component on the ring
coef = 2.0*np.mean(Vz_ring*np.exp(-1j*theta_ring))
theta_fit = np.linspace(0.0, 2.0*np.pi, 200)
ax.plot(theta_fit/(2.0*np.pi), np.real(coef*np.exp(1j*theta_fit)), 'k--', label=r'$m = 1$ component')
ax.legend(loc='upper left')
ax.axhline(0.0, color='k', linewidth=0.5)
ax.set_xlim(0.0, 1.0)
ax.set_xlabel(r'$\theta / 2 \pi$')
ax.set_ylabel(r'$V_z(r = {0:.2f}$ m$)$ [norm.]'.format(r_ring))
ax.grid(True)
if args.save is not None:
    fig.savefig(args.save, dpi=150)
else:
    plt.show()
