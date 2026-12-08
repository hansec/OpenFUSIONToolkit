import sys
import h5py
import numpy as np
import matplotlib.pyplot as plt
f = h5py.File(sys.argv[1], 'r')
R = f['mesh/R'][()]
LC = f['mesh/LC'][()] - 1
LE = f['mesh/ho_info/LE'][()] - 1
Rho = f['mesh/ho_info/R'][()]
z0 = np.abs(R[:, 2]) < 1.E-8
emask = z0[LE[:, 0]] & z0[LE[:, 1]]
t = np.linspace(0.0, 1.0, 9)[:, None]
segs = []
for i in np.where(emask)[0]:
    p0, p1, pm = R[LE[i, 0], :2], R[LE[i, 1], :2], Rho[i, :2]
    segs.append((1-t)*(1-2*t)*p0 + 4*t*(1-t)*pm + t*(2*t-1)*p1)
r = np.hypot(R[z0, 0], R[z0, 1])
rings = np.unique(np.round(r[r > 0.079], 6))
dr = np.diff(rings)
zs = np.unique(np.round(R[:, 2], 6))
print('z=0 nodes', z0.sum(), 'edges', len(segs), 'cells (half)', LC.shape[0], 'cells per layer', LC.shape[0]//(len(zs)-1))
print('rings', len(rings), 'r_min ring', rings[0], 'dr min/max', dr.min(), dr.max(), 'z levels', zs)
rs = 0.3859
fig, ax = plt.subplots(1, 3, figsize=(15, 5), constrained_layout=True, gridspec_kw={'width_ratios': [1, 1, 1.1]})
for a, lim in ((ax[0], 1.02), (ax[1], None)):
    for s in segs:
        a.plot(s[:, 0], s[:, 1], 'k-', linewidth=0.4)
    th = np.linspace(0, 2*np.pi, 400)
    a.plot(rs*np.cos(th), rs*np.sin(th), 'r--', linewidth=1, label=r'$r_s$')
    a.set_aspect('equal')
    a.set_xlabel('x [m]')
    a.set_ylabel('y [m]')
ax[0].set_title(r'$z = 0$ cross-section (48 azimuthal elements)')
ax[0].legend(loc='upper right')
ax[1].set_xlim(-0.05, 0.5)
ax[1].set_ylim(-0.05, 0.5)
ax[1].set_title('Zoom: core and resonant surface')
rc = 0.5*(rings[1:]+rings[:-1])
ax[2].plot(rc, dr, 'o-', markersize=4, label=r'$\Delta r$ (element)')
ax[2].plot(rc, dr/2, 's--', markersize=3, label=r'$\Delta r / p$ (node spacing, $p = 2$)')
ax[2].plot(rc, rc*2*np.pi/48, '-', label=r'$r \Delta\theta$ ($n_\theta = 48$)')
ax[2].axvline(rs, color='r', linestyle='--', linewidth=1)
ax[2].set_yscale('log')
ax[2].set_xlabel('r [m]')
ax[2].set_ylabel('spacing [m]')
ax[2].set_title('Radial and azimuthal element size')
ax[2].legend()
ax[2].grid(True, which='both', alpha=0.3)
fig.savefig(sys.argv[2], dpi=150)
