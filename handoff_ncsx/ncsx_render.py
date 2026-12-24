# Plots for the NCSX heating example: python ncsx_render.py <run dir> <output dir>
# Needs the run's plot files (plot_run=T), xmhd.hist, pyvista and matplotlib.
import sys
import os
import numpy as np
OFT_PYTHON = '/path/to/install_release/python'  # edit: OFT install python folder
N0 = 5.e19  # initial density [m^-3]
P_DENS = 3.35720e5  # heating power density [W/m^3] (1 MW in the full device)
sys.path.insert(0, OFT_PYTHON)
from OpenFUSIONToolkit.io import build_XDMF, histfile
import pyvista as pv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

run = sys.argv[1]
out = sys.argv[2]
os.makedirs(out, exist_ok=True)
os.chdir(run)
pv.OFF_SCREEN = True

pd = build_XDMF()
m = pd['mug']['vmesh']
nt = len(m.times)
grid = m.get_pyvista_grid()
r = np.array(m.r)
phi_n = np.arctan2(r[:, 2], r[:, 1])


def load(ts):
    g = grid.copy()
    for k in m.time_field_names:
        g.point_data[k] = np.array(m.get_field(k, timestep=ts))
    g.point_data['|B|'] = np.linalg.norm(g.point_data['B'], axis=1)
    g.point_data['|V|'] = np.linalg.norm(g.point_data['V'], axis=1)
    g.point_data['|J|'] = np.linalg.norm(g.point_data['J'], axis=1) / (4.e-7 * np.pi) / 1.e3  # plot field is curl(B) = mu0*J
    g.point_data['dn'] = (g.point_data['N'] / N0 - 1.) * 100.
    return g


# ---- Summary of every time slice
print('time [ms]  Tmin  Tmax  Tavg(nodes)  |V|max  n range [%]  |J|max')
for ts in range(0, nt, 5):
    T = np.array(m.get_field('T', timestep=ts))
    V = np.linalg.norm(np.array(m.get_field('V', timestep=ts)), axis=1)
    N = np.array(m.get_field('N', timestep=ts))
    J = np.linalg.norm(np.array(m.get_field('J', timestep=ts)), axis=1)
    print('%6.2f %6.2f %7.2f %7.2f %8.3f  %+.2f/%+.2f  %.3e' % (m.times[ts] * 1e3, T.min(), T.max(), T.mean(), V.max(),
          (N.min() / N0 - 1) * 100, (N.max() / N0 - 1) * 100, J.max()))

g = load(nt - 1)
tlab = 't = %.1f ms' % (m.times[nt - 1] * 1e3)


# ---- Poloidal cross-sections (device coordinates: R, Z), final time
def cut(g, phi):
    s = g.slice(normal=(0., -np.sin(phi), np.cos(phi)), origin=(0., 0., 0.))
    s = s.extract_surface(algorithm='dataset_surface').triangulate()
    p = s.points
    R = p[:, 1] * np.cos(phi) + p[:, 2] * np.sin(phi)
    Z = p[:, 0]
    tri = s.faces.reshape(-1, 4)[:, 1:]
    # keep the half-plane at this toroidal angle (the plane also cuts the far side of the torus)
    tri = tri[np.all(R[tri] > 0.5, axis=1)]
    edge = np.max([np.hypot(R[tri[:, i]] - R[tri[:, i - 1]], Z[tri[:, i]] - Z[tri[:, i - 1]]) for i in range(3)], axis=0)
    print('phi %.0f: %d triangles, longest edge %.3f m, dropped %d' % (np.degrees(phi), len(tri), edge.max(), np.sum(edge > 0.1)))
    area = 0.5 * np.abs((R[tri[:, 1]] - R[tri[:, 0]]) * (Z[tri[:, 2]] - Z[tri[:, 0]])
                        - (R[tri[:, 2]] - R[tri[:, 0]]) * (Z[tri[:, 1]] - Z[tri[:, 0]]))
    print('   degenerate triangles (area < 1e-9 m^2): %d' % np.sum(area < 1.e-9))
    tri = tri[(edge < 0.1) & (area > 1.e-9)]
    return s, R, Z, tri, phi


angles = [0., np.pi / 6., np.pi / 3. - 1e-6]
cols = [('T', 'T [eV]', 'inferno'), ('|V|', '|V| [m/s]', 'viridis'), ('dn', 'n/n0 - 1 [%]', 'RdBu_r'), ('|J|', '|J| [kA/m^2]', 'magma')]
fig, ax = plt.subplots(len(angles), len(cols), figsize=(4.2 * len(cols), 3.6 * len(angles)), constrained_layout=True)
for i, phi in enumerate(angles):
    s, R, Z, tri, _ = cut(g, phi)
    tr = mtri.Triangulation(R, Z, tri)
    used = np.unique(tri)
    for j, (k, lab, cm) in enumerate(cols):
        v = s.point_data[k]
        kw = {}
        if k == 'dn':
            vm = np.abs(v[used]).max()
            kw = dict(vmin=-vm, vmax=vm)
        pc = ax[i, j].tripcolor(tr, v, shading='gouraud', cmap=cm, **kw)
        plt.colorbar(pc, ax=ax[i, j], shrink=0.85)
        if k == 'T':
            ax[i, j].tricontour(tr, v, levels=8, colors='w', linewidths=0.5)
        if k == '|V|':
            V = s.point_data['V']
            vR = V[:, 1] * np.cos(phi) + V[:, 2] * np.sin(phi)
            vZ = V[:, 0]
            sel = used[::max(1, len(used) // 250)]
            ax[i, j].quiver(R[sel], Z[sel], vR[sel], vZ[sel], color='w', scale_units='xy', angles='xy',
                            scale=np.abs(V[used]).max() / 0.08, width=0.004)
        ax[i, j].set_aspect('equal')
        ax[i, j].set_title('%s, phi = %d deg' % (lab, round(np.degrees(phi))))
        ax[i, j].set_xlabel('R [m]')
        ax[i, j].set_ylabel('Z [m]')
fig.suptitle('NCSX, 1 MW heating, ' + tlab + ' (arrows: poloidal flow)')
fig.savefig(os.path.join(out, 'ncsx_1MW_sections.png'), dpi=90)
plt.close(fig)

# ---- 3D view of the full device: three copies of the field period, device coordinates
def to_device(mesh):
    mesh = mesh.copy()
    mesh.points = mesh.points[:, [1, 2, 0]]
    return mesh


pl = pv.Plotter(window_size=(1500, 1100))
surf = g.extract_surface(algorithm='dataset_surface')
clim = (10., float(g.point_data['T'].max()))
for k in range(3):
    rot = 120. * k
    sd = to_device(surf).rotate_z(rot, inplace=False)
    pl.add_mesh(sd, color='lightgray', opacity=0.08, show_scalar_bar=False)
    for phi in np.radians([-45., -15., 15., 45.]):
        s = g.slice(normal=(0., -np.sin(phi), np.cos(phi)), origin=(0., 0., 0.))
        p = s.points
        s = s.extract_points((p[:, 1] * np.cos(phi) + p[:, 2] * np.sin(phi)) > 0., adjacent_cells=False)
        sd = to_device(s).rotate_z(rot, inplace=False)
        pl.add_mesh(sd, scalars='T', cmap='inferno', clim=clim, show_scalar_bar=False, lighting=False)
pl.add_scalar_bar('T [eV]', vertical=True)
pl.add_text('NCSX, 1 MW heating, ' + tlab, font_size=14)
pl.camera_position = [(3.2, -3.6, 3.4), (0., 0., 0.), (0., 0., 1.)]
pl.screenshot(os.path.join(out, 'ncsx_1MW_3d_T.png'))
pl.close()

# ---- Time histories
h = histfile('xmhd.hist')
t = h['time']
T = h['ti'] / h['ti'][0] * 10.
ex = 2. / 3. * P_DENS / (2. * N0 * 1.602176634e-19)
frac = np.gradient(T, t) / ex
tm = np.array(m.times)
Tmax = [np.array(m.get_field('T', timestep=i)).max() for i in range(nt)]
Vmax = [np.linalg.norm(np.array(m.get_field('V', timestep=i)), axis=1).max() for i in range(nt)]
fig, ax = plt.subplots(1, 3, figsize=(15, 4), constrained_layout=True)
ax[0].plot(t * 1e3, T, label='volume average')
ax[0].plot(tm * 1e3, Tmax, 'o-', ms=3, label='maximum')
ax[0].set_ylabel('T [eV]')
ax[0].legend()
ax[1].plot(t * 1e3, frac)
ax[1].set_ylabel('d<T>/dt / (heating rate with no losses)')
ax[2].semilogy(t * 1e3, h['ven'], label='kinetic energy (hist units)')
ax[2].semilogy(tm * 1e3, Vmax, 'o-', ms=3, label='max |V| [m/s]')
ax[2].legend()
for a in ax:
    a.set_xlabel('t [ms]')
    a.grid(alpha=0.3)
fig.savefig(os.path.join(out, 'ncsx_1MW_history.png'), dpi=90)
print('done')
