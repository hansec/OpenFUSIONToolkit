#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Plot the density on a y = const plane from one or more runs of the 3D Rayleigh-Taylor example (MUG_rt_3d) at a set
# of times, and report the density range and the maximum |v_y| over each run.
#
# Each run directory must contain the XDMF/HDF5 plot files written with `plot_run=T` (oft_xdmf.*.h5). The plane is
# the plot-mesh node plane nearest to `--y` (default 0). One row is drawn per run and one column per time; the
# nearest plotted time is used. Times are given either as one list for all runs, or as one comma-separated group
# per run (each group with the same number of times).
#
# Usage:
#   python plot_rt_3d.py --runs b0 b2 --labels "B_0 = 0" "B_0 = 2e-4 T" --times 6.E-4 7.E-4 --out rt_3d_density.png
import argparse
import glob
import os
import numpy as np
from OpenFUSIONToolkit.io import XDMF_plot_file


def plot_files(run_dir):
    '''Plot files of a run (one per MPI process)'''
    for sub_dir in ('', 'all'):
        files = sorted(glob.glob(os.path.join(run_dir, sub_dir, 'oft_xdmf.*.h5')))
        if len(files) > 0:
            return files
    return []


def load_run(run_dir):
    '''Load the volume plot meshes of a run (one per MPI process)'''
    files = plot_files(run_dir)
    if len(files) == 0:
        raise FileNotFoundError('No plot files in {0} (run with plot_run=T first)'.format(run_dir))
    meshes = []
    for filename in files:
        group = XDMF_plot_file(filename)['mug']
        meshes.append(group['mesh'] if 'mesh' in group.keys() else group[list(group.keys())[0]])
    return meshes


def field_at(meshes, name, istep):
    '''Return (r, values) for a field at plot step `istep`, merged over all processes'''
    r = np.vstack([mesh.r for mesh in meshes])
    vals = np.concatenate([mesh.get_field(name, timestep=istep) for mesh in meshes])
    return r, vals


def plane_slice(r, vals, y):
    '''Unique (x, z, value) points on the node plane nearest to y'''
    y_plane = r[np.argmin(np.abs(r[:, 1] - y)), 1]
    mask = np.abs(r[:, 1] - y_plane) < 1.E-8*max(1.0, np.ptp(r[:, 0]))
    xz = np.round(r[mask][:, [0, 2]], 10)
    xz, index = np.unique(xz, axis=0, return_index=True)
    return xz[:, 0], xz[:, 1], vals[mask][index], y_plane


def main():
    parser = argparse.ArgumentParser(description='Density snapshots from 3D Rayleigh-Taylor runs')
    parser.add_argument('--runs', nargs='+', default=['.'], help='Run directories (one row each)')
    parser.add_argument('--labels', nargs='+', default=None, help='Row labels')
    parser.add_argument('--times', nargs='+', default=None,
                        help='Times to plot [s]: one list for all runs, or one comma-separated group per run '
                             '(default: last time)')
    parser.add_argument('--y', type=float, default=0.0, help='Position of the plotted y plane [m]')
    parser.add_argument('--out', default='rt_3d_density.png', help='Output image')
    parser.add_argument('--dpi', type=int, default=100, help='Image resolution')
    options = parser.parse_args()
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib.tri as mtri
    labels = options.labels if options.labels is not None else options.runs
    runs = [load_run(run_dir) for run_dir in options.runs]
    if options.times is None:
        row_times = [[meshes[0].times[-1]] for meshes in runs]
    elif all(',' in group for group in options.times):
        row_times = [[float(val) for val in group.split(',')] for group in options.times]
        if len(row_times) != len(runs) or len(set(len(group) for group in row_times)) != 1:
            raise ValueError('Give one group of times per run, all with the same number of times')
    else:
        row_times = [[float(val) for val in options.times] for _ in runs]
    ncols = len(row_times[0])
    # Density range and maximum |v_y| over each run
    for label, meshes in zip(labels, runs):
        n_min, n_max, vy_max = np.inf, -np.inf, 0.0
        for istep in range(meshes[0].times.shape[0]):
            n = field_at(meshes, 'N', istep)[1]
            n_min, n_max = min(n_min, n.min()), max(n_max, n.max())
            vy_max = max(vy_max, np.abs(field_at(meshes, 'V', istep)[1][:, 1]).max())
        print('{0}: t_max = {1:.3E} s, n in [{2:.4E}, {3:.4E}] m^-3, max|v_y| = {4:.3E} m/s'.format(
            label, meshes[0].times[-1], n_min, n_max, vy_max))
    fig, axes = plt.subplots(len(runs), ncols, figsize=(2.2*ncols+0.8, 2.3*len(runs)), squeeze=False,
                             sharex=True, sharey=True)
    n_range = None
    for i, (label, meshes) in enumerate(zip(labels, runs)):
        for j, time in enumerate(row_times[i]):
            istep = int(np.argmin(np.abs(meshes[0].times - time)))
            r, n = field_at(meshes, 'N', istep)
            x, z, n, _ = plane_slice(r, n, options.y)
            if n_range is None:
                n_range = (n.min(), n.max())
            ax = axes[i, j]
            tri = mtri.Triangulation(x, z)
            image = ax.tripcolor(tri, n, shading='gouraud', cmap='viridis', vmin=n_range[0], vmax=n_range[1],
                                 rasterized=True)
            ax.set_xlim(x.min(), x.max())
            ax.set_ylim(z.min(), z.max())
            ax.set_aspect('equal')
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_title(r'$t$ = {0:.0f} $\mu$s'.format(meshes[0].times[istep]*1.E6), fontsize=9)
            if j == 0:
                ax.set_ylabel(label, fontsize=10)
    cbar = fig.colorbar(image, ax=axes, shrink=0.9, pad=0.02)
    cbar.set_label(r'$n$ [m$^{-3}$]')
    fig.savefig(options.out, dpi=options.dpi, bbox_inches='tight')


if __name__ == '__main__':
    main()
