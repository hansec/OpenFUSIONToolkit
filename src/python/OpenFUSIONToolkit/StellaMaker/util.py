#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! General utility and supporting functions for StellaMaker

@authors Chris Hansen
@date January 2027
@ingroup doxy_oft_python
'''
import numpy


def read_profile_table(filename):
    '''! Read a 2-column ASCII 1D profile table `(s, value)`

    Blank lines and lines beginning with `#` or `!` are skipped.

    @param filename Path to 2-column profile `.dat` file
    @result Tuple `(s, val)` of contiguous 1D `float64` NumPy arrays
    '''
    data = numpy.loadtxt(filename, comments=('#', '!'), dtype=numpy.float64)
    if data.ndim != 2 or data.shape[1] < 2:
        raise ValueError(
            'Profile file "{0}" must contain at least 2 numeric columns'.format(filename)
        )
    s_arr = numpy.ascontiguousarray(data[:, 0], dtype=numpy.float64)
    v_arr = numpy.ascontiguousarray(data[:, 1], dtype=numpy.float64)
    return s_arr, v_arr


def read_makegrid_coils(filename):
    '''! Read a standard MAKEGRID/SIMSOPT `coils.*` 3D filament file

    Matches the parsing semantics of Fortran `freeb_load_coils`: skips optional
    header lines (`periods`, `begin filament`, `mirror`), comments (`#` or `!`),
    and stops at `end`. Each consecutive pair of points within an active filament
    loop forms a straight segment `(r1, r2)` with current `cur`, and a line with
    `|I| < 1e-30` closes the current loop. Coordinates are returned in device
    `(X, Y, Z)` meters and currents in Amperes.

    @param filename Path to MAKEGRID `coils.*` filament file
    @result Tuple `(r1, r2, cur, nfp)` where `r1` and `r2` have shape `(nseg, 3)`,
    `cur` has shape `(nseg,)`, and `nfp` is the parsed integer field-period count
    (defaults to 1 if omitted in header)
    '''
    nfp = 1
    r1_list = []
    r2_list = []
    cur_list = []
    in_loop = False
    p_prev = None
    cur_prev = 0.0
    with open(filename, 'r') as fid:
        for raw_line in fid:
            line = raw_line.strip()
            if not line or line.startswith('#') or line.startswith('!'):
                continue
            tokens = line.split()
            tok0 = tokens[0].lower()
            if tok0.startswith('end'):
                break
            if tok0.startswith('periods'):
                if len(tokens) >= 2:
                    try:
                        nfp = int(tokens[1])
                    except ValueError:
                        pass
                continue
            if tok0.startswith('begin') or tok0.startswith('mirror'):
                continue
            if len(tokens) < 4:
                continue
            try:
                x = float(tokens[0])
                y = float(tokens[1])
                z = float(tokens[2])
                cur_val = float(tokens[3])
            except ValueError:
                continue
            p_curr = numpy.array([x, y, z], dtype=numpy.float64)
            if in_loop:
                diff = p_curr - p_prev
                if float(numpy.dot(diff, diff)) > 1.0e-20:
                    r1_list.append(p_prev)
                    r2_list.append(p_curr)
                    cur_list.append(cur_prev)
            if abs(cur_val) < 1.0e-30:
                in_loop = False
            else:
                in_loop = True
                p_prev = p_curr
                cur_prev = cur_val
    if len(r1_list) > 0:
        r1 = numpy.ascontiguousarray(numpy.vstack(r1_list), dtype=numpy.float64)
        r2 = numpy.ascontiguousarray(numpy.vstack(r2_list), dtype=numpy.float64)
        cur = numpy.ascontiguousarray(cur_list, dtype=numpy.float64)
    else:
        r1 = numpy.zeros((0, 3), dtype=numpy.float64)
        r2 = numpy.zeros((0, 3), dtype=numpy.float64)
        cur = numpy.zeros((0,), dtype=numpy.float64)
    return r1, r2, cur, nfp


def write_makegrid_coils(filename, coils, nfp=5):
    '''! Write 3D filament coils to a standard MAKEGRID/SIMSOPT `coils.*` file

    Each entry in `coils` may be:
    - a dictionary with keys `'points'` (shape `(npts, 3)` in device `(X, Y, Z)` [m])
      and `'current'` (scalar [A]), plus optional `'group'` (int) and `'name'` (str), or
    - a tuple `(points, current)` or `(points, current, name)`.

    If the last point of a coil does not coincide with the first point, the first
    point is appended automatically with `I = 0.0` to close the filament loop.

    @param filename Output path for the MAKEGRID coil file
    @param coils Sequence of coil definitions
    @param nfp Number of toroidal field periods written to the header (default: 5)
    '''
    with open(filename, 'w') as fid:
        fid.write('periods {0:d}\n'.format(int(nfp)))
        fid.write('begin filament\n')
        fid.write('mirror NIL\n')
        for idx, coil in enumerate(coils):
            group = idx + 1
            name = 'coil_{0:d}'.format(group)
            if isinstance(coil, dict):
                pts = numpy.asarray(coil['points'], dtype=numpy.float64)
                current = float(coil['current'])
                if 'group' in coil:
                    group = int(coil['group'])
                if 'name' in coil:
                    name = str(coil['name'])
            elif isinstance(coil, (tuple, list)) and len(coil) >= 2:
                pts = numpy.asarray(coil[0], dtype=numpy.float64)
                current = float(coil[1])
                if len(coil) >= 3 and coil[2] is not None:
                    name = str(coil[2])
            else:
                raise ValueError(
                    'Each coil must be a dict {"points", "current"} or tuple (points, current[, name])'
                )
            if pts.ndim != 2 or pts.shape[1] != 3 or pts.shape[0] < 2:
                raise ValueError('Coil points must have shape (npts, 3) with npts >= 2')
            diff = pts[-1] - pts[0]
            is_closed = float(numpy.dot(diff, diff)) <= 1.0e-20
            if is_closed:
                body_pts = pts[:-1]
                close_pt = pts[-1]
            else:
                body_pts = pts
                close_pt = pts[0]
            for pt in body_pts:
                fid.write('{0:16.8f} {1:16.8f} {2:16.8f} {3:16.6E}\n'.format(
                    pt[0], pt[1], pt[2], current
                ))
            fid.write('{0:16.8f} {1:16.8f} {2:16.8f} {3:16.6E} {4:d} {5}\n'.format(
                close_pt[0], close_pt[1], close_pt[2], 0.0, group, name
            ))
        fid.write('end\n')


def create_power_profile(s, y0, alpha=1.0, beta=1.0, y_edge=0.0):
    r'''! Create a smooth power-law 1D profile dictionary on normalized flux

    Evaluates \f$ y(s) = y_{\mathrm{edge}} + (y_0 - y_{\mathrm{edge}}) (1 - s^\alpha)^\beta \f$
    clipped to \f$ s \in [0, 1] \f$.

    @param s 1D array of normalized flux coordinates in `[0, 1]`
    @param y0 Core value at `s = 0`
    @param alpha Inner radial exponent (default: 1.0)
    @param beta Edge shaping exponent (default: 1.0)
    @param y_edge Edge value at `s = 1` (default: 0.0)
    @result Profile dictionary `{'x': s_arr, 'y': y_arr}` suitable for `StellaMaker.set_profiles()`
    '''
    s_arr = numpy.ascontiguousarray(s, dtype=numpy.float64)
    s_clip = numpy.clip(s_arr, 0.0, 1.0)
    y_arr = y_edge + (float(y0) - float(y_edge)) * numpy.power(1.0 - numpy.power(s_clip, alpha), beta)
    return {'x': s_arr, 'y': numpy.ascontiguousarray(y_arr, dtype=numpy.float64)}


def plot_coils_3d(ax, r1, r2, cur=None, color='tab:blue', linewidth=0.8, alpha=0.85,
                  stride=1, equal_aspect=True, **kwargs):
    '''! Plot 3D coil filament segments on a Matplotlib 3D axis

    @param ax Matplotlib 3D axis (`projection='3d'`)
    @param r1 Segment start coordinates `(nseg, 3)` in device `(X, Y, Z)` [m]
    @param r2 Segment end coordinates `(nseg, 3)` in device `(X, Y, Z)` [m]
    @param cur Optional segment currents `(nseg,)` [A] (reserved for sign coloring if `color=None`)
    @param color Line color (default: `'tab:blue'`; if `None` and `cur` is provided, colors by current sign)
    @param linewidth Segment line width (default: 0.8)
    @param alpha Line transparency (default: 0.85)
    @param stride Subsampling stride for large coil sets (default: 1)
    @param equal_aspect Enforce equal data aspect ratio across X, Y, Z? (default: True)
    @param kwargs Additional keyword arguments passed to `Line3DCollection`
    @result Created `Line3DCollection` artist
    '''
    from mpl_toolkits.mplot3d.art3d import Line3DCollection

    r1_arr = numpy.asarray(r1, dtype=numpy.float64)[::stride]
    r2_arr = numpy.asarray(r2, dtype=numpy.float64)[::stride]
    if r1_arr.ndim != 2 or r1_arr.shape[1] != 3 or r2_arr.shape != r1_arr.shape:
        raise ValueError('r1 and r2 must both have shape (nseg, 3)')
    segs = numpy.stack([r1_arr, r2_arr], axis=1)
    if color is None and cur is not None:
        cur_arr = numpy.asarray(cur, dtype=numpy.float64)[::stride]
        colors = ['tab:red' if val >= 0.0 else 'tab:blue' for val in cur_arr]
    else:
        colors = color if color is not None else 'tab:blue'
    coll = Line3DCollection(segs, colors=colors, linewidths=linewidth, alpha=alpha, **kwargs)
    ax.add_collection3d(coll)
    if r1_arr.shape[0] > 0:
        pts = numpy.vstack([r1_arr, r2_arr])
        mins = numpy.min(pts, axis=0)
        maxs = numpy.max(pts, axis=0)
        if equal_aspect:
            center = 0.5 * (mins + maxs)
            half = 0.5 * float(numpy.max(maxs - mins))
            half = max(half, 1.0e-3)
            ax.set_xlim(center[0] - half, center[0] + half)
            ax.set_ylim(center[1] - half, center[1] + half)
            ax.set_zlim(center[2] - half, center[2] + half)
        else:
            ax.set_xlim(mins[0], maxs[0])
            ax.set_ylim(mins[1], maxs[1])
            ax.set_zlim(mins[2], maxs[2])
    ax.set_xlabel('X [m]')
    ax.set_ylabel('Y [m]')
    ax.set_zlabel('Z [m]')
    return coll
