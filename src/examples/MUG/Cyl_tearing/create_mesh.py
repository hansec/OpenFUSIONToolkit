#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Generate the smooth 5-block O-grid (butterfly) + concentric-ring cylindrical
# HEX27 mesh used by MUG_cyl_tearing and MUG_cyl_tearing_lag.
#
# Exact parametric quadratic node positions are written into mesh/ho_info so
# that the mesh can be loaded with cyl_mesh=F without a curvature discontinuity
# at the O-grid core boundary r = rc. The mesh covers one half of the periodic
# cylinder (0 <= z <= pi*R0) and is reflected across z = 0 at runtime
# (reflect=T, ref_periodic=T).
#
# Usage: python create_mesh.py [--nth 96] [--nz 2] [--out MUG-cyl_tearing.h5]
#------------------------------------------------------------------------------
import argparse
import numpy as np
from OpenFUSIONToolkit.meshing import write_native_mesh


def build_rings(rc, rs, a, dr_rs, dr_edge=None, mode="mild"):
    '''Return sorted 1D array of ring radii from rc to a, containing rs'''
    if mode == "uniform":
        n_in = max(2, int(round((rs - rc)/dr_rs)))
        n_out = max(4, int(round((a - rs)/dr_rs)))
        r_in = np.linspace(rc, rs, n_in + 1)
        r_out = np.linspace(rs, a, n_out + 1)[1:]
        return np.concatenate([r_in, r_out])
    elif mode == "mild":
        if dr_edge is None:
            dr_edge = 2.0*dr_rs
        n_in = max(2, int(round((rs - rc)/dr_rs)))
        r_in = np.linspace(rc, rs, n_in + 1)
        span_out = a - rs
        dr_avg = 0.5*(dr_rs + dr_edge)
        n_out = max(4, int(round(span_out/dr_avg)))

        def geom_span(q):
            if abs(q - 1.0) < 1.E-12:
                return dr_rs*n_out
            return dr_rs*(q**n_out - 1.0)/(q - 1.0)

        lo, hi = 0.5, 2.0
        for _ in range(80):
            mid = 0.5*(lo + hi)
            if geom_span(mid) < span_out:
                lo = mid
            else:
                hi = mid
        q = 0.5*(lo + hi)
        drs = dr_rs*(q**np.arange(n_out))
        r_out = rs + np.cumsum(drs)
        r_out[-1] = a
        return np.concatenate([r_in, r_out])
    else:
        raise ValueError("Unknown radial spacing mode: {0}".format(mode))


def inner_square_xy(u, v, rc, r_sq_frac, alpha):
    '''Smooth rounded-square mapping from [-1, 1]^2'''
    r_in = r_sq_frac*rc
    s = r_in/np.sqrt(2.0)
    x_sq, y_sq = s*u, s*v
    x_c = r_in*u*np.sqrt(1.0 - 0.5*v**2)
    y_c = r_in*v*np.sqrt(1.0 - 0.5*u**2)
    return (1.0 - alpha)*x_sq + alpha*x_c, (1.0 - alpha)*y_sq + alpha*y_c


def trans_xy(sec, w, t, rc, r_sq_frac, alpha):
    '''Smooth analytic map for O-grid transition sector sec in {0, 1, 2, 3}'''
    if sec == 0:
        u, v = 1.0, t
    elif sec == 1:
        u, v = -t, 1.0
    elif sec == 2:
        u, v = -1.0, -t
    else:
        u, v = t, -1.0
    x0, y0 = inner_square_xy(u, v, rc, r_sq_frac, alpha)
    theta = -0.25*np.pi + 0.5*np.pi*(sec + 0.5*(t + 1.0))
    x1, y1 = rc*np.cos(theta), rc*np.sin(theta)
    return (1.0 - w)*x0 + w*x1, (1.0 - w)*y0 + w*y1


def build_2d_ogrid_q2(nth, rc, r_rings, r_sq_frac=0.52, alpha=0.35, ntr=None):
    '''Build 2D QUAD9 O-grid + concentric rings with smooth parametric midpoints'''
    if nth % 4 != 0:
        raise ValueError("nth must be a multiple of 4")
    nc = nth // 4
    if ntr is None:
        r_mid_edge = r_sq_frac*rc*((1.0 - alpha)/np.sqrt(2.0) + alpha)
        dr_tr_tot = rc - r_mid_edge
        d_arc = 2.0*np.pi*rc/nth
        ntr = max(2, int(round(dr_tr_tot/d_arc)))

    pts = []
    pt_map = {}

    def add_pt(x, y):
        key = (round(float(x), 11), round(float(y), 11))
        if key not in pt_map:
            pt_map[key] = len(pts)
            pts.append((float(x), float(y)))
        return pt_map[key]

    quads = []
    ed_mid = {}
    face_mid = []

    def set_edge(v0, v1, xy):
        key = (min(int(v0), int(v1)), max(int(v0), int(v1)))
        ed_mid[key] = (float(xy[0]), float(xy[1]))

    # Central rounded-square block
    u_arr = np.linspace(-1.0, 1.0, nc + 1)
    v_arr = np.linspace(-1.0, 1.0, nc + 1)
    c_idx = np.zeros((nc + 1, nc + 1), dtype=np.int32)
    for i, u in enumerate(u_arr):
        for j, v in enumerate(v_arr):
            x, y = inner_square_xy(u, v, rc, r_sq_frac, alpha)
            c_idx[i, j] = add_pt(x, y)
    for i in range(nc):
        um = 0.5*(u_arr[i] + u_arr[i + 1])
        for j in range(nc):
            vm = 0.5*(v_arr[j] + v_arr[j + 1])
            q = [c_idx[i, j], c_idx[i + 1, j], c_idx[i + 1, j + 1], c_idx[i, j + 1]]
            quads.append(q)
            set_edge(q[0], q[1], inner_square_xy(um, v_arr[j], rc, r_sq_frac, alpha))
            set_edge(q[1], q[2], inner_square_xy(u_arr[i + 1], vm, rc, r_sq_frac, alpha))
            set_edge(q[2], q[3], inner_square_xy(um, v_arr[j + 1], rc, r_sq_frac, alpha))
            set_edge(q[3], q[0], inner_square_xy(u_arr[i], vm, rc, r_sq_frac, alpha))
            face_mid.append(inner_square_xy(um, vm, rc, r_sq_frac, alpha))

    # Four transition blocks bridging the rounded square to r = rc
    ring0_idx = np.zeros(nth, dtype=np.int32)
    for sec in range(4):
        blk = np.zeros((ntr + 1, nc + 1), dtype=np.int32)
        for j in range(nc + 1):
            t = -1.0 + 2.0*j/nc
            for k in range(ntr + 1):
                w = k/ntr
                x, y = trans_xy(sec, w, t, rc, r_sq_frac, alpha)
                blk[k, j] = add_pt(x, y)
            if j < nc:
                ring0_idx[sec*nc + j] = blk[ntr, j]
        for k in range(ntr):
            w0, w1 = k/ntr, (k + 1)/ntr
            wm = 0.5*(w0 + w1)
            for j in range(nc):
                t0, t1 = -1.0 + 2.0*j/nc, -1.0 + 2.0*(j + 1)/nc
                tm = 0.5*(t0 + t1)
                q = [blk[k, j], blk[k + 1, j], blk[k + 1, j + 1], blk[k, j + 1]]
                quads.append(q)
                set_edge(q[0], q[1], trans_xy(sec, wm, t0, rc, r_sq_frac, alpha))
                set_edge(q[1], q[2], trans_xy(sec, w1, tm, rc, r_sq_frac, alpha))
                set_edge(q[2], q[3], trans_xy(sec, wm, t1, rc, r_sq_frac, alpha))
                set_edge(q[3], q[0], trans_xy(sec, w0, tm, rc, r_sq_frac, alpha))
                face_mid.append(trans_xy(sec, wm, tm, rc, r_sq_frac, alpha))

    # Concentric annular rings from rc to a
    nr = len(r_rings) - 1
    ring_idx = np.zeros((nr + 1, nth), dtype=np.int32)
    ring_idx[0, :] = ring0_idx
    dth = 2.0*np.pi/nth
    thetas = -0.25*np.pi + dth*np.arange(nth)
    for ir in range(1, nr + 1):
        rr = r_rings[ir]
        for j in range(nth):
            ring_idx[ir, j] = add_pt(rr*np.cos(thetas[j]), rr*np.sin(thetas[j]))
    for ir in range(nr):
        r0, r1 = r_rings[ir], r_rings[ir + 1]
        rm = 0.5*(r0 + r1)
        for j in range(nth):
            jn = (j + 1) % nth
            th0 = thetas[j]
            th1 = th0 + dth
            thm = th0 + 0.5*dth
            q = [ring_idx[ir, j], ring_idx[ir + 1, j], ring_idx[ir + 1, jn], ring_idx[ir, jn]]
            quads.append(q)
            set_edge(q[0], q[1], (rm*np.cos(th0), rm*np.sin(th0)))
            set_edge(q[1], q[2], (r1*np.cos(thm), r1*np.sin(thm)))
            set_edge(q[2], q[3], (rm*np.cos(th1), rm*np.sin(th1)))
            set_edge(q[3], q[0], (r0*np.cos(thm), r0*np.sin(thm)))
            face_mid.append((rm*np.cos(thm), rm*np.sin(thm)))

    return (np.array(pts, dtype=np.float64), np.array(quads, dtype=np.int32),
            ed_mid, np.array(face_mid, dtype=np.float64), ntr)


def extrude_to_hex27_exact(pts2d, quads, ed_mid2d, face_mid2d, hz, nz):
    '''Extrude 2D QUAD9 mesh along z in [0, hz] to HEX27 and build OFT ho_info'''
    np2 = pts2d.shape[0]
    nq = quads.shape[0]
    zs = np.linspace(0.0, hz, nz + 1)

    r_pts = np.zeros((np2*(nz + 1), 3), dtype=np.float64)
    for iz, z in enumerate(zs):
        r_pts[iz*np2:(iz + 1)*np2, :2] = pts2d
        r_pts[iz*np2:(iz + 1)*np2, 2] = z

    lc = np.zeros((nq*nz, 8), dtype=np.int32)
    for iz in range(nz):
        off0 = iz*np2
        off1 = (iz + 1)*np2
        lc[iz*nq:(iz + 1)*nq, 0:4] = quads + off0
        lc[iz*nq:(iz + 1)*nq, 4:8] = quads + off1

    reg = np.ones(lc.shape[0], dtype=np.int32)
    periodic_nodes = np.arange(nz*np2, (nz + 1)*np2, dtype=np.int32)

    hex_ed_map = np.array([
        [0, 1], [1, 2], [2, 3], [3, 0],
        [0, 4], [1, 5], [2, 6], [3, 7],
        [4, 5], [5, 6], [6, 7], [4, 7]
    ])
    hex_face_map = np.array([
        [0, 1, 2, 3], [4, 5, 6, 7],
        [0, 3, 7, 4], [1, 2, 6, 5],
        [0, 1, 5, 4], [2, 3, 7, 6]
    ])

    edges = {}
    faces = {}
    for ic, c in enumerate(lc):
        iz = ic // nq
        iq = ic % nq
        z0, z1 = zs[iz], zs[iz + 1]
        zm = 0.5*(z0 + z1)
        for ie, e in enumerate(hex_ed_map):
            v0, v1 = int(c[e[0]]), int(c[e[1]])
            key = (min(v0, v1), max(v0, v1))
            if key not in edges:
                if ie < 4:
                    p2_0, p2_1 = v0 % np2, v1 % np2
                    xm, ym = ed_mid2d[(min(p2_0, p2_1), max(p2_0, p2_1))]
                    pt = (xm, ym, z0)
                elif ie < 8:
                    p2 = v0 % np2
                    pt = (pts2d[p2, 0], pts2d[p2, 1], zm)
                else:
                    p2_0, p2_1 = v0 % np2, v1 % np2
                    xm, ym = ed_mid2d[(min(p2_0, p2_1), max(p2_0, p2_1))]
                    pt = (xm, ym, z1)
                edges[key] = (len(edges), pt)
        for ifa, f in enumerate(hex_face_map):
            vs = [int(c[idx]) for idx in f]
            key = tuple(sorted(vs))
            if key not in faces:
                if ifa == 0:
                    pt = (face_mid2d[iq, 0], face_mid2d[iq, 1], z0)
                elif ifa == 1:
                    pt = (face_mid2d[iq, 0], face_mid2d[iq, 1], z1)
                else:
                    p2_0, p2_1 = vs[0] % np2, vs[1] % np2
                    xm, ym = ed_mid2d[(min(p2_0, p2_1), max(p2_0, p2_1))]
                    pt = (xm, ym, zm)
                faces[key] = (len(faces), vs, pt)

    le = np.zeros((len(edges), 2), dtype=np.int32)
    r_ed = np.zeros((len(edges), 3), dtype=np.float64)
    for (v0, v1), (idx, pt) in edges.items():
        le[idx] = [v0, v1]
        r_ed[idx] = pt

    lf = np.zeros((len(faces), 4), dtype=np.int32)
    r_fa = np.zeros((len(faces), 3), dtype=np.float64)
    for _, (idx, vs, pt) in faces.items():
        lf[idx] = vs
        r_fa[idx] = pt

    r_ce = np.zeros((lc.shape[0], 3), dtype=np.float64)
    for ic in range(lc.shape[0]):
        iz = ic // nq
        iq = ic % nq
        zm = 0.5*(zs[iz] + zs[iz + 1])
        r_ce[ic] = [face_mid2d[iq, 0], face_mid2d[iq, 1], zm]

    r_ho = np.vstack([r_ed, r_fa, r_ce])
    return r_pts, lc, reg, (r_ho, le, lf), periodic_nodes


def main():
    parser = argparse.ArgumentParser(description="Create smooth O-grid cylindrical HEX27 mesh for MUG_cyl_tearing")
    parser.add_argument("--nth", type=int, default=96, help="Azimuthal elements (multiple of 4)")
    parser.add_argument("--rc", type=float, default=0.28, help="Radius of O-grid core boundary [m]")
    parser.add_argument("--rs", type=float, default=0.3859, help="Resonant surface radius [m]")
    parser.add_argument("--a", type=float, default=1.0, help="Wall radius [m]")
    parser.add_argument("--R0", type=float, default=5.0/9.0, help="Equivalent major radius, L/(2*pi) [m]")
    parser.add_argument("--dr_rs", type=float, default=0.018, help="Radial element size at resonant surface [m]")
    parser.add_argument("--dr_edge", type=float, default=0.045, help="Target radial element size at wall [m]")
    parser.add_argument("--mode", choices=["uniform", "mild"], default="mild", help="Radial spacing mode")
    parser.add_argument("--ntr", type=int, default=None, help="Radial layers in O-grid transition block")
    parser.add_argument("--nz", type=int, default=2, help="Axial elements along half-length [0, pi*R0]")
    parser.add_argument("--r_sq_frac", type=float, default=0.52, help="Inner rounded-square radius fraction of rc")
    parser.add_argument("--alpha", type=float, default=0.35, help="Rounding blend for central block")
    parser.add_argument("--out", type=str, default="MUG-cyl_tearing.h5", help="Output native HDF5 mesh file")
    args = parser.parse_args()

    hz = np.pi*args.R0
    r_rings = build_rings(args.rc, args.rs, args.a, args.dr_rs, args.dr_edge, args.mode)
    pts2d, quads, ed_mid2d, face_mid2d, ntr = build_2d_ogrid_q2(
        args.nth, args.rc, r_rings, args.r_sq_frac, args.alpha, args.ntr
    )

    p0, p1 = pts2d[quads[:, 0]], pts2d[quads[:, 1]]
    p2, p3 = pts2d[quads[:, 2]], pts2d[quads[:, 3]]
    area = 0.5*((p1[:, 0] - p0[:, 0])*(p2[:, 1] - p0[:, 1]) - (p1[:, 1] - p0[:, 1])*(p2[:, 0] - p0[:, 0])
                + (p2[:, 0] - p0[:, 0])*(p3[:, 1] - p0[:, 1]) - (p2[:, 1] - p0[:, 1])*(p3[:, 0] - p0[:, 0]))
    if not np.all(area > 0.0):
        raise RuntimeError("Negative quad area found (min = {0})".format(area.min()))

    r_pts, lc, reg, ho_info, per_nodes = extrude_to_hex27_exact(pts2d, quads, ed_mid2d, face_mid2d, hz, args.nz)

    drs = np.diff(r_rings)
    irs = np.argmin(np.abs(r_rings - args.rs))
    dth_rs = args.rs*2.0*np.pi/args.nth
    dr_at_rs = drs[max(0, irs - 1)]
    print("Smooth O-grid mesh: nth={0}, nc={1}, ntr={2}, nrings={3}, nz={4}".format(
        args.nth, args.nth // 4, ntr, len(r_rings) - 1, args.nz))
    print("  2D quads = {0}, 3D half-cells = {1}, full-cells = {2}".format(
        len(quads), len(lc), 2*len(lc)))
    print("  at rs = {0:.4f}: dr = {1:.4f}, r*dth = {2:.4f}, aspect = {3:.2f}".format(
        r_rings[irs], dr_at_rs, dth_rs, dth_rs/dr_at_rs))
    write_native_mesh(args.out, "hex", r_pts, lc, reg, ho_info=ho_info, periodic_info=per_nodes)


if __name__ == "__main__":
    main()
