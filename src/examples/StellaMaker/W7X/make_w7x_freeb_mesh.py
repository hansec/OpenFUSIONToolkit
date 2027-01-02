#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""Generate a compact curved-Q2 periodic hexahedral free-boundary mesh for W7-X EIM.

Builds a single-field-period (phi in [-pi/nfp, +pi/nfp]) O-grid hexahedral mesh
conforming to a radially expanded outer shell around the W7-X standard EIM
configuration LCFS (default 1.38x expansion of m >= 1 Fourier harmonics).

The mesh is written in OFT native HDF5 format using OFT's revolved periodicity
coordinate convention (x, y, z)_mesh = (Z, X, Y)_device with exact rotational
periodicity pairs across phi = +/- pi/nfp and full 27-node Q2 curved geometry
(mesh/ho_info/R, LE, LF).

Out-of-the-box usage (uses embedded W7-X EIM LCFS Fourier harmonics; requires
only numpy and h5py):

    python make_w7x_freeb_mesh.py

Optional VMEC wout input (requires netCDF4):

    python make_w7x_freeb_mesh.py --wout wout_w7x.nc --scale 1.38 --output w7x_eim_freeb_hex.h5
"""
import argparse
import os
import numpy as np
import h5py

W7X_EIM_NFP = 5
W7X_EIM_RAXIS_CC = [
    +5.58932099e+00, +3.64104360e-01, +1.44274489e-02, +9.32669383e-04, -2.67184918e-05, -4.13551974e-05, -7.69477725e-05, -4.59013564e-06, -1.10491293e-04, +1.65091879e-05, +1.09566973e-04
]
W7X_EIM_ZAXIS_CS = [
    -0.00000000e+00, -3.04163968e-01, -1.70613649e-02, -3.55820973e-05, +5.45567033e-05, -1.02730047e-04, +1.01633701e-05, +2.35834975e-05, -8.31004115e-05, +7.01298491e-05, +5.21206756e-05
]
W7X_EIM_LCFS_MODES = [
    ( 0,   0, +5.53665187e+00, -0.00000000e+00),
    ( 0,   5, +2.75642505e-01, -2.34257245e-01),
    ( 0,  10, -5.57309366e-03, +2.44917194e-04),
    ( 0,  15, +9.07133879e-04, +8.01548456e-04),
    ( 0,  20, -1.50669932e-03, +1.76915631e-03),
    ( 0,  25, -8.43414361e-05, +1.83015870e-04),
    ( 0,  30, -2.93197770e-04, +7.77338838e-05),
    ( 0,  35, +7.42090997e-05, +1.70778513e-04),
    ( 0,  40, -3.65590868e-04, -6.20325635e-04),
    ( 0,  45, +3.08002984e-04, +5.04166541e-04),
    ( 0,  50, +2.69965027e-04, +3.44664605e-04),
    ( 1, -50, -9.82767194e-05, -4.29156714e-04),
    ( 1, -45, +6.36044437e-04, +4.31484555e-04),
    ( 1, -40, +1.01695376e-04, -3.74336925e-04),
    ( 1, -35, -9.23220719e-05, +1.23019714e-04),
    ( 1, -30, -3.85886404e-04, +7.20191711e-04),
    ( 1, -25, +3.84361581e-05, +3.58472120e-05),
    ( 1, -20, -7.72386802e-04, +1.87523843e-05),
    ( 1, -15, -3.07705310e-05, +1.29490254e-03),
    ( 1, -10, +1.80965376e-03, +7.70815538e-03),
    ( 1,  -5, +2.59352810e-02, +2.16592392e-02),
    ( 1,   0, +4.87446417e-01, +6.24175394e-01),
    ( 1,   5, -2.16305306e-01, +2.07635026e-01),
    ( 1,  10, -1.45226360e-02, +8.21777752e-03),
    ( 1,  15, +1.47615434e-03, -8.00450258e-04),
    ( 1,  20, +9.07115165e-04, -3.26181942e-04),
    ( 1,  25, +2.29911461e-04, -2.03028264e-04),
    ( 1,  30, -9.66850117e-05, +7.77744662e-05),
    ( 1,  35, +7.53293079e-05, -9.53819050e-05),
    ( 1,  40, +2.21351288e-05, +7.22107532e-05),
    ( 1,  45, -4.02784963e-04, -8.46954005e-04),
    ( 1,  50, +4.17194420e-04, +1.89263143e-04),
    ( 2, -50, +1.89902906e-05, -7.28976221e-05),
    ( 2, -45, +1.44762732e-04, -1.30194500e-04),
    ( 2, -40, +1.52827485e-04, -8.53277254e-05),
    ( 2, -35, -1.56246061e-04, +2.99068675e-04),
    ( 2, -30, +4.12945270e-04, -5.71262791e-04),
    ( 2, -25, -2.91247517e-04, +2.34036453e-04),
    ( 2, -20, +1.17615103e-04, +1.58678939e-04),
    ( 2, -15, +2.41979450e-04, -1.83613889e-05),
    ( 2, -10, +2.53421832e-03, +1.58873172e-04),
    ( 2,  -5, +1.14273633e-02, +7.98630844e-03),
    ( 2,   0, +3.46301758e-02, -4.47422950e-03),
    ( 2,   5, +4.12252938e-02, +2.12176684e-02),
    ( 2,  10, +6.61552464e-02, -5.12157015e-02),
    ( 2,  15, -3.36607587e-03, +3.98888100e-03),
    ( 2,  20, -4.69047873e-04, +7.71253453e-04),
    ( 2,  25, +3.30680018e-05, +1.63485813e-04),
    ( 2,  30, +1.30251301e-05, -2.80802714e-05),
    ( 2,  35, -1.04305784e-04, +4.73282809e-05),
    ( 2,  40, -1.17525192e-06, -4.89479631e-05),
    ( 2,  45, -5.49033233e-05, +9.11988312e-05),
    ( 2,  50, -7.53395074e-05, -6.60311200e-05),
    ( 3, -50, +1.84980589e-05, +3.59755454e-06),
    ( 3, -45, +1.17700248e-04, +9.31337358e-05),
    ( 3, -40, +8.69226175e-05, -1.58001491e-04),
    ( 3, -35, +3.55599358e-06, -7.16310263e-05),
    ( 3, -30, -1.68970424e-04, +2.28481601e-04),
    ( 3, -25, +9.09465363e-05, -2.69961878e-05),
    ( 3, -20, +1.78001164e-04, -2.49121326e-04),
    ( 3, -15, -7.38322162e-05, +1.07325397e-05),
    ( 3, -10, +9.59333704e-05, +6.60725959e-04),
    ( 3,  -5, +1.71197175e-04, -1.22399232e-03),
    ( 3,   0, -1.23503618e-03, -2.64113372e-03),
    ( 3,   5, -1.16421159e-02, -5.47667478e-03),
    ( 3,  10, -2.04847250e-02, +7.32265582e-03),
    ( 3,  15, -1.26395488e-02, +1.08028475e-02),
    ( 3,  20, +1.61305475e-03, -1.20535996e-03),
    ( 3,  25, -3.76185791e-05, +3.01174338e-05),
    ( 3,  30, +9.35716592e-05, -1.22690505e-05),
    ( 3,  35, +8.54534913e-05, -7.28423595e-05),
    ( 3,  40, +2.48076225e-05, -1.17367272e-05),
    ( 3,  45, -2.94346938e-05, +5.08038758e-05),
    ( 3,  50, +1.23172682e-04, -9.22677413e-05),
    ( 4, -50, -2.01471893e-05, +4.22572546e-07),
    ( 4, -45, -8.89154096e-06, +4.75568514e-05),
    ( 4, -40, -6.81180034e-05, -2.39136295e-06),
    ( 4, -35, -8.06958761e-05, +1.96888861e-04),
    ( 4, -30, +1.03873276e-04, -1.02410432e-04),
    ( 4, -25, -1.19053234e-04, +5.26568088e-05),
    ( 4, -20, +2.81807817e-05, +7.17322003e-05),
    ( 4, -15, +2.07579929e-04, -1.09728456e-04),
    ( 4, -10, +1.70573673e-05, -6.98590303e-05),
    ( 4,  -5, -2.36092083e-04, +1.18003551e-04),
    ( 4,   0, +2.55630027e-03, +2.99443867e-03),
    ( 4,   5, +2.64777216e-03, -1.04307585e-03),
    ( 4,  10, +9.05645353e-03, +8.40355711e-03),
    ( 4,  15, +2.97271630e-03, -4.99764525e-03),
    ( 4,  20, +4.52005831e-04, -1.34072746e-03),
    ( 4,  25, -6.00249417e-04, +5.12253618e-04),
    ( 4,  30, +3.06864755e-05, -3.88006495e-05),
    ( 4,  35, -6.95879069e-05, -2.95182133e-06),
    ( 4,  40, -4.52969682e-05, +6.12974564e-05),
    ( 4,  45, -1.57831226e-06, -4.11492777e-05),
    ( 4,  50, -2.00195879e-05, +3.22899237e-05),
    ( 5, -50, -5.49454212e-06, +4.37816005e-06),
    ( 5, -45, +9.49242671e-07, +1.60004812e-05),
    ( 5, -40, +1.04108963e-07, +1.63191616e-05),
    ( 5, -35, -3.25242514e-05, +2.43736665e-05),
    ( 5, -30, -9.33557008e-05, -9.69143205e-05),
    ( 5, -25, -7.16361544e-05, +2.08058605e-04),
    ( 5, -20, +1.62421322e-04, -1.01623736e-04),
    ( 5, -15, -5.98860015e-05, +3.98180949e-05),
    ( 5, -10, -6.57197386e-05, -4.27933182e-05),
    ( 5,  -5, +5.80107591e-04, +5.66570135e-04),
    ( 5,   0, +6.72308813e-04, +6.75872477e-04),
    ( 5,   5, +5.20298475e-04, +1.09103564e-03),
    ( 5,  10, -1.36454641e-03, -2.23935729e-03),
    ( 5,  15, -1.07754863e-03, -4.29589008e-04),
    ( 5,  20, +1.10199149e-03, +1.00333022e-03),
    ( 5,  25, +6.84298510e-05, -7.30255661e-06),
    ( 5,  30, +8.63990639e-05, -1.19258635e-04),
    ( 5,  35, +8.36204287e-06, +5.94632541e-05),
    ( 5,  40, +3.55969010e-05, -3.76137836e-05),
    ( 5,  45, -1.13590975e-05, -2.68525509e-05),
    ( 5,  50, +7.42169244e-06, +4.39932803e-05),
    ( 6, -50, +1.43820241e-06, +2.68577281e-06),
    ( 6, -45, +1.13022021e-05, -3.59492688e-06),
    ( 6, -40, -9.31250518e-06, -1.87100224e-05),
    ( 6, -35, -3.18049418e-05, -1.87859836e-05),
    ( 6, -30, +5.58642468e-05, +1.25091613e-05),
    ( 6, -25, -3.06024994e-05, -6.50498162e-05),
    ( 6, -20, -2.53587674e-05, +1.70327502e-05),
    ( 6, -15, +4.88145280e-05, +1.06115399e-04),
    ( 6, -10, +9.04503147e-05, -3.95044614e-05),
    ( 6,  -5, -6.89910451e-05, -2.86775816e-05),
    ( 6,   0, -2.63034265e-04, -5.52945596e-04),
    ( 6,   5, -6.24826308e-04, +1.25257435e-04),
    ( 6,  10, -1.38332222e-03, -1.27397310e-03),
    ( 6,  15, -1.48918914e-03, -9.59870154e-04),
    ( 6,  20, -8.98621654e-04, -3.75079334e-04),
    ( 6,  25, -6.77384445e-04, +2.54652339e-04),
    ( 6,  30, +1.71681672e-04, +7.75368416e-06),
    ( 6,  35, +7.00959871e-06, -3.71132763e-06),
    ( 6,  40, +4.95839246e-06, -2.81427055e-05),
    ( 6,  45, +3.47764149e-06, +3.53141124e-05),
    ( 6,  50, +1.21709733e-05, -2.40912477e-05),
    ( 7, -50, +3.31338180e-06, -8.05676350e-06),
    ( 7, -45, -8.20771327e-06, -9.86424545e-06),
    ( 7, -40, -2.40818613e-05, -1.79068223e-05),
    ( 7, -35, -1.66414643e-05, -7.19019401e-06),
    ( 7, -30, -6.19272476e-06, -1.43428725e-05),
    ( 7, -25, -5.38825424e-05, -7.33025039e-06),
    ( 7, -20, +6.21404684e-05, +2.61811624e-05),
    ( 7, -15, -4.12523520e-05, -3.50506383e-05),
    ( 7, -10, -1.00195007e-05, +2.24022489e-05),
    ( 7,  -5, -1.40510090e-05, -4.76940540e-05),
    ( 7,   0, -1.18614052e-04, -1.53666520e-05),
    ( 7,   5, -2.92094872e-05, -2.74404402e-04),
    ( 7,  10, +8.82485766e-04, +5.72419413e-04),
    ( 7,  15, +5.75924112e-04, +5.62151103e-04),
    ( 7,  20, +1.07704127e-03, +1.21899176e-03),
    ( 7,  25, -4.54714903e-05, -2.73965307e-04),
    ( 7,  30, +5.55372068e-05, -2.01123980e-04),
    ( 7,  35, -1.19241388e-04, +4.41276039e-05),
    ( 7,  40, -8.43589575e-06, +2.52387449e-05),
    ( 7,  45, -3.24480905e-06, -1.03770780e-05),
    ( 7,  50, -1.27425313e-05, -1.92524874e-06),
    ( 8, -50, -2.88967755e-06, -4.87783204e-06),
    ( 8, -45, -2.12223067e-06, +3.20676822e-06),
    ( 8, -40, -4.33130652e-06, +7.58007857e-06),
    ( 8, -35, +6.24658865e-06, +4.07561067e-06),
    ( 8, -30, +7.20432286e-06, -2.01718261e-06),
    ( 8, -25, -1.53215205e-05, +1.93536885e-05),
    ( 8, -20, -7.36201418e-06, -3.59929875e-05),
    ( 8, -15, -8.40122965e-06, +3.42610059e-05),
    ( 8, -10, +5.49368373e-05, -3.10407075e-05),
    ( 8,  -5, -3.47270935e-05, +4.09202498e-05),
    ( 8,   0, +1.33060015e-04, +1.30209328e-04),
    ( 8,   5, -1.50791285e-05, +1.20490673e-04),
    ( 8,  10, +1.91372210e-04, -2.59485857e-05),
    ( 8,  15, +2.54044841e-04, +2.65512179e-04),
    ( 8,  20, +2.22780506e-04, -4.39745701e-04),
    ( 8,  25, +1.05792110e-04, -4.32480200e-04),
    ( 8,  30, +5.29021965e-04, +1.30378361e-05),
    ( 8,  35, -6.17364913e-05, +6.96418063e-05),
    ( 8,  40, +1.78745143e-05, -2.01636054e-05),
    ( 8,  45, -1.62581536e-05, +1.19762313e-05),
    ( 8,  50, +1.00081549e-05, +8.77748398e-06),
    ( 9, -50, -2.48323259e-06, +3.51199412e-06),
    ( 9, -45, -1.15355935e-06, +3.14970302e-06),
    ( 9, -40, +6.81466435e-06, +7.93011672e-07),
    ( 9, -35, +6.78374053e-06, -2.76329475e-06),
    ( 9, -30, +5.34567753e-06, -5.93551460e-07),
    ( 9, -25, -8.21946336e-06, -1.01997962e-05),
    ( 9, -20, +3.99833816e-05, +1.62747707e-05),
    ( 9, -15, -1.07159784e-05, -2.28212727e-05),
    ( 9, -10, -1.68134586e-05, -1.93739301e-07),
    ( 9,  -5, +2.20402593e-05, +3.00717268e-05),
    ( 9,   0, -3.48829767e-05, -4.57815047e-05),
    ( 9,   5, +1.82597637e-05, +2.16654158e-05),
    ( 9,  10, -2.20749951e-04, -4.70991113e-05),
    ( 9,  15, -3.09258729e-04, -2.16347223e-04),
    ( 9,  20, -3.36168521e-04, -4.59721471e-04),
    ( 9,  25, -2.04661627e-04, -2.24191180e-04),
    ( 9,  30, -1.06811598e-04, +4.18647651e-05),
    ( 9,  35, -1.78664514e-04, +4.17981251e-05),
    ( 9,  40, +1.25699250e-04, -6.57535341e-05),
    ( 9,  45, +4.47857857e-07, +2.90824026e-06),
    ( 9,  50, +1.57214986e-06, -1.12028052e-05),
]


def default_w7x_eim_boundary():
    """Return embedded W7-X EIM LCFS Fourier harmonics and magnetic axis."""
    modes = np.asarray(W7X_EIM_LCFS_MODES, dtype=np.float64)
    xm = np.rint(modes[:, 0]).astype(np.int32)
    xn = np.rint(modes[:, 1]).astype(np.int32)
    rmnc = modes[:, 2].copy()
    zmns = modes[:, 3].copy()
    raxis_cc = np.asarray(W7X_EIM_RAXIS_CC, dtype=np.float64)
    zaxis_cs = np.asarray(W7X_EIM_ZAXIS_CS, dtype=np.float64)
    return W7X_EIM_NFP, xm, xn, rmnc, zmns, raxis_cc, zaxis_cs


def load_vmec_boundary(wout_path):
    """Load LCFS Fourier harmonics and magnetic axis from a VMEC wout NetCDF file."""
    import netCDF4
    with netCDF4.Dataset(wout_path, 'r') as ds:
        nfp = int(ds['nfp'][:])
        xm = np.asarray(ds['xm'][:], dtype=np.int32)
        xn = np.asarray(ds['xn'][:], dtype=np.int32)
        rmnc = np.asarray(ds['rmnc'][-1, :], dtype=np.float64)
        zmns = np.asarray(ds['zmns'][-1, :], dtype=np.float64)
        raxis_cc = np.asarray(ds['raxis_cc'][:], dtype=np.float64)
        zaxis_cs = np.asarray(ds['zaxis_cs'][:], dtype=np.float64)
    return nfp, xm, xn, rmnc, zmns, raxis_cc, zaxis_cs


def load_makegrid_coil_points(coils_path):
    """Read 3D filament vertices (device X, Y, Z [m]) from a MAKEGRID coils file."""
    pts = []
    with open(coils_path, 'r') as f:
        for line in f:
            s = line.strip()
            if not s or s[0] in ('#', '!'):
                continue
            tok = s.split()[0].lower()
            if tok.startswith('end'):
                break
            if tok.startswith(('periods', 'begin', 'mirror')):
                continue
            parts = s.split()
            if len(parts) < 4:
                continue
            try:
                x, y, z, cur = float(parts[0]), float(parts[1]), float(parts[2]), float(parts[3])
            except ValueError:
                continue
            if abs(cur) > 0.0:
                pts.append((x, y, z))
    return np.asarray(pts, dtype=np.float64)


def eval_axis(phi, nfp, raxis_cc, zaxis_cs):
    """Evaluate magnetic axis (R, Z) at toroidal angle phi [rad]."""
    n_idx = np.arange(len(raxis_cc), dtype=np.float64)
    r0 = float(np.sum(raxis_cc * np.cos(nfp * n_idx * phi)))
    z0 = float(np.sum(zaxis_cs * np.sin(-nfp * n_idx * phi)))
    return r0, z0


def compute_conformal_offset(nfp, xm, xn, rmnc, zmns, scale):
    """Find uniform outward-normal offset delta_n [m] matching sqrt(V_shell/V_LCFS) = scale."""
    if abs(scale - 1.0) < 1.0e-12:
        return 0.0
    nt, nph = 128, 32
    th = np.linspace(0.0, 2.0 * np.pi, nt, endpoint=False)
    ph = np.linspace(0.0, 2.0 * np.pi / float(nfp), nph, endpoint=False)
    th_g, ph_g = np.meshgrid(th, ph, indexing='ij')
    ang = xm[:, None, None] * th_g[None, :, :] - xn[:, None, None] * ph_g[None, :, :]
    r_g = np.sum(rmnc[:, None, None] * np.cos(ang), axis=0)
    z_g = np.sum(zmns[:, None, None] * np.sin(ang), axis=0)
    dr_dt = np.sum(-(xm * rmnc)[:, None, None] * np.sin(ang), axis=0)
    dz_dt = np.sum((xm * zmns)[:, None, None] * np.cos(ang), axis=0)
    sgn = 1.0 if dz_dt[0, 0] > 0.0 else -1.0
    nmag = np.hypot(dr_dt, dz_dt)
    nr = sgn * dz_dt / nmag
    nz = -sgn * dr_dt / nmag

    def tor_vol(r_arr, z_arr):
        vol = 0.0
        for j in range(nph):
            rj = r_arr[:, j]
            zj = z_arr[:, j]
            area = abs(0.5 * np.sum(rj * np.roll(zj, -1) - np.roll(rj, -1) * zj))
            vol += area * np.mean(rj)
        return vol

    v0 = tor_vol(r_g, z_g)
    target_v = (scale ** 2) * v0
    # Secant / bisection for exact conformal offset delta_n
    lo, hi = 0.0, 0.5
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        vm = tor_vol(r_g + mid * nr, z_g + mid * nz)
        if vm < target_v:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def get_bdy_curve_arclength(phi, nfp, xm, xn, rmnc, zmns, raxis_cc, zaxis_cs, delta_n=0.0, n_sample=2048):
    """Sample conformal normal-offset boundary uniformly in geometric arclength from outboard midplane."""
    th = np.linspace(0.0, 2.0 * np.pi, n_sample, endpoint=False)
    ang = xm[:, None] * th[None, :] - xn[:, None] * phi
    r_vals = np.sum(rmnc[:, None] * np.cos(ang), axis=0)
    z_vals = np.sum(zmns[:, None] * np.sin(ang), axis=0)
    if abs(delta_n) > 0.0:
        dr_dt = np.sum(-(xm * rmnc)[:, None] * np.sin(ang), axis=0)
        dz_dt = np.sum((xm * zmns)[:, None] * np.cos(ang), axis=0)
        signed_area = 0.5 * np.sum(r_vals * np.roll(z_vals, -1) - np.roll(r_vals, -1) * z_vals)
        sgn = 1.0 if signed_area > 0.0 else -1.0
        nmag = np.hypot(dr_dt, dz_dt)
        r_vals = r_vals + delta_n * (sgn * dz_dt / nmag)
        z_vals = z_vals + delta_n * (-sgn * dr_dt / nmag)
    # Enforce counter-clockwise orientation in (R, Z)
    signed_area = 0.5 * np.sum(r_vals * np.roll(z_vals, -1) - np.roll(r_vals, -1) * z_vals)
    if signed_area < 0.0:
        r_vals = r_vals[::-1]
        z_vals = z_vals[::-1]
    r0, z0 = eval_axis(phi, nfp, raxis_cc, zaxis_cs)
    alpha = np.arctan2(z_vals - z0, r_vals - r0)
    idx0 = 0
    r_start = r_vals[0]
    z_start = z_vals[0]
    for i in range(n_sample):
        i2 = (i + 1) % n_sample
        if alpha[i] <= 0.0 and alpha[i2] > 0.0 and (r_vals[i] > r0 or r_vals[i2] > r0):
            t_c = -alpha[i] / (alpha[i2] - alpha[i])
            r_start = r_vals[i] + t_c * (r_vals[i2] - r_vals[i])
            z_start = z_vals[i] + t_c * (z_vals[i2] - z_vals[i])
            idx0 = i2
            break
    r_ord = np.concatenate([[r_start], np.roll(r_vals, -idx0), [r_start]])
    z_ord = np.concatenate([[z_start], np.roll(z_vals, -idx0), [z_start]])
    ds_seg = np.hypot(np.diff(r_ord), np.diff(z_ord))
    s_cum = np.concatenate([[0.0], np.cumsum(ds_seg)])
    s_cum /= s_cum[-1]
    s_u = np.linspace(0.0, 1.0, n_sample, endpoint=False)
    r_u = np.interp(s_u, s_cum, r_ord)
    z_u = np.interp(s_u, s_cum, z_ord)
    return s_u, r_u, z_u


def eval_slice_smooth(u_pts, v_pts, phi, nfp, xm, xn, rmnc, zmns, raxis_cc, zaxis_cs, delta_n=0.0, p_shape=1.6):
    """Map unit-disk points (u, v) smoothly to (R, Z) at toroidal angle phi."""
    r0, z0 = eval_axis(phi, nfp, raxis_cc, zaxis_cs)
    s_u, r_u, z_u = get_bdy_curve_arclength(
        phi, nfp, xm, xn, rmnc, zmns, raxis_cc, zaxis_cs, delta_n=delta_n, n_sample=2048
    )
    psi = 2.0 * np.pi * s_u
    c1 = np.cos(psi)
    s1 = np.sin(psi)
    dr = r_u - r0
    dz = z_u - z0
    rc1 = 2.0 * np.mean(dr * c1)
    rs1 = 2.0 * np.mean(dr * s1)
    zc1 = 2.0 * np.mean(dz * c1)
    zs1 = 2.0 * np.mean(dz * s1)
    dr_hi = dr - (rc1 * c1 + rs1 * s1)
    dz_hi = dz - (zc1 * c1 + zs1 * s1)
    s_c = np.append(s_u, 1.0)
    drh_c = np.append(dr_hi, dr_hi[0])
    dzh_c = np.append(dz_hi, dz_hi[0])
    rho = np.hypot(u_pts, v_pts)
    ang = np.arctan2(v_pts, u_pts)
    s_mod = np.mod(ang / (2.0 * np.pi), 1.0)
    r_lin = rc1 * u_pts + rs1 * v_pts
    z_lin = zc1 * u_pts + zs1 * v_pts
    w = np.power(rho, p_shape)
    r_out = r0 + r_lin + w * np.interp(s_mod, s_c, drh_c)
    z_out = z0 + z_lin + w * np.interp(s_mod, s_c, dzh_c)
    return r_out, z_out


def build_ogrid_unit_disk(n_core, n_rad, r_core=0.40, sq_blend=0.35):
    """Construct a 2D O-grid on the unit disk with n_core x n_core core and n_rad rings."""
    nc1 = n_core + 1
    n_core_pts = nc1 * nc1
    n_perim = 4 * n_core
    n_pts = n_core_pts + n_rad * n_perim
    u_pts = np.zeros(n_pts, dtype=np.float64)
    v_pts = np.zeros(n_pts, dtype=np.float64)
    inv_sqrt2 = 1.0 / np.sqrt(2.0)
    for ix in range(nc1):
        sx = -1.0 + 2.0 * ix / float(n_core)
        for iy in range(nc1):
            sy = -1.0 + 2.0 * iy / float(n_core)
            uc = sx * np.sqrt(1.0 - 0.5 * sy * sy)
            vc = sy * np.sqrt(1.0 - 0.5 * sx * sx)
            us = sx * inv_sqrt2
            vs = sy * inv_sqrt2
            idx = ix * nc1 + iy
            u_pts[idx] = r_core * ((1.0 - sq_blend) * us + sq_blend * uc)
            v_pts[idx] = r_core * ((1.0 - sq_blend) * vs + sq_blend * vc)
    # Core perimeter in counter-clockwise order starting at outboard midplane
    half = n_core // 2
    perim_core = (
        [n_core * nc1 + iy for iy in range(half, n_core)]
        + [ix * nc1 + n_core for ix in range(n_core, 0, -1)]
        + [iy for iy in range(n_core, 0, -1)]
        + [ix * nc1 for ix in range(0, n_core)]
        + [n_core * nc1 + iy for iy in range(0, half)]
    )
    unif_ang = 2.0 * np.pi * np.arange(n_perim, dtype=np.float64) / float(n_perim)

    def ring_node(r_idx, j_idx):
        j_mod = j_idx % n_perim
        if r_idx == 0:
            return perim_core[j_mod]
        return n_core_pts + (r_idx - 1) * n_perim + j_mod

    for r_idx in range(1, n_rad + 1):
        t_r = float(r_idx) / float(n_rad)
        for j in range(n_perim):
            p0 = perim_core[j]
            u_pts[ring_node(r_idx, j)] = (1.0 - t_r) * u_pts[p0] + t_r * np.cos(unif_ang[j])
            v_pts[ring_node(r_idx, j)] = (1.0 - t_r) * v_pts[p0] + t_r * np.sin(unif_ang[j])

    # Quads ordered CW in (R, Z) (= CCW in (Z, R)) so +phi extrusion has det(J) > 0
    quads = []
    for ix in range(n_core):
        for iy in range(n_core):
            quads.append([ix * nc1 + iy, ix * nc1 + iy + 1, (ix + 1) * nc1 + iy + 1, (ix + 1) * nc1 + iy])
    for r_idx in range(1, n_rad + 1):
        for j in range(n_perim):
            quads.append([
                ring_node(r_idx - 1, j),
                ring_node(r_idx - 1, j + 1),
                ring_node(r_idx, j + 1),
                ring_node(r_idx, j),
            ])
    quads = np.asarray(quads, dtype=np.int32)
    bdy_nodes = np.asarray([ring_node(n_rad, j) for j in range(n_perim)], dtype=np.int32)
    return u_pts, v_pts, quads, bdy_nodes


def build_freeb_hex_mesh(nfp, xm, xn, rmnc, zmns, raxis_cc, zaxis_cs,
                         scale=1.38, n_core=4, n_rad=4, nphi=16, r_core=0.40, p_shape=1.6):
    """Build a curved-Q2 periodic hexahedral mesh for one stellarator field period."""
    delta_n = compute_conformal_offset(nfp, xm, xn, rmnc, zmns, scale)

    u_pts, v_pts, quads_s, bdy_s = build_ogrid_unit_disk(n_core, n_rad, r_core=r_core)
    n_pts_s = len(u_pts)
    n_cells_s = len(quads_s)
    bdy_set = set(bdy_s.tolist())

    def disk_mid(local_ids):
        um = float(np.mean(u_pts[local_ids]))
        vm = float(np.mean(v_pts[local_ids]))
        if all(int(i) in bdy_set for i in local_ids):
            rm = np.hypot(um, vm)
            um /= rm
            vm /= rm
        return um, vm

    # Collect unique 2D edges and quad centers on the reference slice
    edges_2d = []
    edge_2d_map = {}
    for q in quads_s:
        for m in range(4):
            a, b = int(q[m]), int(q[(m + 1) % 4])
            key = (min(a, b), max(a, b))
            if key not in edge_2d_map:
                edge_2d_map[key] = len(edges_2d)
                edges_2d.append(key)
    n_e2d = len(edges_2d)

    u_q = list(u_pts)
    v_q = list(v_pts)
    for a, b in edges_2d:
        um, vm = disk_mid([a, b])
        u_q.append(um)
        v_q.append(vm)
    for q in quads_s:
        um, vm = disk_mid(q.tolist())
        u_q.append(um)
        v_q.append(vm)
    u_q = np.asarray(u_q, dtype=np.float64)
    v_q = np.asarray(v_q, dtype=np.float64)

    phis = np.linspace(-np.pi / float(nfp), np.pi / float(nfp), nphi + 1)
    full_rz = []
    for k in range(nphi + 1):
        if k == nphi:
            # Exact periodicity copy of slice 0 (phi = -pi/nfp -> +pi/nfp)
            full_rz.append(full_rz[0])
        else:
            full_rz.append(
                eval_slice_smooth(
                    u_q, v_q, phis[k], nfp, xm, xn, rmnc, zmns, raxis_cc, zaxis_cs,
                    delta_n=delta_n, p_shape=p_shape
                )
            )
    half_rz = [
        eval_slice_smooth(
            u_q, v_q, 0.5 * (phis[k] + phis[k + 1]), nfp, xm, xn, rmnc, zmns, raxis_cc, zaxis_cs,
            delta_n=delta_n, p_shape=p_shape
        )
        for k in range(nphi)
    ]

    def rzphi_to_mesh(r_val, z_val, phi_val):
        return np.array([z_val, r_val * np.cos(phi_val), r_val * np.sin(phi_val)], dtype=np.float64)

    # Assemble linear vertices mesh/R in OFT coordinates (x, y, z)_mesh = (Z, X, Y)_device
    r_mesh = np.zeros(((nphi + 1) * n_pts_s, 3), dtype=np.float64)
    for k in range(nphi + 1):
        rk, zk = full_rz[k]
        c_ph = np.cos(phis[k])
        s_ph = np.sin(phis[k])
        sl = slice(k * n_pts_s, (k + 1) * n_pts_s)
        r_mesh[sl, 0] = zk[:n_pts_s]
        r_mesh[sl, 1] = rk[:n_pts_s] * c_ph
        r_mesh[sl, 2] = rk[:n_pts_s] * s_ph

    # Assemble hex connectivity mesh/LC (0-based)
    n_cells = nphi * n_cells_s
    lc = np.zeros((n_cells, 8), dtype=np.int32)
    for k in range(nphi):
        o0 = k * n_pts_s
        o1 = (k + 1) * n_pts_s
        lc[k * n_cells_s:(k + 1) * n_cells_s, :4] = quads_s + o0
        lc[k * n_cells_s:(k + 1) * n_cells_s, 4:] = quads_s + o1

    # Build unique 3D edges (LE), unique 3D faces (LF), and exact Q2 node coordinates (ho_R)
    le_list = []
    le_pts = []
    # 1) In-plane edges on slices k = 0..nphi
    for k in range(nphi + 1):
        rk, zk = full_rz[k]
        o = k * n_pts_s
        for ei, (a, b) in enumerate(edges_2d):
            le_list.append((o + a, o + b))
            le_pts.append(rzphi_to_mesh(rk[n_pts_s + ei], zk[n_pts_s + ei], phis[k]))
    # 2) Toroidal edges between slices k and k+1
    for k in range(nphi):
        rm, zm = half_rz[k]
        phm = 0.5 * (phis[k] + phis[k + 1])
        o0 = k * n_pts_s
        o1 = (k + 1) * n_pts_s
        for p in range(n_pts_s):
            le_list.append((o0 + p, o1 + p))
            le_pts.append(rzphi_to_mesh(rm[p], zm[p], phm))

    lf_list = []
    lf_pts = []
    # 1) In-plane quad faces on slices k = 0..nphi
    for k in range(nphi + 1):
        rk, zk = full_rz[k]
        o = k * n_pts_s
        for qi, q in enumerate(quads_s):
            lf_list.append((o + int(q[0]), o + int(q[1]), o + int(q[2]), o + int(q[3])))
            lf_pts.append(rzphi_to_mesh(rk[n_pts_s + n_e2d + qi], zk[n_pts_s + n_e2d + qi], phis[k]))
    # 2) Toroidal quad faces between slices k and k+1
    for k in range(nphi):
        rm, zm = half_rz[k]
        phm = 0.5 * (phis[k] + phis[k + 1])
        o0 = k * n_pts_s
        o1 = (k + 1) * n_pts_s
        for ei, (a, b) in enumerate(edges_2d):
            lf_list.append((o0 + a, o0 + b, o1 + b, o1 + a))
            lf_pts.append(rzphi_to_mesh(rm[n_pts_s + ei], zm[n_pts_s + ei], phm))

    # 3) Cell centers matching LC order
    lc_pts = []
    for k in range(nphi):
        rm, zm = half_rz[k]
        phm = 0.5 * (phis[k] + phis[k + 1])
        for qi in range(n_cells_s):
            lc_pts.append(rzphi_to_mesh(rm[n_pts_s + n_e2d + qi], zm[n_pts_s + n_e2d + qi], phm))

    le = np.asarray(le_list, dtype=np.int32)
    lf = np.asarray(lf_list, dtype=np.int32)
    ho_r = np.vstack([np.asarray(le_pts, dtype=np.float64),
                      np.asarray(lf_pts, dtype=np.float64),
                      np.asarray(lc_pts, dtype=np.float64)])

    # Periodic point pairs (copy on slice nphi, parent on slice 0), 0-based with copy > parent
    periodic_pairs = np.column_stack([
        nphi * n_pts_s + np.arange(n_pts_s, dtype=np.int32),
        np.arange(n_pts_s, dtype=np.int32),
    ])

    # Extract outer boundary surface points (in device X, Y, Z) and radial boundary spacing
    bdy_xyz_dev = []
    bdy_hr = []
    n_perim = len(bdy_s)
    for k in range(nphi):
        rk, zk = full_rz[k]
        c_ph, s_ph = np.cos(phis[k]), np.sin(phis[k])
        for j in range(n_perim):
            a = int(bdy_s[j])
            b = int(n_pts_s - 2 * n_perim + j) if n_rad >= 2 else a
            bdy_hr.append(float(np.hypot(rk[a] - rk[b], zk[a] - zk[b])))
            bdy_xyz_dev.append((rk[a] * c_ph, rk[a] * s_ph, zk[a]))
    # Also include half-slice boundary face centers for tighter clearance sampling
    for k in range(nphi):
        rm, zm = half_rz[k]
        phm = 0.5 * (phis[k] + phis[k + 1])
        c_ph, s_ph = np.cos(phm), np.sin(phm)
        for j in range(n_perim):
            a = int(bdy_s[j])
            bdy_xyz_dev.append((rm[a] * c_ph, rm[a] * s_ph, zm[a]))

    meta = {
        'delta_n': float(delta_n),
        'n_pts_slice': n_pts_s,
        'n_cells_slice': n_cells_s,
        'bdy_xyz_dev': np.asarray(bdy_xyz_dev, dtype=np.float64),
        'bdy_hr_mean': float(np.mean(bdy_hr)),
        'bdy_hr_max': float(np.max(bdy_hr)),
    }
    return r_mesh, lc, le, lf, ho_r, periodic_pairs, meta


def verify_q2_jacobians(r_mesh, lc, le, lf, ho_r):
    """Verify positive 27-node Q2 Jacobian determinant at all 3x3x3 Gauss points of every hex."""
    ne = len(le)
    nf = len(lf)
    edge_map = {}
    for i in range(ne):
        u, v = int(le[i, 0]), int(le[i, 1])
        edge_map[(min(u, v), max(u, v))] = ho_r[i]
    face_map = {}
    for i in range(nf):
        key = tuple(sorted(int(x) for x in lf[i]))
        face_map[key] = ho_r[ne + i]

    hex_ed = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 5), (2, 6), (3, 7), (4, 5), (5, 6), (6, 7), (7, 4)]
    hex_fc = [(0, 1, 2, 3), (0, 4, 5, 1), (1, 5, 6, 2), (2, 6, 7, 3), (0, 3, 7, 4), (4, 7, 6, 5)]
    v_ijk = [(0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0), (0, 0, 2), (2, 0, 2), (2, 2, 2), (0, 2, 2)]
    e_ijk = [(1, 0, 0), (2, 1, 0), (1, 2, 0), (0, 1, 0), (0, 0, 1), (2, 0, 1),
             (2, 2, 1), (0, 2, 1), (1, 0, 2), (2, 1, 2), (1, 2, 2), (0, 1, 2)]
    f_ijk = [(1, 1, 0), (1, 0, 1), (2, 1, 1), (1, 2, 1), (0, 1, 1), (1, 1, 2)]

    g1, _ = np.polynomial.legendre.leggauss(3)
    g1 = 0.5 * (g1 + 1.0)
    l_tab = [np.array([(1.0 - x) * (1.0 - 2.0 * x), 4.0 * x * (1.0 - x), x * (2.0 * x - 1.0)]) for x in g1]
    dl_tab = [np.array([4.0 * x - 3.0, 4.0 - 8.0 * x, 4.0 * x - 1.0]) for x in g1]

    min_j = 1.0e30
    max_j = -1.0e30
    n_neg = 0
    for cid in range(len(lc)):
        c = lc[cid]
        p_grid = np.zeros((3, 3, 3, 3), dtype=np.float64)
        for m, (ii, jj, kk) in enumerate(v_ijk):
            p_grid[ii, jj, kk] = r_mesh[c[m]]
        for m, (e0, e1) in enumerate(hex_ed):
            u, v = int(c[e0]), int(c[e1])
            p_grid[e_ijk[m]] = edge_map[(min(u, v), max(u, v))]
        for m, fverts in enumerate(hex_fc):
            key = tuple(sorted(int(c[fv]) for fv in fverts))
            p_grid[f_ijk[m]] = face_map[key]
        p_grid[1, 1, 1] = ho_r[ne + nf + cid]
        c_min = 1.0e30
        for ix in range(3):
            lx, dlx = l_tab[ix], dl_tab[ix]
            for iy in range(3):
                ly, dly = l_tab[iy], dl_tab[iy]
                for iz in range(3):
                    lz, dlz = l_tab[iz], dl_tab[iz]
                    dx = np.einsum('i,j,k,ijkl->l', dlx, ly, lz, p_grid)
                    dy = np.einsum('i,j,k,ijkl->l', lx, dly, lz, p_grid)
                    dz = np.einsum('i,j,k,ijkl->l', lx, ly, dlz, p_grid)
                    det = float(np.dot(np.cross(dx, dy), dz))
                    if det < c_min:
                        c_min = det
                    if det > max_j:
                        max_j = det
        if c_min < min_j:
            min_j = c_min
        if c_min <= 0.0:
            n_neg += 1
    return min_j, max_j, n_neg


def write_oft_native_hex_mesh(filename, r_mesh, lc, le, lf, ho_r, periodic_pairs):
    """Write curved-Q2 periodic hexahedral mesh in OFT native HDF5 format."""
    reg = np.ones((lc.shape[0],), dtype=np.int32)
    with h5py.File(filename, 'w') as h5f:
        h5f.create_dataset('mesh/R', data=r_mesh, dtype='f8')
        dset_lc = h5f.create_dataset('mesh/LC', data=lc + 1, dtype='i4')
        dset_lc.attrs['TYPE'] = np.bytes_('hex')
        h5f.create_dataset('mesh/REG', data=reg, dtype='i4')
        h5f.create_dataset('mesh/ho_info/R', data=ho_r, dtype='f8')
        h5f.create_dataset('mesh/ho_info/LE', data=le + 1, dtype='i4')
        h5f.create_dataset('mesh/ho_info/LF', data=lf + 1, dtype='i4')
        h5f.create_dataset('mesh/periodicity/PAIRS', data=periodic_pairs + 1, dtype='i4')


def main():
    parser = argparse.ArgumentParser(
        description='Generate curved-Q2 periodic hexahedral free-boundary mesh for W7-X EIM.'
    )
    parser.add_argument(
        '--output', '-o', default='w7x_eim_freeb_hex.h5',
        help='Output OFT native HDF5 mesh path (default: w7x_eim_freeb_hex.h5)'
    )
    parser.add_argument(
        '--wout', default=None,
        help='Optional VMEC wout_*.nc file (default: use embedded W7-X EIM LCFS harmonics)'
    )
    parser.add_argument(
        '--coils', default=None,
        help='Optional MAKEGRID coils file to report minimum outer-shell coil clearance'
    )
    parser.add_argument(
        '--scale', type=float, default=1.38,
        help='Radial expansion factor for m >= 1 boundary harmonics (default: 1.38)'
    )
    parser.add_argument('--n-core', type=int, default=4, help='O-grid core cells per side (default: 4)')
    parser.add_argument('--n-rad', type=int, default=4, help='O-grid outer radial rings (default: 4)')
    parser.add_argument('--nphi', type=int, default=16, help='Toroidal cells per field period (default: 16)')
    parser.add_argument('--r-core', type=float, default=0.40, help='Core half-width in unit disk (default: 0.40)')
    parser.add_argument('--p-shape', type=float, default=1.6, help='Radial shaping exponent (default: 1.6)')
    parser.add_argument('--skip-verify', action='store_true', help='Skip 27-node Q2 Jacobian verification')
    args = parser.parse_args()

    if args.wout is not None:
        nfp, xm, xn, rmnc, zmns, raxis_cc, zaxis_cs = load_vmec_boundary(args.wout)
        source_desc = args.wout
    else:
        nfp, xm, xn, rmnc, zmns, raxis_cc, zaxis_cs = default_w7x_eim_boundary()
        source_desc = 'embedded W7-X EIM LCFS'

    r_mesh, lc, le, lf, ho_r, periodic_pairs, meta = build_freeb_hex_mesh(
        nfp, xm, xn, rmnc, zmns, raxis_cc, zaxis_cs,
        scale=args.scale, n_core=args.n_core, n_rad=args.n_rad,
        nphi=args.nphi, r_core=args.r_core, p_shape=args.p_shape
    )

    if not args.skip_verify:
        min_j, max_j, n_neg = verify_q2_jacobians(r_mesh, lc, le, lf, ho_r)
        print('Q2 Jacobian check (3x3x3 Gauss): min={:.6e}, max={:.6e}, ratio={:.2f}, neg_cells={}'.format(
            min_j, max_j, max_j / max(min_j, 1.0e-30), n_neg
        ))
        if n_neg > 0:
            raise RuntimeError('Generated mesh has {} cells with non-positive Q2 Jacobian!'.format(n_neg))

    write_oft_native_hex_mesh(args.output, r_mesh, lc, le, lf, ho_r, periodic_pairs)
    sz = os.path.getsize(args.output)
    print('Wrote {} ({:.1f} KB) from {} (scale={:.3f}x, conformal offset={:.4f} m)'.format(
        args.output, sz / 1024.0, source_desc, args.scale, meta['delta_n']
    ))
    print('  nfp={}, cells={} ({}/slice x {} slices), vertices={}, ho_nodes={} (LE={}, LF={}, LC={}), pairs={}'.format(
        nfp, len(lc), meta['n_cells_slice'], args.nphi, len(r_mesh), len(ho_r), len(le), len(lf), len(lc), len(periodic_pairs)
    ))
    print('  Boundary radial thickness h_r: mean={:.4f} m, max={:.4f} m'.format(
        meta['bdy_hr_mean'], meta['bdy_hr_max']
    ))

    if args.coils is not None:
        coil_pts = load_makegrid_coil_points(args.coils)
        bdy_pts = meta['bdy_xyz_dev']
        min_dist = 1.0e30
        for i0 in range(0, len(bdy_pts), 64):
            chunk = bdy_pts[i0:i0 + 64]
            d = float(np.linalg.norm(chunk[:, None, :] - coil_pts[None, :, :], axis=2).min())
            if d < min_dist:
                min_dist = d
        print('  Min coil clearance vs {}: {:.4f} m ({:.2f} x h_r_mean)'.format(
            args.coils, min_dist, min_dist / max(meta['bdy_hr_mean'], 1.0e-12)
        ))


if __name__ == '__main__':
    main()
