#!/usr/bin/env python3
"""Evaluate 3D VMEC equilibrium field B_VMEC(R, phi, Z) from wout_*.nc onto a
periodic cylindrical (nr, nz, nphi) grid over one field period [0, 2*pi/nfp)
for exact divergence-free L2 projection via StellaMaker's `vmec_init_file`.

Handles the magnetic axis cleanly (averaging the innermost half-mesh surface
at s=0 to avoid 1/sqrt(s) polar singularities) and smoothly extrapolates a
thin ghost halo outside s=1 so quadrature points on curved Q2 hex boundaries
interpolate cleanly with zero boundary clipping.
"""
import argparse
from pathlib import Path
import struct
import netCDF4
import numpy as np
from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator


def eval_vmec_slice(ds_data, phi_val, nth=128):
    """Evaluate exact (R, Z, BR, Bphi, BZ) on all half-mesh surfaces + axis + ghost halo at phi=phi_val."""
    xm = ds_data["xm"]
    xn = ds_data["xn"]
    xm_nyq = ds_data["xm_nyq"]
    xn_nyq = ds_data["xn_nyq"]
    rmnc = ds_data["rmnc"]
    zmns = ds_data["zmns"]
    bsupu = ds_data["bsupu"]
    bsupv = ds_data["bsupv"]
    ns = rmnc.shape[0]

    th = np.linspace(0.0, 2.0 * np.pi, nth, endpoint=False)
    ang = xm[:, None] * th[None, :] - xn[:, None] * phi_val
    cos_a = np.cos(ang)
    sin_a = np.sin(ang)

    ang_n = xm_nyq[:, None] * th[None, :] - xn_nyq[:, None] * phi_val
    cos_n = np.cos(ang_n)

    # Half-mesh radial positions & derivatives (average adjacent full-mesh points js-1, js)
    rmnc_h = 0.5 * (rmnc[:-1, :] + rmnc[1:, :])  # (ns-1, mn)
    zmns_h = 0.5 * (zmns[:-1, :] + zmns[1:, :])

    R_h = rmnc_h @ cos_a                           # (ns-1, nth)
    Z_h = zmns_h @ sin_a
    dR_dth = -(rmnc_h * xm[None, :]) @ sin_a
    dZ_dth = (zmns_h * xm[None, :]) @ cos_a
    dR_dph = (rmnc_h * xn[None, :]) @ sin_a
    dZ_dph = -(zmns_h * xn[None, :]) @ cos_a

    # Contravariant B^theta and B^phi on half-mesh (index 1..ns-1 in VMEC wout)
    Bu_h = bsupu[1:, :] @ cos_n
    Bv_h = bsupv[1:, :] @ cos_n

    BR_h = Bu_h * dR_dth + Bv_h * dR_dph
    Bp_h = R_h * Bv_h
    BZ_h = Bu_h * dZ_dth + Bv_h * dZ_dph

    # Exact magnetic axis (s = 0): smooth Cartesian average of innermost half-mesh ring
    R_ax = float(np.sum(rmnc[0, :] * np.cos(-xn * phi_val)))
    Z_ax = float(np.sum(zmns[0, :] * np.sin(-xn * phi_val)))
    # Linear extrapolation from js=1,2 to s=0 for B at the axis (radial average removes m>=1)
    BR_ax = float(1.5 * np.mean(BR_h[0, :]) - 0.5 * np.mean(BR_h[1, :]))
    Bp_ax = float(1.5 * np.mean(Bp_h[0, :]) - 0.5 * np.mean(Bp_h[1, :]))
    BZ_ax = float(1.5 * np.mean(BZ_h[0, :]) - 0.5 * np.mean(BZ_h[1, :]))

    # Exact boundary s = 1.0 + smooth ghost rings at ds = +0.06, +0.15 for curved hex boundary quadrature
    R_b = rmnc[-1, :] @ cos_a
    Z_b = zmns[-1, :] @ sin_a
    dR_ds = (R_h[-1, :] - R_h[-2, :]) * (ns - 1)
    dZ_ds = (Z_h[-1, :] - Z_h[-2, :]) * (ns - 1)
    dBR_ds = (BR_h[-1, :] - BR_h[-2, :]) * (ns - 1)
    dBp_ds = (Bp_h[-1, :] - Bp_h[-2, :]) * (ns - 1)
    dBZ_ds = (BZ_h[-1, :] - BZ_h[-2, :]) * (ns - 1)

    ds_half = 0.5 / (ns - 1)
    ghost_ds = [ds_half, ds_half + 0.06, ds_half + 0.16]
    R_ext = [R_h]
    Z_ext = [Z_h]
    BR_ext = [BR_h]
    Bp_ext = [Bp_h]
    BZ_ext = [BZ_h]
    for dsv in ghost_ds:
        if dsv == ds_half:
            R_ext.append(R_b[None, :])
            Z_ext.append(Z_b[None, :])
        else:
            R_ext.append((R_h[-1, :] + dsv * dR_ds)[None, :])
            Z_ext.append((Z_h[-1, :] + dsv * dZ_ds)[None, :])
        BR_ext.append((BR_h[-1, :] + dsv * dBR_ds)[None, :])
        Bp_ext.append((Bp_h[-1, :] + dsv * dBp_ds)[None, :])
        BZ_ext.append((BZ_h[-1, :] + dsv * dBZ_ds)[None, :])

    pts_R = np.concatenate([[R_ax], np.vstack(R_ext).ravel()])
    pts_Z = np.concatenate([[Z_ax], np.vstack(Z_ext).ravel()])
    val_BR = np.concatenate([[BR_ax], np.vstack(BR_ext).ravel()])
    val_Bp = np.concatenate([[Bp_ax], np.vstack(Bp_ext).ravel()])
    val_BZ = np.concatenate([[BZ_ax], np.vstack(BZ_ext).ravel()])
    return pts_R, pts_Z, val_BR, val_Bp, val_BZ, (R_h, Z_h, BR_h, Bp_h, BZ_h)


def build_vmec_b3d(wout_path: Path, out_path: Path, nr: int = 96, nz: int = 96, nphi: int = 48, nth: int = 128):
    with netCDF4.Dataset(wout_path) as ds:
        nfp = int(ds["nfp"][:])
        ds_data = dict(
            xm=np.asarray(ds["xm"][:], dtype=np.float64),
            xn=np.asarray(ds["xn"][:], dtype=np.float64),
            xm_nyq=np.asarray(ds["xm_nyq"][:], dtype=np.float64),
            xn_nyq=np.asarray(ds["xn_nyq"][:], dtype=np.float64),
            rmnc=np.asarray(ds["rmnc"][:], dtype=np.float64),
            zmns=np.asarray(ds["zmns"][:], dtype=np.float64),
            bsupu=np.asarray(ds["bsupumnc"][:], dtype=np.float64),
            bsupv=np.asarray(ds["bsupvmnc"][:], dtype=np.float64),
        )
        phi_edge = float(ds["phi"][-1])

    # Determine global bounding box over full period with small margin
    phis = np.linspace(0.0, 2.0 * np.pi / nfp, nphi, endpoint=False)
    th_b = np.linspace(0.0, 2.0 * np.pi, 128, endpoint=False)
    R_lo, R_hi, Z_lo, Z_hi = 1e9, -1e9, 1e9, -1e9
    for ph in phis:
        ang = ds_data["xm"][:, None] * th_b[None, :] - ds_data["xn"][:, None] * ph
        Rb = ds_data["rmnc"][-1, :] @ np.cos(ang)
        Zb = ds_data["zmns"][-1, :] @ np.sin(ang)
        R_lo = min(R_lo, float(np.min(Rb)))
        R_hi = max(R_hi, float(np.max(Rb)))
        Z_lo = min(Z_lo, float(np.min(Zb)))
        Z_hi = max(Z_hi, float(np.max(Zb)))
    pad_R = 0.06 * (R_hi - R_lo)
    pad_Z = 0.06 * (Z_hi - Z_lo)
    R_min, R_max = R_lo - pad_R, R_hi + pad_R
    Z_min, Z_max = Z_lo - pad_Z, Z_hi + pad_Z

    Rs = np.linspace(R_min, R_max, nr)
    Zs = np.linspace(Z_min, Z_max, nz)
    RR, ZZ = np.meshgrid(Rs, Zs, indexing="ij")  # (nr, nz)
    query = np.column_stack([RR.ravel(), ZZ.ravel()])

    BR_g = np.zeros((nr, nz, nphi), dtype=np.float64)
    Bp_g = np.zeros((nr, nz, nphi), dtype=np.float64)
    BZ_g = np.zeros((nr, nz, nphi), dtype=np.float64)

    err_num, err_den = 0.0, 0.0
    for k, ph in enumerate(phis):
        pR, pZ, vBR, vBp, vBZ, exact_h = eval_vmec_slice(ds_data, ph, nth=nth)
        pts = np.column_stack([pR, pZ])
        vals = np.column_stack([vBR, vBp, vBZ])
        lin = LinearNDInterpolator(pts, vals, fill_value=np.nan)
        out = lin(query)
        bad = ~np.isfinite(out[:, 0])
        if np.any(bad):
            nn = NearestNDInterpolator(pts, vals)
            out[bad] = nn(query[bad])
        BR_g[:, :, k] = out[:, 0].reshape(nr, nz)
        Bp_g[:, :, k] = out[:, 1].reshape(nr, nz)
        BZ_g[:, :, k] = out[:, 2].reshape(nr, nz)

        # Spot-check bilinear accuracy on interior half-mesh points at k=0 and k=nphi//2
        if k in (0, nphi // 2):
            R_h, Z_h, BR_h, Bp_h, BZ_h = exact_h
            # Subsample interior points
            rq = R_h[2:-2:3, ::4].ravel()
            zq = Z_h[2:-2:3, ::4].ravel()
            fr = (rq - R_min) / (R_max - R_min) * (nr - 1)
            fz = (zq - Z_min) / (Z_max - Z_min) * (nz - 1)
            ir = np.clip(fr.astype(int), 0, nr - 2)
            iz = np.clip(fz.astype(int), 0, nz - 2)
            wr = fr - ir
            wz = fz - iz
            for g_arr, ex_arr in [(BR_g[:, :, k], BR_h[2:-2:3, ::4].ravel()),
                                  (Bp_g[:, :, k], Bp_h[2:-2:3, ::4].ravel()),
                                  (BZ_g[:, :, k], BZ_h[2:-2:3, ::4].ravel())]:
                iv = ((1 - wr) * (1 - wz) * g_arr[ir, iz]
                      + wr * (1 - wz) * g_arr[ir + 1, iz]
                      + (1 - wr) * wz * g_arr[ir, iz + 1]
                      + wr * wz * g_arr[ir + 1, iz + 1])
                err_num += float(np.sum((iv - ex_arr) ** 2))
                err_den += float(np.sum(ex_arr ** 2))

    rel_interp_err = np.sqrt(err_num / max(err_den, 1e-30))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "wb") as f:
        f.write(struct.pack("<4i4d", nfp, nr, nz, nphi, R_min, R_max, Z_min, Z_max))
        # Write in Fortran column-major order (ir fastest, then iz, then iphi)
        f.write(np.asfortranarray(BR_g, dtype="<f8").tobytes(order="F"))
        f.write(np.asfortranarray(Bp_g, dtype="<f8").tobytes(order="F"))
        f.write(np.asfortranarray(BZ_g, dtype="<f8").tobytes(order="F"))

    print(
        f"Wrote {out_path} ({out_path.stat().st_size / 1048576:.2f} MiB): "
        f"nfp={nfp}, grid=({nr}x{nz}x{nphi}), R=[{R_min:.4f},{R_max:.4f}], Z=[{Z_min:.4f},{Z_max:.4f}], "
        f"phi_edge={phi_edge:.5f} Wb, grid_interp_rel_err={rel_interp_err:.3e}",
        flush=True,
    )
    return rel_interp_err


def main():
    ap = argparse.ArgumentParser(description="Build 3D VMEC B-field binary grid for StellaMaker vmec_init_file.")
    ap.add_argument("wout", type=Path, help="Input VMEC wout_*.nc file")
    ap.add_argument("out", type=Path, help="Output binary grid file (*.bin)")
    ap.add_argument("--nr", type=int, default=96)
    ap.add_argument("--nz", type=int, default=96)
    ap.add_argument("--nphi", type=int, default=48)
    ap.add_argument("--nth", type=int, default=128)
    args = ap.parse_args()
    build_vmec_b3d(args.wout, args.out, nr=args.nr, nz=args.nz, nphi=args.nphi, nth=args.nth)


if __name__ == "__main__":
    main()
