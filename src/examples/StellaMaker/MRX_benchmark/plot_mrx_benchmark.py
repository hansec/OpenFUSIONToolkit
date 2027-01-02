#!/usr/bin/env python3
# SPDX-License-Identifier: LGPL-3.0-only
"""Lightweight post-processing script for StellaMaker_MRX outputs.

Plots the phi=0 Poincare section colored by pressure, the rotational transform
|iota(s_psi)|, and the outboard midplane pressure and marker T profiles.
"""
import argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    ap = argparse.ArgumentParser(description="Plot StellaMaker_MRX Poincare, iota, and pressure profiles.")
    ap.add_argument("prefix", help="Output prefix (e.g., w7x_eim_b10 or li383_tr)")
    ap.add_argument("--out", default=None, help="Output PNG path (default: <prefix>_summary.png)")
    ap.add_argument("--r-lcfs", type=float, default=None,
                    help="Outboard LCFS major radius R_LCFS [m] for rho_LCFS normalization")
    ap.add_argument("--s-lcfs", type=float, default=None,
                    help="LCFS toroidal flux fraction Phi_LCFS/Phi_tot for s_psi normalization")
    args = ap.parse_args()

    pref = Path(args.prefix)
    po_p_path = Path(f"{pref}_poinc_p.dat")
    prof_path = Path(f"{pref}_prof.dat")
    mid_path = Path(f"{pref}_midplane_p.dat")

    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.2), gridspec_kw={"wspace": 0.28})

    # (a) phi = 0 Poincare section colored by normalized pressure
    ax = axes[0]
    if po_p_path.exists():
        arr = np.loadtxt(po_p_path)
        m = arr[:, 1] == 1
        R, Z, P = arr[m, 2], arr[m, 3], arr[m, 4]
        p0 = max(float(np.max(P)), 1e-30)
        sc = ax.scatter(R, Z, c=np.clip(P / p0, 0.0, 1.0), cmap="viridis", s=0.45, alpha=0.85, rasterized=True)
        fig.colorbar(sc, ax=ax, label=r"$p / p_0$")
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel(r"$R$ [m]")
    ax.set_ylabel(r"$Z$ [m]")
    ax.set_title(r"(a) StellaMaker $\phi=0$ Poincare")

    # (b) Rotational transform |iota(s_psi)|
    ax = axes[1]
    if prof_path.exists():
        pr = np.loadtxt(prof_path)
        psi_t = np.abs(pr[:, 2])
        phi_tot = max(float(psi_t[-1]), 1e-30)
        if args.s_lcfs is not None and 0.0 < args.s_lcfs < 0.9999:
            phi_ref = float(args.s_lcfs) * phi_tot
        else:
            phi_ref = phi_tot
        s_psi = psi_t / max(phi_ref, 1e-30)
        ax.plot(s_psi, np.abs(pr[:, 4]), "-", lw=1.8, color="#1f77b4", label=r"StellaMaker $|\iota|$")
        if float(np.max(s_psi)) > 1.02:
            ax.axvline(1.0, color="0.35", linestyle="--", lw=1.2, label="LCFS")
        ax.legend(loc="best")
    ax.set_xlabel(r"Normalized toroidal flux $s_\psi = \Phi / \Phi_{\mathrm{LCFS}}$")
    ax.set_ylabel(r"Rotational transform $|\iota|$")
    ax.grid(True, alpha=0.3)
    ax.set_title(r"(b) Rotational transform")

    # (c) Midplane pressure p(rho_LCFS) and raw marker T(rho_LCFS)
    ax = axes[2]
    if mid_path.exists():
        mid = np.loadtxt(mid_path)
        ins = mid[:, 2] > 0.5
        R_ch, p_ch, T_ch = mid[ins, 0], mid[ins, 6], mid[ins, 7]
        R_ax = float(R_ch[int(np.argmax(T_ch))])
        if args.r_lcfs is not None and args.r_lcfs > R_ax:
            R_ed = float(args.r_lcfs)
        else:
            R_ed = float(np.max(R_ch))
        ob = R_ch >= R_ax
        rho = (R_ch[ob] - R_ax) / max(R_ed - R_ax, 1e-6)
        ax.plot(rho, p_ch[ob] / max(float(np.max(p_ch)), 1e-30), "-", lw=1.8, color="#1f77b4", label=r"$p/p_0$")
        ax.plot(rho, T_ch[ob] / max(float(np.max(T_ch)), 1e-30), "--", lw=1.5, color="#d62728", label=r"$T/T_0$")
        if float(np.max(rho)) > 1.02:
            ax.axvline(1.0, color="0.35", linestyle="--", lw=1.2, label="LCFS")
        ax.legend(loc="best")
    ax.set_xlabel(r"Normalized outboard radius $\rho_{\mathrm{LCFS}}$")
    ax.set_ylabel(r"Normalized profile")
    ax.grid(True, alpha=0.3)
    ax.set_title(r"(c) Midplane pressure & marker $T$")

    out_png = Path(args.out) if args.out else Path(f"{pref}_summary.png")
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.04)
    print(f"Saved {out_png}")
    plt.close(fig)


if __name__ == "__main__":
    main()
