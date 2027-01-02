#!/usr/bin/env python3
# SPDX-License-Identifier: LGPL-3.0-only
"""Multi-stage recipe runner and guardrail wrapper for StellaMaker 3D equilibria.

Formalizes the operational recipes distilled from StellaMaker fixed-boundary,
free-boundary, island/stochastic-flattening, and VMEC warm-start campaigns so
that multi-run workflows are reproducible and protected against common pitfalls
(BLAS thread oversubscription, accidental LU refactorization via ser_factor,
reset_V=T velocity resets, stiff cold-starts at high chi_par/chi_perp, and
mesh curvature stripping).

Supports both `StellaMaker_MRX` (`&stellamaker_options`) and `MUG_ncsx_equil`
(`&ncsx_equil_options`) executables using Python 3.7+ standard library only.
"""

import argparse
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path


def detect_namelist_group(text):
    """Detect whether input uses stellamaker_options or ncsx_equil_options."""
    if re.search(r"^\s*&stellamaker_options\b", text, re.IGNORECASE | re.MULTILINE):
        return "stellamaker_options"
    if re.search(r"^\s*&ncsx_equil_options\b", text, re.IGNORECASE | re.MULTILINE):
        return "ncsx_equil_options"
    raise ValueError(
        "Input file must contain &stellamaker_options or &ncsx_equil_options"
    )


def format_f90_value(val):
    """Format a Python scalar as a Fortran namelist literal."""
    if isinstance(val, bool):
        return "T" if val else "F"
    if isinstance(val, int):
        return str(val)
    if isinstance(val, float):
        if val == 0.0:
            return "0.0"
        if abs(val) < 1e-3 or abs(val) >= 1e5:
            return "{:.4e}".format(val)
        return "{:g}".format(val)
    if isinstance(val, str):
        stripped = val.strip()
        if (stripped.startswith("'") and stripped.endswith("'")) or (
            stripped.startswith('"') and stripped.endswith('"')
        ):
            return stripped
        return "'{}'".format(val)
    raise TypeError("Unsupported namelist value type: {}".format(type(val)))


def patch_namelist(text, group, updates):
    """Update or insert key=value entries inside a named Fortran namelist block."""
    pattern = re.compile(
        r"(^\s*&" + re.escape(group) + r"\b)(.*?)(^\s*/\s*$)",
        re.IGNORECASE | re.MULTILINE | re.DOTALL,
    )
    match = pattern.search(text)
    if not match:
        raise ValueError("Namelist &{} not found in input file".format(group))

    header, body, footer = match.group(1), match.group(2), match.group(3)
    lines = body.splitlines()

    for key, val in updates.items():
        fval = format_f90_value(val)
        key_re = re.compile(r"^(\s*" + re.escape(key) + r"\s*=\s*)([^!\n]*)(.*)$", re.IGNORECASE)
        replaced = False
        for i, line in enumerate(lines):
            m = key_re.match(line)
            if m:
                lines[i] = "{}{}{}".format(m.group(1), fval, m.group(3))
                replaced = True
                break
        if not replaced:
            lines.append(" {}={}".format(key, fval))

    new_body = "\n".join(lines)
    if not new_body.endswith("\n"):
        new_body += "\n"
    return text[: match.start()] + header + new_body + footer + text[match.end() :]


def get_namelist_value(text, group, key, default=None):
    """Read a raw string value from a Fortran namelist block."""
    pattern = re.compile(
        r"^\s*&" + re.escape(group) + r"\b(.*?)^\s*/\s*$",
        re.IGNORECASE | re.MULTILINE | re.DOTALL,
    )
    match = pattern.search(text)
    if not match:
        return default
    key_re = re.compile(r"^\s*" + re.escape(key) + r"\s*=\s*([^!\n]+)", re.IGNORECASE | re.MULTILINE)
    m = key_re.search(match.group(1))
    if not m:
        return default
    return m.group(1).strip().strip("'\"")


def build_xml(mode, package="strumpack", precision="fp64", row_perm=False, sv_scale=1.0):
    """Generate an OFT XML preconditioner file matching the exact StellaMaker schema."""
    rp = "T" if row_perm else "F"
    sp_line = "        <single_prec>T</single_prec>\n" if (precision == "fp32" and package == "strumpack") else ""
    sp_mono = "      <single_prec>T</single_prec>\n" if (precision == "fp32" and package == "strumpack") else ""
    strumpack_bs = (
        "        <strumpack>\n"
        "          <comp_type>none</comp_type>\n"
        "        </strumpack>\n"
        if package == "strumpack"
        else ""
    )
    strumpack_mono = (
        "      <strumpack>\n"
        "        <comp_type>none</comp_type>\n"
        "      </strumpack>\n"
        if package == "strumpack"
        else ""
    )

    if mode == "block_schur":
        block = (
            "        <solver type=\"lu\">\n"
            "          <package>{pkg}</package>\n"
            "          <row_perm>{rp}</row_perm>\n"
            "{sp}{st}"
            "        </solver>\n"
        ).format(pkg=package, rp=rp, sp=sp_line, st=strumpack_bs)
        return (
            "<oft>\n"
            "  <xmhd>\n"
            "    <pre type=\"block_schur\">\n"
            "      <schur_type>lower</schur_type>\n"
            "      <sv_scale>{sv}</sv_scale>\n"
            "      <b_pre>\n"
            "{blk}"
            "      </b_pre>\n"
            "      <v_pre>\n"
            "{blk}"
            "      </v_pre>\n"
            "    </pre>\n"
            "  </xmhd>\n"
            "</oft>\n"
        ).format(sv=sv_scale, blk=block)

    if mode == "monolithic":
        return (
            "<oft>\n"
            "  <xmhd>\n"
            "    <pre type=\"lu\">\n"
            "      <package>{pkg}</package>\n"
            "      <row_perm>{rp}</row_perm>\n"
            "{sp}{st}"
            "    </pre>\n"
            "  </xmhd>\n"
            "</oft>\n"
        ).format(pkg=package, rp=rp, sp=sp_mono, st=strumpack_mono)

    raise ValueError("Unknown XML preconditioner mode: {}".format(mode))


def choose_default_threads(order, mode):
    """Choose platform-aware OpenMP thread count avoiding Darwin libgomp oversubscription."""
    ncpu = os.cpu_count() or 4
    if platform.system() == "Darwin":
        # On Apple Silicon, Darwin GNU libgomp uses pthread_mutex/cond syscalls for
        # STRUMPACK's fine-grained task triangular solves; 8-12 threads avoids severe
        # sys-time contention on Block-Schur and moderate-size monolithic solves.
        if mode == "block_schur" or order <= 2:
            return min(ncpu, 12)
        return min(ncpu, 12)
    return min(ncpu, 16)


def build_runtime_env(threads):
    """Build clean environment preventing nested BLAS threading oversubscription."""
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(threads)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["VECLIB_MAXIMUM_THREADS"] = "1"
    env["GFORTRAN_UNBUFFERED_PRECONNECTED"] = "y"
    return env


def parse_stage_log(log_text):
    """Parse key convergence metrics and operational warnings from StellaMaker output."""
    info = {
        "warnings": [],
        "curvature_removed": 0,
        "nl_retries": 0,
        "completed": False,
        "t_tot_s": None,
        "beta_pct": None,
        "I_tor_kA": None,
        "R_fb_core": None,
        "R_fb_weak_gB2": None,
        "R_fb_weak_sq": None,
        "dB_rel_last": None,
        "iota": None,
        "axis": None,
    }

    for m in re.finditer(r"Removed curvature in\s+(\d+)\s+cells", log_text):
        n = int(m.group(1))
        info["curvature_removed"] += n
        info["warnings"].append("Mesh straightened {} cells (check nc/nr resolution)".format(n))

    retries = len(re.findall(r"retry|Retrying|step rejected|reducing dt", log_text, re.IGNORECASE))
    info["nl_retries"] = retries

    if "STELLAMAKER SUMMARY" in log_text or "FINAL EQUILIBRIUM SUMMARY" in log_text or "Run Complete" in log_text:
        info["completed"] = True

    m = re.search(r"STELLAMAKER SUMMARY\s+t_tot=\s*([0-9.]+)s", log_text)
    if m:
        info["t_tot_s"] = float(m.group(1))

    m = re.search(r"TIMING_PROD\s+\[s\]:\s+tot=\s*([0-9.]+)", log_text)
    if m:
        info["t_prod_s"] = float(m.group(1))

    m = re.search(r"<beta>\s*\[%\]\s*=\s*([0-9.+-eEdD]+)\s+I_tor\s*\[kA\]\s*=\s*([0-9.+-eEdD]+)", log_text)
    if m:
        info["beta_pct"] = float(m.group(1))
        info["I_tor_kA"] = float(m.group(2))

    m = re.search(
        r"R_FB\s*\(c,w,w2\)\s*=\s*([0-9.+-eEdD]+)\s+([0-9.+-eEdD]+)\s+([0-9.+-eEdD]+)",
        log_text,
    )
    if m:
        info["R_fb_core"] = float(m.group(1))
        info["R_fb_weak_gB2"] = float(m.group(2))
        info["R_fb_weak_sq"] = float(m.group(3))

    m = re.search(
        r"iota\s*\(0,0\.5,1\)\s*=\s*([0-9.+-eEdD]+)\s+([0-9.+-eEdD]+)\s+([0-9.+-eEdD]+)",
        log_text,
    )
    if m:
        info["iota"] = [float(m.group(i)) for i in (1, 2, 3)]

    m = re.search(r"Axis\s*\(R0,Z0\)\s*=\s*([0-9.+-eEdD]+)\s+([0-9.+-eEdD]+)", log_text)
    if m:
        info["axis"] = [float(m.group(1)), float(m.group(2))]

    db_matches = re.findall(r"dB_rel=\s*([0-9.+-eEdD]+)", log_text)
    if db_matches:
        info["dB_rel_last"] = float(db_matches[-1])

    if re.search(r"OFT_ABORT|ERROR STOP|Aborting", log_text, re.IGNORECASE):
        if not info["completed"]:
            info["warnings"].append("Run aborted before completion")

    return info


def build_recipe_stages(args, base_text, group):
    """Construct ordered stage definitions for the requested StellaMaker recipe."""
    is_ncsx_driver = group == "ncsx_equil_options"
    base_prefix = args.prefix or get_namelist_value(base_text, group, "out_prefix", "stellamaker")
    stages = []

    def mono_xmhd_dict():
        d = {
            "xmhd_si": 0.0,
            "eta": args.mono_eta,
            "nu_visc": args.mono_nu,
            "xmhd_drag": args.mono_drag,
            "dt": args.mono_dt,
            "ew_forcing": True,
            "ew_eta_max": 0.35,
        }
        if args.v_subgrid > 0.0:
            d["xmhd_v_subgrid"] = args.v_subgrid
        return d

    def apply_marker_order(eq_dict, mhd_order, default_inc=False):
        if args.marker_order is not None:
            eq_dict["marker_order"] = args.marker_order
        elif default_inc:
            eq_dict["marker_order"] = mhd_order + 1

    if args.recipe == "monolithic":
        # Single-stage uniform Monolithic Coupled (B, V) PTC across p = 2, 3, 4
        # (with perpendicular subgrid Hartmann stabilization xmhd_v_subgrid for even p)
        order = args.order or int(get_namelist_value(base_text, group, "order", "3"))
        ckpt = "{}_mono_p{}.h5".format(base_prefix, order)
        eq_upd = {
            "order": order,
            "n_outer": args.s2_outer,
            "nsteps_first": 2,
            "nsteps_inner": 2,
            "dt_relax": args.mono_dt,
            "dt_max": args.mono_dt,
            "ser_factor": 1.0,
            "restart_file": args.restart_file or "",
            "save_file": ckpt,
            "out_prefix": base_prefix,
            "write_poinc": True,
        }
        apply_marker_order(eq_upd, order)
        if is_ncsx_driver:
            eq_upd["reset_V"] = False
            eq_upd["restart_order"] = 0
        stages.append(
            {
                "name": "monolithic_p{}".format(order),
                "pre_mode": "monolithic",
                "precision": args.precision,
                "order": order,
                "xmhd": mono_xmhd_dict(),
                "equil": eq_upd,
            }
        )

    elif args.recipe == "polish":
        # Same-order Stage 1 Block-Schur -> Stage 2 Monolithic PTC
        order = args.order or int(get_namelist_value(base_text, group, "order", "3"))
        s1_ckpt = "{}_s1_p{}.h5".format(base_prefix, order)
        s2_ckpt = "{}_s2_p{}.h5".format(base_prefix, order)

        s1_xmhd = {
            "xmhd_si": 0.25,
            "eta": 0.5,
            "nu_visc": 150.0,
            "dt": 2.0e-3,
        }
        s1_eq = {
            "order": order,
            "n_outer": args.s1_outer,
            "nsteps_first": 3,
            "nsteps_inner": 3,
            "dt_relax": 2.0e-3,
            "dt_max": 2.0e-3,
            "ser_factor": 1.0,
            "save_file": s1_ckpt,
            "out_prefix": "{}_s1".format(base_prefix),
            "write_poinc": False,
        }
        apply_marker_order(s1_eq, order)
        if is_ncsx_driver:
            s1_eq["reset_V"] = False
            s1_eq["restart_order"] = 0
        stages.append(
            {
                "name": "stage1_block_schur_p{}".format(order),
                "pre_mode": "block_schur",
                "precision": args.precision,
                "order": order,
                "xmhd": s1_xmhd,
                "equil": s1_eq,
            }
        )

        # Stage 2 Monolithic PTC (xmhd_si=0, constant dt for LU reuse, subgrid stabilization)
        s2_eq = {
            "order": order,
            "n_outer": args.s2_outer,
            "nsteps_first": 2,
            "nsteps_inner": 2,
            "dt_relax": args.mono_dt,
            "dt_max": args.mono_dt,
            "ser_factor": 1.0,
            "restart_file": s1_ckpt,
            "save_file": s2_ckpt,
            "out_prefix": base_prefix,
            "write_poinc": True,
        }
        apply_marker_order(s2_eq, order)
        if is_ncsx_driver:
            s2_eq["reset_V"] = False
            s2_eq["restart_order"] = 0
        stages.append(
            {
                "name": "stage2_monolithic_p{}".format(order),
                "pre_mode": "monolithic",
                "precision": args.precision,
                "order": order,
                "xmhd": mono_xmhd_dict(),
                "equil": s2_eq,
            }
        )

    elif args.recipe == "two-stage":
        # Canonical p=2 Block-Schur -> p=3, p_T=4 Monolithic PTC prolongation
        if not is_ncsx_driver:
            raise ValueError(
                "Cross-order prolongation (p=2 -> p=3) requires MUG_ncsx_equil "
                "(&ncsx_equil_options with restart_order). For StellaMaker_MRX, "
                "use --recipe polish --order 3 or --recipe monolithic --order 3."
            )
        s1_ckpt = "{}_s1_p2.h5".format(base_prefix)
        s2_ckpt = "{}_s2_p3.h5".format(base_prefix)
        s2_eq = {
            "order": 3,
            "restart_order": 2,
            "reset_V": False,
            "n_outer": args.s2_outer,
            "nsteps_first": 2,
            "nsteps_inner": 2,
            "dt_relax": args.mono_dt,
            "dt_max": args.mono_dt,
            "ser_factor": 1.0,
            "restart_file": s1_ckpt,
            "save_file": s2_ckpt,
            "out_prefix": base_prefix,
            "write_poinc": True,
        }
        apply_marker_order(s2_eq, 3, default_inc=True)
        stages.append(
            {
                "name": "stage1_block_schur_p2",
                "pre_mode": "block_schur",
                "precision": args.precision,
                "order": 2,
                "xmhd": {"xmhd_si": 0.25, "eta": 0.5, "nu_visc": 150.0, "dt": 2.0e-3},
                "equil": {
                    "order": 2,
                    "marker_order": 3,
                    "restart_order": 0,
                    "reset_V": False,
                    "n_outer": args.s1_outer,
                    "nsteps_first": 3,
                    "nsteps_inner": 3,
                    "dt_relax": 2.0e-3,
                    "dt_max": 2.0e-3,
                    "ser_factor": 1.0,
                    "save_file": s1_ckpt,
                    "out_prefix": "{}_s1".format(base_prefix),
                    "write_poinc": False,
                },
            }
        )
        stages.append(
            {
                "name": "stage2_monolithic_p3",
                "pre_mode": "monolithic",
                "precision": args.precision,
                "order": 3,
                "xmhd": mono_xmhd_dict(),
                "equil": s2_eq,
            }
        )

    elif args.recipe == "flatten":
        # Staged flattening recipe:
        #   Default closure is profile_mode='kperp_matched' (calibrated 3D SPD anisotropic
        #   conduction with uniform nested heating, volumetric LCFS pinning, and traced
        #   island masking; also supports 'direct_transport' and 'transport_target').
        #   Stage 0 (if starting from vacuum): robust marker_lcfs warm-start so B, I_tor,
        #           and T_max reach finite-beta equilibrium before activating flattening.
        #   Stages 1..N: perp_ratio continuation (e.g. 1e-5 -> 1e-6 -> 1e-7).
        order = args.order or int(get_namelist_value(base_text, group, "order", "3"))
        ratios = [float(x) for x in args.perp_schedule.split(",")]
        use_mono_flatten = (
            args.flatten_solver == "monolithic"
            or (args.flatten_solver == "auto" and args.profile_mode in ("kperp_matched", "direct_transport"))
        )
        prev_ckpt = args.restart_file or ""
        if not prev_ckpt:
            s0_ckpt = "{}_s0_lcfs_p{}.h5".format(base_prefix, order)
            s0_eq = {
                "order": order,
                "profile_mode": "marker_lcfs",
                "perp_ratio": max(ratios[0], 1.0e-5),
                "marker_core_cut": args.core_cut,
                "n_outer": args.s1_outer,
                "nsteps_first": 3,
                "nsteps_inner": 3,
                "dt_relax": 2.0e-3,
                "dt_max": 2.0e-3,
                "ser_factor": 1.0,
                "restart_file": "",
                "save_file": s0_ckpt,
                "out_prefix": "{}_s0_lcfs".format(base_prefix),
                "write_poinc": False,
                "write_poinc_p": False,
            }
            if is_ncsx_driver:
                s0_eq["reset_V"] = False
                s0_eq["restart_order"] = 0
            stages.append(
                {
                    "name": "flatten_s0_lcfs_p{}".format(order),
                    "pre_mode": "block_schur",
                    "precision": args.precision,
                    "order": order,
                    "xmhd": {
                        "xmhd_si": 0.25,
                        "eta": 1.0,
                        "nu_visc": 150.0,
                        "dt": 2.0e-3,
                    },
                    "equil": s0_eq,
                }
            )
            prev_ckpt = s0_ckpt

        for idx, pr in enumerate(ratios):
            is_last = idx == len(ratios) - 1
            tag = "pr{:.0e}".format(pr).replace("e-0", "em").replace("e-", "em")
            ckpt = "{}_{}.h5".format(base_prefix, tag)
            n_out = args.s2_outer if is_last else args.s1_outer
            stage_dt = args.mono_dt if use_mono_flatten else 1.5e-3
            stage_nsteps = 2 if use_mono_flatten else 1
            eq_upd = {
                "order": order,
                "profile_mode": args.profile_mode,
                "perp_ratio": pr,
                "marker_core_cut": args.core_cut,
                "n_outer": n_out,
                "nsteps_first": stage_nsteps,
                "nsteps_inner": stage_nsteps,
                "dt_relax": stage_dt,
                "dt_max": stage_dt,
                "ser_factor": 1.0,
                "restart_file": prev_ckpt,
                "save_file": ckpt,
                "out_prefix": base_prefix if is_last else "{}_{}".format(base_prefix, tag),
                "write_poinc": is_last,
                "write_poinc_p": is_last,
            }
            if is_ncsx_driver:
                eq_upd["reset_V"] = False
                eq_upd["restart_order"] = 0
            apply_marker_order(eq_upd, order, default_inc=True)
            stages.append(
                {
                    "name": "flatten_{}_p{}".format(tag, order),
                    "pre_mode": "monolithic" if use_mono_flatten else "block_schur",
                    "precision": args.precision,
                    "order": order,
                    "xmhd": (
                        mono_xmhd_dict()
                        if use_mono_flatten
                        else {
                            "xmhd_si": 0.25,
                            "eta": 1.0,
                            "nu_visc": 150.0,
                            "dt": 1.5e-3,
                        }
                    ),
                    "equil": eq_upd,
                }
            )
            prev_ckpt = ckpt

    elif args.recipe == "vmec-warm":
        # Direct Monolithic PTC from precomputed 3D VMEC binary field
        if not args.vmec_bin:
            raise ValueError("--vmec-bin is required for --recipe vmec-warm")
        order = args.order or int(get_namelist_value(base_text, group, "order", "3"))
        eq_upd = {
            "order": order,
            "vmec_init_file": args.vmec_bin,
            "restart_file": "",
            "n_outer": args.s2_outer,
            "nsteps_first": 2,
            "nsteps_inner": 2,
            "dt_relax": args.mono_dt,
            "dt_max": args.mono_dt,
            "ser_factor": 1.0,
            "save_file": "{}_vmec_p{}.h5".format(base_prefix, order),
            "out_prefix": base_prefix,
            "write_poinc": True,
        }
        if is_ncsx_driver:
            eq_upd["reset_V"] = False
        apply_marker_order(eq_upd, order, default_inc=True)
        stages.append(
            {
                "name": "vmec_warm_monolithic_p{}".format(order),
                "pre_mode": "monolithic",
                "precision": args.precision,
                "order": order,
                "xmhd": mono_xmhd_dict(),
                "equil": eq_upd,
            }
        )

    elif args.recipe == "freeb":
        # Free-boundary Level 1 -> Level 2 open-boundary workflow (MUG_ncsx_equil)
        if not is_ncsx_driver:
            raise ValueError("--recipe freeb requires MUG_ncsx_equil (&ncsx_equil_options)")
        order = args.order or int(get_namelist_value(base_text, group, "order", "2"))
        s1_ckpt = "{}_fb_L1.h5".format(base_prefix)
        s2_ckpt = "{}_fb_L2.h5".format(base_prefix)
        stages.append(
            {
                "name": "freeb_level1_shell",
                "pre_mode": "block_schur",
                "precision": args.precision,
                "order": order,
                "xmhd": {"xmhd_si": 0.25, "eta": 1.0, "nu_visc": 150.0, "dt": 2.0e-3},
                "equil": {
                    "order": order,
                    "freeb_mode": 1,
                    "eta_vac_ratio": 15.0,
                    "marker_core_cut": args.core_cut,
                    "reset_V": False,
                    "n_outer": args.s1_outer,
                    "nsteps_first": 3,
                    "nsteps_inner": 3,
                    "dt_relax": 2.0e-3,
                    "dt_max": 2.0e-3,
                    "ser_factor": 1.0,
                    "save_file": s1_ckpt,
                    "out_prefix": "{}_L1".format(base_prefix),
                    "write_poinc": False,
                },
            }
        )
        stages.append(
            {
                "name": "freeb_level2_open",
                "pre_mode": "block_schur",
                "precision": args.precision,
                "order": order,
                "xmhd": {"xmhd_si": 0.25, "eta": 1.0, "nu_visc": 150.0, "dt": 2.0e-3},
                "equil": {
                    "order": order,
                    "freeb_mode": 2,
                    "eta_vac_ratio": 15.0,
                    "marker_core_cut": args.core_cut,
                    "reset_V": False,
                    "restart_order": 0,
                    "restart_file": s1_ckpt,
                    "n_outer": args.s2_outer,
                    "nsteps_first": 2,
                    "nsteps_inner": 2,
                    "dt_relax": 2.0e-3,
                    "dt_max": 2.0e-3,
                    "ser_factor": 1.0,
                    "save_file": s2_ckpt,
                    "out_prefix": base_prefix,
                    "write_poinc": True,
                },
            }
        )
    else:
        raise ValueError("Unknown recipe: {}".format(args.recipe))

    return stages


def main():
    """CLI entry point for multi-stage StellaMaker workflows."""
    ap = argparse.ArgumentParser(
        description="Orchestrate multi-stage StellaMaker 3D equilibrium recipes with guardrails."
    )
    ap.add_argument("--exe", required=True, help="Path to StellaMaker_MRX or MUG_ncsx_equil binary")
    ap.add_argument("--base-in", required=True, help="Base OFT namelist input file (e.g., oft.in)")
    ap.add_argument("--workdir", default=".", help="Working directory containing meshes/profiles")
    ap.add_argument(
        "--recipe",
        required=True,
        choices=["monolithic", "polish", "two-stage", "flatten", "vmec-warm", "freeb"],
        help="Multi-stage workflow recipe to execute",
    )
    ap.add_argument("--order", type=int, default=None, help="Override FE polynomial order (default: from input)")
    ap.add_argument(
        "--marker-order",
        type=int,
        default=None,
        help="Decoupled scalar FE order p_T for marker T and p (e.g., 4 with --order 3)",
    )
    ap.add_argument("--prefix", default=None, help="Override out_prefix for outputs and checkpoints")
    ap.add_argument(
        "--precision",
        default="fp64",
        choices=["fp64", "fp32"],
        help="Sparse direct LU precision (default: fp64 canonical; fp32 for memory/speed optimization)",
    )
    ap.add_argument(
        "--package",
        default="strumpack",
        choices=["strumpack", "umfpack", "superlu"],
        help="Sparse direct LU backend package (default: strumpack)",
    )
    ap.add_argument("--threads", type=int, default=None, help="Explicit OMP_NUM_THREADS override")
    ap.add_argument("--pin-cores", default=None, help="Linux taskset core list (e.g., 0-15)")
    ap.add_argument("--s1-outer", type=int, default=5, help="Outer iterations for Stage 1 / intermediate stages")
    ap.add_argument("--s2-outer", type=int, default=5, help="Outer iterations for final stage")
    ap.add_argument("--mono-dt", type=float, default=5.0e-3, help="Fixed Monolithic PTC dt [s] (default: 5e-3)")
    ap.add_argument("--mono-eta", type=float, default=1.0, help="Monolithic eta_sim [m^2/s] (default: 1.0)")
    ap.add_argument("--mono-nu", type=float, default=10.0, help="Monolithic nu_visc [m^2/s] (default: 10.0)")
    ap.add_argument("--mono-drag", type=float, default=10.0, help="Monolithic xmhd_drag [1/s] (default: 10.0)")
    ap.add_argument(
        "--v-subgrid",
        type=float,
        default=1.5e-3,
        help="Perpendicular subgrid Hartmann stabilization xmhd_v_subgrid for monolithic hex solves (default: 1.5e-3; set 0 for pre-subgrid binaries)",
    )
    ap.add_argument(
        "--perp-schedule",
        default="1e-5,1e-6",
        help="Comma-separated perp_ratio schedule for --recipe flatten (default: 1e-5,1e-6)",
    )
    ap.add_argument(
        "--profile-mode",
        default="kperp_matched",
        choices=["kperp_matched", "direct_transport", "transport_target", "standard", "marker_lcfs"],
        help="Profile closure for --recipe flatten (default: kperp_matched; use direct_transport for prescribed kperp or transport_target for smooth-PDE coil FD)",
    )
    ap.add_argument(
        "--flatten-solver",
        default="auto",
        choices=["auto", "monolithic", "block_schur"],
        help="Preconditioner for flatten stages (default: auto -> monolithic for kperp_matched/direct_transport, block_schur for transport_target)",
    )
    ap.add_argument("--core-cut", type=float, default=0.65, help="Core-localized marker T cut (default: 0.65)")
    ap.add_argument("--restart-file", default=None, help="Optional converged checkpoint to skip Stage 0 in --recipe flatten")
    ap.add_argument("--vmec-bin", default=None, help="3D VMEC binary field path for --recipe vmec-warm")
    ap.add_argument("--dry-run", action="store_true", help="Generate stage inputs/XMLs and exit without running")
    args = ap.parse_args()

    workdir = Path(args.workdir).resolve()
    base_in_path = Path(args.base_in).resolve()
    exe_path = Path(args.exe).resolve()
    if not args.dry_run and not exe_path.exists():
        sys.exit("ERROR: Executable not found: {}".format(exe_path))

    base_text = base_in_path.read_text()
    group = detect_namelist_group(base_text)
    stages = build_recipe_stages(args, base_text, group)

    summary = {
        "recipe": args.recipe,
        "driver_group": group,
        "platform": platform.platform(),
        "package": args.package,
        "precision": args.precision,
        "stages": [],
    }

    print("=== StellaMaker Recipe Runner ===")
    print("Recipe: {} | Driver: &{} | Backend: {} ({})".format(
        args.recipe, group, args.package, args.precision
    ))

    for i, st in enumerate(stages, 1):
        threads = args.threads or choose_default_threads(st["order"], st["pre_mode"])
        in_file = workdir / "sm_{}_{}.in".format(i, st["name"])
        xml_file = workdir / "sm_{}_{}.xml".format(i, st["name"])
        log_file = workdir / "sm_{}_{}.log".format(i, st["name"])

        txt = patch_namelist(base_text, "xmhd_options", st["xmhd"])
        txt = patch_namelist(txt, group, st["equil"])
        in_file.write_text(txt)

        xml_txt = build_xml(
            st["pre_mode"],
            package=args.package,
            precision=st["precision"],
            row_perm=False,
        )
        xml_file.write_text(xml_txt)

        cmd = [str(exe_path), in_file.name, xml_file.name]
        if args.pin_cores and shutil.which("taskset"):
            cmd = ["taskset", "-c", args.pin_cores] + cmd

        print("\n[Stage {}/{}] {} (order={}, pre={}, OMP={})".format(
            i, len(stages), st["name"], st["order"], st["pre_mode"], threads
        ))
        print("  Input: {}".format(in_file.name))
        print("  XML:   {}".format(xml_file.name))
        print("  Cmd:   {}".format(" ".join(cmd)))

        if args.dry_run:
            summary["stages"].append({"name": st["name"], "dry_run": True, "threads": threads})
            continue

        env = build_runtime_env(threads)
        t0 = time.monotonic()
        with open(str(log_file), "w") as lf:
            proc = subprocess.run(
                cmd,
                cwd=str(workdir),
                env=env,
                stdout=lf,
                stderr=subprocess.STDOUT,
                text=True,
            )
        wall = time.monotonic() - t0
        log_text = log_file.read_text()
        parsed = parse_stage_log(log_text)
        parsed["name"] = st["name"]
        parsed["returncode"] = proc.returncode
        parsed["wall_s"] = round(wall, 2)
        parsed["threads"] = threads
        parsed["log"] = str(log_file)
        summary["stages"].append(parsed)

        print("  Done in {:.2f}s (rc={}, completed={}, retries={})".format(
            wall, proc.returncode, parsed["completed"], parsed["nl_retries"]
        ))
        if parsed["R_fb_core"] is not None:
            print("  R_FB (c, w, w2) = ({:.3e}, {:.3e}, {:.3e}) | <beta>={}% | I_tor={} kA".format(
                parsed["R_fb_core"],
                parsed["R_fb_weak_gB2"],
                parsed["R_fb_weak_sq"],
                parsed["beta_pct"],
                parsed["I_tor_kA"],
            ))
        for w in parsed["warnings"]:
            print("  WARNING: {}".format(w))

        if not parsed["completed"]:
            print("ERROR: Stage {} did not reach summary; see {}".format(st["name"], log_file))
            summary_path = workdir / "sm_recipe_summary.json"
            summary_path.write_text(json.dumps(summary, indent=2))
            sys.exit(1)

    summary_path = workdir / "sm_recipe_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2))
    print("\nAll stages completed cleanly. Summary saved to {}".format(summary_path))


if __name__ == "__main__":
    main()
