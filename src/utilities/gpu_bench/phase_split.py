#!/usr/bin/env python3
#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''Split the wall time recorded by sampler.c into phases

Usage: phase_split.py <prefix> [--rules mug|thincurr] [--func REGEX] [--lines A:B] [--skip T] [--top N]

Only samples with a function matching `--func` on the call stack are counted (optionally only while it
is at source lines A to B), leaving out the first T seconds. Each sample goes to the first phase
whose pattern matches its stack. "thread wait" is the part of a phase where the main thread was
waiting for other threads. With one block per thread, waiting in "Block gather/scatter" is time spent on
the ILU or LU solves of larger blocks, so count it with those.'''
import argparse
import collections
import glob
import re
import struct
import subprocess

# (phase, regex on the function names of the stack, innermost first, joined with '<'). First match wins
RULES = {
    'mug': [
        ('LU symbolic', r'umfpack_[dz][il]_\w*(symbolic|fsize)|umf\w*(symbolic|analyze|singletons)|amd_|colamd|sp_colorder|get_perm_c'),
        ('LU numeric factor', r'umfpack_[dz][il]_\w*numeric|umf\w*kernel|dgstrf'),
        ('LU solve', r'umfpack_[dz][il]_w?solve|umf\w*solve|dgstrs'),
        ('LU other', r'(?<!i)lusolver_apply|umfpack_dgssv|superlu_dgssv'),
        ('ILU factor', r'ilu0?_factor|ilu0_sched_values|ilu_sched_build|level_sort'),
        ('ILU solve', r'ilu0_solve|[lu]solve_rows|ilusolver_apply'),
        ('Jacobian build', r'xmhd_build_ops|xmhd_set_ops|build_approx_jacobian|update_jacobian|build_jacobian'),
        ('Nonlinear residual', r'xmhd_errmatrix_apply|nlfun_apply'),
        ('Matvec (assembled)', r'csr_matvec|csc_matvec|(^|<)(nat\w*|native\w*|\w*mat)_apply\w*'),
        ('Vector ops', r'vec_\w*(dot|add|mult|scale|set|copy|norm)|k_\w*(mdot|dot|maxpy|axpby|axpbypcz|copy|scale|set|norm)'
                       r'|mdot|vector_extrapolate'),
        ('Block gather/scatter', r'bjprecond|asprecond|precond\w*_apply'),
        ('Krylov/Newton other', r'gmres|nksolver|cg_solver'),
    ],
    'thincurr': [
        ('Dense factor + inverse', r'potr[fi]|getr[fi]|lapack_cholesky|lapack_matinv|trtri|lauum'),
        ('HODLR preconditioner', r'bjpre\w*_apply|hodlr\w*(pre|bj)\w*apply|precond\w*_apply'),
        ('HODLR L matvec', r'hodlr_Lapply'),
        ('HODLR B matvec', r'hodlr_Bapply'),
        ('Dense matvec', r'dense\w*_apply|dense_matvec'),
        ('Sparse matvec (R)', r'csr_matvec'),
        ('ACA+/SVD compression', r'aca|gesdd|gesvd|svd'),
        ('L/B kernel evaluation', r'cell_pair|cell_point|lmatblock|compute_phipot|compute_L|compute_B'),
        ('Sparse LU (R)', r'umf|lusolver'),
        ('Vector ops', r'vec_|k_\w*dot|maxpy|k_axpby|mdot'),
        ('Sensors and I/O', r'hdf5|H5|write|close|open|sensor'),
    ],
}


def read_samples(path):
    '''Samples of one process: (time, return addresses, innermost first)'''
    with open(path, 'rb') as fid:
        data = fid.read()
    pos = 0
    samples = []
    while pos + 16 <= len(data):
        time, depth, _ = struct.unpack_from('dii', data, pos)
        pos += 16
        samples.append((time, struct.unpack_from('{0}Q'.format(depth), data, pos)))
        pos += 8*depth
    return samples


def read_maps(path):
    '''Executable mappings of one process: (start, end, file offset, file name)'''
    maps = []
    with open(path, 'r') as fid:
        for line in fid:
            vals = line.split()
            if len(vals) >= 6:
                start, end = [int(val, 16) for val in vals[0].split('-')]
                maps.append((start, end, int(vals[2], 16), vals[5]))
    return maps


def command_lines(cmd, stdin=None):
    '''Output lines of a command'''
    out = subprocess.run(cmd, input=stdin, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL).stdout
    return out.decode(errors='replace').splitlines()


def symbolize(name, offsets):
    '''Functions (with inlined ones) and source lines at file offsets of one binary: {offset: [(function, line)]}'''
    segments = []
    for vals in (line.split() for line in command_lines(['readelf', '-lW', name])):
        if vals and vals[0] == 'LOAD':
            segments.append((int(vals[1], 16), int(vals[2], 16), int(vals[4], 16)))
    addrs = []
    for off in offsets:
        addr = off
        for seg_off, seg_addr, size in segments:
            if seg_off <= off < seg_off + size:
                addr = off - seg_off + seg_addr
                break
        addrs.append(hex(addr))
    out = command_lines(['addr2line', '-afie', name], stdin='\n'.join(addrs).encode())
    result = {}
    frames = []
    ind = -1
    i = 0
    while i < len(out):
        if out[i].startswith('0x'):
            ind += 1
            frames = []
            result[offsets[ind]] = frames
            i += 1
            continue
        func = out[i]
        line = re.search(r':(\d+)', out[i+1])
        if func == '??':
            func = '[' + name.split('/')[-1] + ']'
        # Strip Fortran module and compiler clone decorations
        func = re.sub(r'^__(\w+)_MOD_|\.(constprop|lto_priv|_omp_fn|part|isra|cold)[.\d]*', '', func)
        frames.append((func, int(line.group(1)) if line else 0))
        i += 2
    return result


def resolve(samples, maps):
    '''Call stacks as lists of (function, line), innermost first, without the signal handler'''
    loc = {}
    offsets = collections.defaultdict(set)
    for _, stack in samples:
        for i, addr in enumerate(stack):
            key = (addr, i > 2)
            if key in loc:
                continue
            loc[key] = None
            pc = addr - (1 if i > 2 else 0)  # Return addresses point after the call
            for start, end, off, name in maps:
                if start <= pc < end:
                    loc[key] = (name, pc - start + off)
                    offsets[name].add(pc - start + off)
                    break
    symbols = {name: symbolize(name, sorted(offs)) for name, offs in offsets.items()}
    stacks = []
    for time, stack in samples:
        frames = []
        for i, addr in enumerate(stack):
            place = loc[(addr, i > 2)]
            frames += [('?', 0)] if place is None else symbols[place[0]].get(place[1], [('?', 0)])
        for i, frame in enumerate(frames):
            if 'restore_rt' in frame[0]:
                frames = frames[i+1:]
                break
        stacks.append((time, frames))
    return stacks


def in_window(frames, func, lines):
    '''Whether a stack is inside the requested function and source lines'''
    if func is None:
        return True
    at = [line for name, line in frames if re.fullmatch(func, name)]
    if lines is None:
        return len(at) > 0
    return any(lines[0] <= line <= lines[1] for line in at)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('prefix', help='Value of SAMPLER_OUT for the run')
    parser.add_argument('--rules', choices=sorted(RULES), default='mug')
    parser.add_argument('--func', help='Count only samples inside this function (regex)')
    parser.add_argument('--lines', help='Count only samples at these source lines of --func (A:B)')
    parser.add_argument('--skip', type=float, default=0., help='Leave out this many seconds at the start')
    parser.add_argument('--top', type=int, default=0, help='Also list the functions with the most self time')
    args = parser.parse_args()
    rules = [(name, re.compile(pat, re.I)) for name, pat in RULES[args.rules]]
    lines = [int(val) for val in args.lines.split(':')] if args.lines else None
    phases, waits, self_time = [collections.Counter() for _ in range(3)]
    nproc = kept = truncated = in_mpi = 0
    wall = 0.
    for path in sorted(glob.glob(glob.escape(args.prefix) + '.*.smp')):
        nproc += 1
        items = []
        prev = None
        for time, frames in resolve(read_samples(path), read_maps(path[:-3] + 'maps')):
            # Unwinding stops inside some assembly BLAS kernels: use the phase of the last complete stack
            if frames and not any('libc_start' in name or name == '_start' for name, _ in frames):
                if prev is not None:
                    items.append((time, prev[0], frames[0][0], prev[1], True))
                continue
            prev = None
            if not in_window(frames, args.func, lines):
                continue
            stack = '<'.join(name for name, _ in frames)
            phase = 'Other'
            for name, pat in rules:
                if pat.search(stack):
                    phase = name
                    break
            prev = (phase, stack)
            items.append((time, phase, frames[0][0] if frames else '?', stack, False))
        if items:
            start = items[0][0] + args.skip
            items = [item for item in items if item[0] >= start]
        if items:
            wall += items[-1][0] - items[0][0]
        for _, phase, leaf, stack, was_cut in items:
            kept += 1
            truncated += was_cut
            phases[phase] += 1
            self_time[leaf] += 1
            in_mpi += re.search(r'PMPI_|MPIR_|MPIDI|MPID_', stack) is not None
            waits[phase] += re.search(r'omp_|gomp', leaf, re.I) is not None
    if kept == 0:
        raise SystemExit('No samples found in the selected window')
    wall /= nproc
    print('{0} process(es), {1} samples, {2:.2f} s wall, {3} truncated stacks'.format(nproc, kept, wall, truncated))
    for name, count in phases.most_common():
        print('  {0:24s} {1:6.2f}%  {2:9.3f} s   (thread wait {3:5.2f}%)'.format(
            name, 100.*count/kept, wall*count/kept, 100.*waits[name]/kept))
    print('  Inside MPI calls, any phase: {0:.2f}%'.format(100.*in_mpi/kept))
    if args.top:
        print('Self time:')
        for name, count in self_time.most_common(args.top):
            print('  {0:6.2f}% {1}'.format(100.*count/kept, name))


if __name__ == '__main__':
    main()
