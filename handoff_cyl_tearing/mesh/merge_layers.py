# Build a one-layer (nz=1 after reflection -> 2 layers total) mesh by merging the two
# z-layers of an nz=2 native mesh (Cubit gives a different, unstructured cross-section
# when swept with a single interval). Mid-plane nodes are mapped onto the top-plane
# nodes with the same (x, y). No ho_info is written, so use cyl_mesh=T.
# Usage: python merge_layers.py in.h5 out.h5
import sys
import h5py
import numpy as np
src = h5py.File(sys.argv[1], 'r')['mesh']
R = src['R'][()]; LC = src['LC'][()]-1; REG = src['REG'][()]; PER = src['periodicity/NODES'][()]-1
z = np.round(R[:, 2], 8); zl = np.unique(z)
zmid, ztop = zl[1], zl[2]
key = lambda p: (round(p[0], 8), round(p[1], 8))
top = {key(R[i]): i for i in np.where(z == ztop)[0]}
mid2top = {i: top[key(R[i])] for i in np.where(z == zmid)[0]}
lower = [c for c in range(LC.shape[0]) if z[LC[c]].max() <= zmid]
newLC = np.array([[mid2top.get(n, n) for n in LC[c]] for c in lower])
used = np.unique(newLC); remap = -np.ones(R.shape[0], dtype=int); remap[used] = np.arange(len(used))
LCo = remap[newLC]+1; Ro = R[used]; PERo = remap[PER]
assert (PERo >= 0).all()
with h5py.File(sys.argv[2], 'w') as f:
    g = f.create_group('mesh'); g['R'] = Ro; g['LC'] = LCo.astype(src['LC'].dtype); g['REG'] = REG[lower]
    g.create_group('periodicity')['NODES'] = (PERo+1).astype(src['periodicity/NODES'].dtype)
    for k, v in src.attrs.items():
        g.attrs[k] = v
print('cells', len(lower), 'points', Ro.shape[0], 'periodic', len(PERo))
