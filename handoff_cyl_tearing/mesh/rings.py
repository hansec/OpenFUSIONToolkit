import sys, h5py, numpy as np
R = h5py.File(sys.argv[1], 'r')['mesh/R'][()]
z0 = np.abs(R[:, 2]) < 1e-8
r = np.unique(np.round(np.hypot(R[z0, 0], R[z0, 1]), 5))
r = r[r > 0.079]
dr = np.diff(r)
i = np.argmin(np.abs(r-0.3859))
print('rings', len(r), 'cells', h5py.File(sys.argv[1], 'r')['mesh/LC'].shape[0], 'dr min', dr.min(), 'dr max', dr.max())
print('dr around rs:', np.round(dr[i-4:i+4], 5))
print('dr first/last few:', np.round(dr[:3], 4), np.round(dr[-3:], 4))
