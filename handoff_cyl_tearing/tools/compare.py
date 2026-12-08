import sys
import os
import numpy as np
from scipy.constants import mu_0
from OpenFUSIONToolkit.io import histfile

tau_A = 6.4836e-7
for d in sys.argv[1:]:
    h = histfile(os.path.join(d, 'xmhd.hist'))
    t = np.asarray(h['time'])
    v = np.asarray(h['ven'])
    m = np.asarray(h['men'])
    E = v + m/mu_0
    dt = t[2]-t[1]
    E0 = None
    for line in h.header:
        if line.strip('# ').startswith('E0 ='):
            E0 = float(line.split('=')[1])
    g = np.log(E[1:]/E0)/(2*dt)
    n = len(g)
    out = '{0:12s} steps={1:4d} gtA(last)={2:.4e} gtA(n/2)={3:.4e} Kfrac={4:.3e}'.format(
        os.path.basename(d.rstrip('/')), n, g[-1]*tau_A, g[n//2]*tau_A, v[-1]/E[-1])
    vp = os.path.join(d, 'v_probes.hist')
    if os.path.exists(vp):
        eq = np.loadtxt(os.path.join(d, 'tearing_eq.dat'), skiprows=1)
        npts, nr, nth, nring = map(int, open(os.path.join(d, 'probe_pts.dat')).readline().split())
        pts = np.loadtxt(os.path.join(d, 'probe_pts.dat'), skiprows=1)
        V = np.asarray(histfile(vp)['V'])[-1].reshape((-1, 3))
        r = np.hypot(pts[:, 0], pts[:, 1])
        th = np.arctan2(pts[:, 1], pts[:, 0])
        Bt = np.interp(r, eq[:, 0], eq[:, 1])
        Bz = np.interp(r, eq[:, 0], eq[:, 2])
        b0 = np.stack([-Bt*np.sin(th), Bt*np.cos(th), Bz], 1)
        b0 /= np.linalg.norm(b0, axis=1)[:, None]
        Vpar = np.sum(V*b0, 1)
        gs = slice(0, nr*nth)
        out += ' Vpar_frac={0:.3e}'.format(np.sum(r[gs]*Vpar[gs]**2)/np.sum(r[gs]*np.sum(V[gs]**2, 1)))
        # Fraction of ring V_z variance in m=1 component
        vz = V[nr*nth:, 2]
        tr = th[nr*nth:]
        c1 = 2.0*np.mean(vz*np.exp(-1j*tr))
        out += ' ring_m1={0:.3f}'.format(0.5*abs(c1)**2/np.mean(vz**2))
    print(out)
