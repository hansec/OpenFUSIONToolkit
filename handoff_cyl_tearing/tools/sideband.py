# Sideband analysis of the probe ring (r=0.42): amplitude of m=1 and of the largest m>=2 harmonic, per component
import sys, os, numpy as np
from OpenFUSIONToolkit.io import histfile
print('{0:10s} {1:>6s} | {2:>22s} | {3:>22s} | {4:>22s}'.format('run','', 'Vr: side/m1 (m)', 'Vt: side/m1 (m)', 'Vz: side/m1 (m)'))
for d in sys.argv[1:]:
    npts,nr,nth,nring=map(int,open(os.path.join(d,'probe_pts.dat')).readline().split())
    pts=np.loadtxt(os.path.join(d,'probe_pts.dat'),skiprows=1)[nr*nth:]
    th=np.mod(np.arctan2(pts[:,1],pts[:,0]),2*np.pi); o=np.argsort(th)
    X=np.asarray(histfile(os.path.join(d,'v_probes.hist'))['V'])[-1].reshape((-1,3))[nr*nth:]
    comps=((X[:,0]*np.cos(th)+X[:,1]*np.sin(th))[o], (-X[:,0]*np.sin(th)+X[:,1]*np.cos(th))[o], X[o,2])
    out=[]
    for f in comps:
        F=2*np.abs(np.fft.rfft(f))/len(f); k=np.argmax(F[2:])+2
        out.append('{0:8.3f} (m={1:2d})'.format(F[k]/F[1],k))
    print('{0:10s} {1:>6s} | {2:>22s} | {3:>22s} | {4:>22s}'.format(os.path.basename(d.rstrip('/')),'',*out))
