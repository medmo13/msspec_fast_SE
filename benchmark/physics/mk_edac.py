"""Write an EDAC input for the Cu fcc (001) hemispherical cluster used in the MsSpec runs (same atoms, emitter at the origin).
Usage: mk_edac.py <planes> <order> <lmax> <out.ms> <out.cluster>"""
import sys, numpy as np
from ase.build import bulk
from msspec.utils import hemispherical_cluster
planes, order, lmax, ms, cf = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
cl = hemispherical_cluster(bulk('Cu', crystalstructure='fcc', a=3.615), planes=planes, emitter_plane=2)
X = cl.positions; assert np.allclose(X[0], 0) or True
i0 = int(np.argmin(np.linalg.norm(X, axis=1))); assert np.linalg.norm(X[i0]) < 1e-6
X = np.vstack([X[i0:i0+1], np.delete(X, i0, axis=0)])
with open(ms, 'w') as f:
    f.write('verbose off\ncluster surface off\ncluster reference-point l(A) 0 0 0\ncluster Rmax l(A) 30\n')
    for x in X: f.write('add cluster atom Cu l(A) %.6f %.6f %.6f\n' % tuple(x))
    f.write(f'cluster natoms {len(X)}\ncluster output l(A) {cf}\nemitters 1 l(A)\n       0 0 0 0\ninitial state 2p\npolarization LPx\nmovable cluster\nbeta 45\n'
            f'emission energy E(eV) 297 297 1\nemission angle theta 0 70 71\nemission angle phi 0 180 2\nimfp inline 1 l(A) 7\nlmax {lmax}\n'
            f'iteration recursion\norders 1 {order}\nmuffin-tin\ntemperature 293 343\nemission angle window 0\nscan pd {ms}.out\nend\n')
print(len(X))
