"""Spectral radius of the kernel G0 t (the series converges when it is below one) for the copper clusters of run_conv.py.
Usage: run_eig.py <planes> <energies e.g. 60,120,297> <outdir>.  Power iteration, same lmax as the other runs (LMAXT, default 12).
Writes <outdir>/eig.npz (energy, rho) and prints one line per energy."""
import sys, os, time, pathlib, shutil
import numpy as np
planes, ES, out = int(sys.argv[1]), [float(x) for x in sys.argv[2].split(',')], pathlib.Path(sys.argv[3]); out.mkdir(parents=True, exist_ok=True)
from msspec.calculator import MSSPEC
from msspec.utils import hemispherical_cluster, get_atom_index
from ase.build import bulk
cl = hemispherical_cluster(bulk('Cu', crystalstructure='fcc', a=3.615), planes=planes, emitter_plane=2)
cl.absorber = get_atom_index(cl, 0, 0, 0)
R = []
for e in ES:
    f = out/f'calc_{e:g}'; shutil.rmtree(f, ignore_errors=True); t0 = time.time()
    calc = MSSPEC(spectroscopy='EIG', algorithm='power', folder=str(f))
    calc.tmatrix_parameters.set_parameter('lmax_mode', 'imposed'); calc.tmatrix_parameters.set_parameter('lmaxt', int(os.environ.get('LMAXT', 12)))
    calc.phagen_parameters.set_parameter('edge', 'l2')   # same core level (2p) and final-state potential as the PED runs
    calc.set_atoms(cl)
    d = calc.get_eigen_values(kinetic_energy=e); ds = d['Eigen values calculation [0]']
    en, rho = np.array(ds['energy'][:]), np.array(ds['spectral_radius'][:])
    R.append((float(en[0]), float(rho[0]))); print(f'EIG natoms={len(cl)} E={en[0]:.1f} rho={rho[0]:.4f} t={time.time()-t0:.1f}', flush=True)
    calc.shutdown(); shutil.rmtree(f, ignore_errors=True)
    np.savez(out/'eig.npz', energy=[r[0] for r in R], rho=[r[1] for r in R])
