"""Full inversion of the multiple-scattering matrix (exact spherical-wave propagator, same cluster, phase shifts and lmax as run_conv.py).
Usage: run_inv.py <planes> <outdir>.  Env: KE, LMAXT (default 12). Writes <outdir>/inv.npz (theta, cs) and prints the end-to-end time."""
import sys, os, time, pathlib, shutil
import numpy as np
t0 = time.time(); planes = int(sys.argv[1]); out = pathlib.Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
from msspec.calculator import MSSPEC
from msspec.utils import hemispherical_cluster, get_atom_index
from ase.build import bulk
cl = hemispherical_cluster(bulk('Cu', crystalstructure='fcc', a=3.615), planes=planes, emitter_plane=2)
cl.absorber = get_atom_index(cl, 0, 0, 0)
ke = os.environ.get('KE'); lmax = int(os.environ.get('LMAXT', 12))
f = out/'calc'; shutil.rmtree(f, ignore_errors=True)
calc = MSSPEC(spectroscopy='PED', algorithm='inversion', folder=str(f))
calc.tmatrix_parameters.set_parameter('lmax_mode', 'imposed'); calc.tmatrix_parameters.set_parameter('lmaxt', lmax)
calc.set_atoms(cl)
d = calc.get_theta_scan(level='2p', kinetic_energy=float(ke)) if ke else calc.get_theta_scan(level='2p')
t = time.time() - t0; ds = d['theta scan [0]']
cs = ds['cross_section'][:].astype(np.float64); th = np.array(ds['theta'][:], dtype=np.float64)
np.savez(out/'inv.npz', theta=th, cs=cs)
print(f'INV natoms={len(cl)} lmax={lmax} t={t:.2f} peak={np.abs(cs).max():.6g}', flush=True)
calc.shutdown(); shutil.rmtree(f, ignore_errors=True)
