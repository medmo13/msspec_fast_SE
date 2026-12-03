"""One series-expansion run with the renormalised series (Takatsu et al.). Usage: run_ren.py <planes> <ν> <order> <mode G_n|Sigma_n|none> <outdir>. Env: KE, LMAXT.
Writes <outdir>/cs.npy (polar scan) and prints the peak and the end-to-end time."""
import sys, os, time, pathlib, shutil
import numpy as np
t0 = time.time(); planes, nu, n, mode, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], pathlib.Path(sys.argv[5]); out.mkdir(parents=True, exist_ok=True)
from msspec.calculator import MSSPEC
from msspec.utils import hemispherical_cluster, get_atom_index
from ase.build import bulk
cl = hemispherical_cluster(bulk('Cu', crystalstructure='fcc', a=3.615), planes=planes, emitter_plane=2)
cl.absorber = get_atom_index(cl, 0, 0, 0)
f = out/'calc'; shutil.rmtree(f, ignore_errors=True)
calc = MSSPEC(spectroscopy='PED', algorithm='expansion', folder=str(f))
calc.calculation_parameters.set_parameter('RA_cutoff', nu); calc.calculation_parameters.set_parameter('scattering_order', n)
if mode != 'none': calc.calculation_parameters.set_parameter('renormalization_mode', mode)
calc.tmatrix_parameters.set_parameter('lmax_mode', 'imposed'); calc.tmatrix_parameters.set_parameter('lmaxt', int(os.environ.get('LMAXT', 12)))
calc.set_atoms(cl); ke = os.environ.get('KE')
d = calc.get_theta_scan(level='2p', kinetic_energy=float(ke)) if ke else calc.get_theta_scan(level='2p')
cs = d['theta scan [0]']['cross_section'][:].astype(np.float64); np.save(out/'cs.npy', cs)
print(f'REN mode={mode} natoms={len(cl)} nu={nu} order={n} t={time.time()-t0:.2f} peak={np.abs(cs).max():.6g}', flush=True)
calc.shutdown(); shutil.rmtree(f, ignore_errors=True)
