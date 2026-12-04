"""One end-to-end MsSpec SE run. Usage: run_cell.py <planes> <order> <outdir> [theta_step]
Environment: PYTHONPATH selects the tree, OMP_NUM_THREADS, MSSPEC_EDGEDP.
Timer covers calculator creation, set_atoms and get_theta_scan (PHAGEN included).
"""
import sys, time, hashlib, pathlib, shutil
import numpy as np

planes = int(sys.argv[1]); order = int(sys.argv[2]); out = pathlib.Path(sys.argv[3])
out.mkdir(parents=True, exist_ok=True)
t0 = time.time()
from msspec.calculator import MSSPEC
from msspec.utils import hemispherical_cluster, get_atom_index
from ase.build import bulk
import msspec
solid = bulk('Al', crystalstructure='fcc', a=4.05)
cluster = hemispherical_cluster(solid, planes=planes, emitter_plane=2)
cluster.absorber = get_atom_index(cluster, 0, 0, 0)
import os
if os.environ.get('BINARY') == '1':
    sy = cluster.get_chemical_symbols()
    zz = cluster.get_positions()[:, 2]
    zmin = zz.min()
    for i in range(len(sy)):
        if zz[i] < zz.max() - 1e-3 and abs(zz[i]-zmin) < 1e-3:
            sy[i] = 'Cu'
    cluster.set_chemical_symbols(sy)
folder = out / 'calc'
if folder.exists():
    shutil.rmtree(folder)
calc = MSSPEC(spectroscopy='PED', algorithm='expansion', folder=str(folder))
calc.calculation_parameters.set_parameter('scattering_order', order)
if os.environ.get('DEBYE') == '1':
    cp = calc.calculation_parameters
    cp.set_parameter('use_debye_model', True)
    cp.set_parameter('temperature', 300)
    cp.set_parameter('debye_temperature', 428)
if os.environ.get('PATHFILT'):
    calc.calculation_parameters.set_parameter('path_filtering', os.environ['PATHFILT'])
calc.set_atoms(cluster)
data = calc.get_theta_scan(level='2p')
t = time.time() - t0
cs = data['theta scan [0]']['cross_section'][:].astype(np.float64)
np.save(out / 'cs.npy', cs)
np.save(out / 'theta.npy', np.asarray(data['theta scan [0]']['theta'][:], dtype=np.float64))
print(f'RESULT tree={pathlib.Path(msspec.__file__).parent} natoms={len(cluster)} planes={planes} '
      f'order={order} time_end_to_end={t:.4f}s norm={np.linalg.norm(cs):.10g} '
      f'sha={hashlib.sha256(cs.tobytes()).hexdigest()[:16]}', flush=True)
calc.shutdown()
shutil.rmtree(folder, ignore_errors=True)
