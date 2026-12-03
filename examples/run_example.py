"""Test run of the series expansion in MsSpec: Cu(001) cluster of 4 planes (50 atoms), Cu 2p emission at 297 eV, polar scan, lmax 12,
Rehr-Albers order 3, scattering order 4.
Usage: python run_example.py <mode> <outdir>
  mode = enumeration : series by path enumeration (sets MSSPEC_EDGEDP=0)
         recursion   : series by the edge recursion (sets MSSPEC_EDGEDP=1)
         inversion   : full matrix inversion (reference without a series; needs the path-enumeration tree of baselines/ in PYTHONPATH)
Writes <outdir>/<mode>.csv with the columns theta_deg, intensity (the same polar scan as in the reference/ folder). Typical time: seconds."""
import sys, os, pathlib, shutil, time, csv
mode, out = sys.argv[1], pathlib.Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
assert mode in ('enumeration', 'recursion', 'inversion')
os.environ['MSSPEC_EDGEDP'] = '1' if mode == 'recursion' else '0'
t0 = time.time()
from msspec.calculator import MSSPEC
from msspec.utils import hemispherical_cluster, get_atom_index
from ase.build import bulk
cl = hemispherical_cluster(bulk('Cu', crystalstructure='fcc', a=3.615), planes=4, emitter_plane=2)
cl.absorber = get_atom_index(cl, 0, 0, 0)
f = out/f'calc_{mode}'; shutil.rmtree(f, ignore_errors=True)
calc = MSSPEC(spectroscopy='PED', algorithm='inversion' if mode == 'inversion' else 'expansion', folder=str(f))
calc.tmatrix_parameters.set_parameter('lmax_mode', 'imposed'); calc.tmatrix_parameters.set_parameter('lmaxt', 12)
if mode != 'inversion':
    calc.calculation_parameters.set_parameter('RA_cutoff', 3); calc.calculation_parameters.set_parameter('scattering_order', 4)
calc.set_atoms(cl)
d = calc.get_theta_scan(level='2p', kinetic_energy=297.0)['theta scan [0]']
with open(out/f'{mode}.csv', 'w', newline='') as g:
    w = csv.writer(g); w.writerow(['theta_deg', 'intensity'])
    w.writerows(zip(d['theta'][:], d['cross_section'][:]))
print(f'{mode}: {len(cl)} atoms, wall time {time.time()-t0:.1f} s, written {out/(mode+".csv")}')
calc.shutdown(); shutil.rmtree(f, ignore_errors=True)
