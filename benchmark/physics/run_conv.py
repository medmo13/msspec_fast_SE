"""Convergence of the multiple-scattering series with the scattering order and the Rehr-Albers truncation order.
Usage: run_conv.py <planes> <ν list> <order list> <outdir>   (copper, fcc (001) hemispherical cluster, emitter in plane 3)
       Env: KE (eV, default of get_theta_scan if unset), LMAXT (default 12), MSSPEC_EDGEDP=1 for the edge recursion.
Writes <outdir>/conv.npz (theta, cs[ν, order, theta], times[ν, order]) and prints one line per run.
Each order is a new calculation in the same process; the edge recursion reuses the triple table of the previous one (table cache). Times are end to end per calculation."""
import sys, os, time, pathlib, shutil
import numpy as np
planes = int(sys.argv[1]); NUS = [int(x) for x in sys.argv[2].split(',')]; ORD = [int(x) for x in sys.argv[3].split(',')]
out = pathlib.Path(sys.argv[4]); out.mkdir(parents=True, exist_ok=True)
from msspec.calculator import MSSPEC
from msspec.utils import hemispherical_cluster, get_atom_index
from ase.build import bulk
cl = hemispherical_cluster(bulk('Cu', crystalstructure='fcc', a=3.615), planes=planes, emitter_plane=2)
cl.absorber = get_atom_index(cl, 0, 0, 0)
ke = os.environ.get('KE'); lmax = int(os.environ.get('LMAXT', 12))
CS = np.full((len(NUS), len(ORD), 141), np.nan); T = np.full((len(NUS), len(ORD)), np.nan); th = None
for i, nu in enumerate(NUS):
    for j, n in enumerate(ORD):
        f = out/f'calc_nu{nu}_o{n}'; shutil.rmtree(f, ignore_errors=True)
        calc = MSSPEC(spectroscopy='PED', algorithm='expansion', folder=str(f))
        calc.calculation_parameters.set_parameter('RA_cutoff', nu)
        calc.tmatrix_parameters.set_parameter('lmax_mode', 'imposed'); calc.tmatrix_parameters.set_parameter('lmaxt', lmax)
        calc.set_atoms(cl)
        calc.calculation_parameters.set_parameter('scattering_order', n)
        t0 = time.time()
        d = calc.get_theta_scan(level='2p', kinetic_energy=float(ke)) if ke else calc.get_theta_scan(level='2p')
        T[i, j] = time.time() - t0; ds = d['theta scan [0]']
        CS[i, j] = ds['cross_section'][:].astype(np.float64); th = np.array(ds['theta'][:], dtype=np.float64)
        print(f'CONV nu={nu} order={n} natoms={len(cl)} t={T[i, j]:.2f} peak={np.abs(CS[i, j]).max():.6g}', flush=True)
        np.savez(out/'conv.npz', theta=th, cs=CS, times=T, nus=NUS, orders=ORD)
        calc.shutdown(); shutil.rmtree(f, ignore_errors=True)
