"""Stereographic version of run_se.py: same cluster and settings, get_theta_phi_scan over theta 0..90 (NT points)
and phi 0..360 (NP points), as in research_symmetric_inversion/ped_stereo/methods_scan.py. Saves stereo.npz (th, ph, cs).
One end-to-end SE run for one material. Usage: run_mat.py <tag> <planes> <order> <outdir>
Materials as in scripts/bench_materials.py. Env: PYTHONPATH, OMP_NUM_THREADS, MSSPEC_EDGEDP."""
import sys, time, pathlib, shutil
import numpy as np
M = {'Al_fcc':('fcc',4.05,None),'Si_dia':('diamond',5.431,None),'Ti_hcp':('hcp',2.951,4.686),
 'V_bcc':('bcc',3.024,None),'Cr_bcc':('bcc',2.885,None),'Fe_bcc':('bcc',2.856,None),
 'Co_hcp':('hcp',2.507,4.070),'Ni_fcc':('fcc',3.524,None),'Cu_fcc':('fcc',3.615,None),'Zn_hcp':('hcp',2.665,4.947)}
tag, planes, order, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), pathlib.Path(sys.argv[4])
out.mkdir(parents=True, exist_ok=True)
t0 = time.time()
from msspec.calculator import MSSPEC
from msspec.utils import hemispherical_cluster, get_atom_index
from ase.build import bulk
st, a, c = M[tag]
kw = dict(crystalstructure=st, a=a); 
if c: kw['c'] = c
solid = bulk(tag.split('_')[0], **kw)
cl = hemispherical_cluster(solid, planes=planes, emitter_plane=2)
cl.absorber = get_atom_index(cl, 0, 0, 0)
f = out / 'calc'
if f.exists(): shutil.rmtree(f)
calc = MSSPEC(spectroscopy='PED', algorithm='expansion', folder=str(f))
calc.calculation_parameters.set_parameter('scattering_order', order)
import os
if os.environ.get('RA'): calc.calculation_parameters.set_parameter('RA_cutoff', int(os.environ['RA']))
if os.environ.get('LMAXT'):
    calc.tmatrix_parameters.set_parameter('lmax_mode','imposed'); calc.tmatrix_parameters.set_parameter('lmaxt',int(os.environ['LMAXT']))
calc.set_atoms(cl)
NT, NP = int(os.environ.get('NT', 46)), int(os.environ.get('NP', 181))
ds = calc.get_theta_phi_scan(level='2p', theta=np.linspace(0, 90, NT), phi=np.linspace(0, 360, NP),
                             malloc={'NPH_M': 200000}).get_last_dset()
t = time.time() - t0
th, ph = np.array(ds.theta, dtype=np.float64), np.array(ds.phi, dtype=np.float64)
cs = np.array(ds.cross_section, dtype=np.float64)
np.savez(out / 'stereo.npz', th=th, ph=ph, cs=cs, NT=NT, NP=NP)
print(f'STEREO points={cs.size} NT={NT} NP={NP}', flush=True)
print(f'RESULT mat={tag} natoms={len(cl)} planes={planes} order={order} t={t:.3f} peak={np.abs(cs).max():.6g} finite={bool(np.isfinite(cs).all())}', flush=True)
calc.shutdown(); shutil.rmtree(f, ignore_errors=True)
