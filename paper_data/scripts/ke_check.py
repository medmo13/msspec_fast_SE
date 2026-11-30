"""Print the default kinetic energy (2p level) MsSpec uses for each campaign material."""
import os, tempfile
W = os.path.join(os.path.dirname(__file__), '..', 'work'); os.makedirs(W, exist_ok=True)
tempfile.tempdir = W; print('temp dir', W)
from msspec.calculator import MSSPEC
from msspec.utils import hemispherical_cluster, get_atom_index
from ase.build import bulk
ke = {}
for el, st, a in [('Al','fcc',4.05),('Cu','fcc',3.615),('Ni','fcc',3.524),('Fe','bcc',2.856)]:
    cl = hemispherical_cluster(bulk(el, crystalstructure=st, a=a), planes=3, emitter_plane=2); cl.absorber = get_atom_index(cl,0,0,0)
    c = MSSPEC(spectroscopy='PED', algorithm='expansion', folder=os.path.join(W, 'ke_'+el)); c.set_atoms(cl)
    ke[el] = c._guess_ke('2p'); src = c.source_parameters.get_parameter('energy').value; print(el, 'KE_eV', ke[el], 'source', src); c.shutdown()
import json; json.dump(dict(ke_eV=ke, source_eV=src), open(os.path.join(os.path.dirname(__file__), '..', 'data', 'ke.json'), 'w'), indent=1); print('wrote data/ke.json')
