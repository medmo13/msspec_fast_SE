"""Build the two path-by-path baseline source trees next to the edge-DP code, in work/trees/{vanilla,parallel}/src.

vanilla : MsSpec path enumeration, one thread. baselines/vanilla/src is the MsSpec Python 3 tree with the
          corrections described in README.md; options.mk and the phase-shift code (msspec/phagen/fortran) are taken from code/src,
          so that the compiler flags and the phase-shift library are the same as for the edge DP.
parallel: code/src without edgedp.f, with the path enumeration of the OpenMP code (baselines/parallel overlay).
Usage: python baselines/make_trees.py   (then build each tree like code/src, see code/BUILD_SE.md)"""
import pathlib, shutil
H = pathlib.Path(__file__).resolve().parents[1]; SRC = H/'code/src'; OUT = H/'work/trees'
F = pathlib.Path('msspec/spec/fortran')
IGN = shutil.ignore_patterns('build', '*.o', '*.mod', '*.so*', '__pycache__', '*.pyc', '*.egg-info', '*.bak')

def fresh(p):
    if p.exists(): shutil.rmtree(p)
    p.parent.mkdir(parents=True, exist_ok=True)

v = OUT/'vanilla/src'; fresh(v)
shutil.copytree(H/'baselines/vanilla/src', v, ignore=IGN)
shutil.copy(SRC/'options.mk', v/'options.mk')
shutil.copytree(SRC/'msspec/phagen/fortran', v/'msspec/phagen/fortran', ignore=IGN, dirs_exist_ok=True)   # same phase-shift code and build

p = OUT/'parallel/src'; fresh(p)
shutil.copytree(SRC, p, ignore=IGN)
(p/F/'phd_se_noso_nosp_nosym/edgedp.f').unlink()
shutil.copytree(H/'baselines/parallel', p, dirs_exist_ok=True)
print('wrote', v, 'and', p)
