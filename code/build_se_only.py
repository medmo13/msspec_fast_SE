import pathlib, os, sys, shutil, glob
from numpy.f2py._backends import _meson as M
from numpy.f2py import f2py2e

ROOT = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/edgedp_omp/src/msspec/spec/fortran")
VENV = "/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/fresh/.venv/bin"
os.chdir(ROOT)

def fixed_prepare_objects(mname, objects, bdir):
    print(f"[{mname}] objects to copy: {len(objects)}")
    for obj in objects:
        src = pathlib.Path(obj); dst = pathlib.Path(bdir) / obj
        dst.parent.mkdir(parents=True, exist_ok=True)
        if src.exists() and src.is_file(): shutil.copy(src, dst)
    bd = pathlib.Path(bdir) / "build"; bd.mkdir(parents=True, exist_ok=True)
    n = 0
    for mod in ROOT.glob("build/**/*.mod"):
        shutil.copy(mod, bd); n += 1
    print(f"[{mname}] copied {n} .mod files")

M._prepare_objects = fixed_prepare_objects

shared = [str(ROOT / "memalloc/djprof_mod.f"), str(ROOT / "memalloc/dim_mod.f"), str(ROOT / "memalloc/modules.f"), str(ROOT / "memalloc/allocation.f")]
shared += glob.glob(str(ROOT / "cluster_gen/*.f"))
shared += glob.glob(str(ROOT / "common_sub/*.f"))
shared += glob.glob(str(ROOT / "renormalization/*.f"))
shared = [str(p) for p in shared]

def bpath(s_rel):
    return (pathlib.Path("build") / pathlib.Path(s_rel).with_suffix(".o")).as_posix()

# Objects that must be recompiled with -fopenmp (must match phd_se_noso_nosp_nosym.mk)
OMP_SRCS = {
    "memalloc/modules.f", "common_sub/stage_mod.f",
    "phd_se_noso_nosp_nosym/omp_se_mod.f",
    "phd_se_noso_nosp_nosym/findpaths1.f",
    "phd_se_noso_nosp_nosym/findpaths2.f",
    "phd_se_noso_nosp_nosym/findpaths3.f",
    "phd_se_noso_nosp_nosym/findpaths4.f",
    "phd_se_noso_nosp_nosym/findpaths5.f",
    "phd_se_noso_nosp_nosym/matdif.f",
    "phd_se_noso_nosp_nosym/pathfast.f",
    "phd_se_noso_nosp_nosym/pathop.f",
    "phd_se_noso_nosp_nosym/phddif_se.f",
    "phd_se_noso_nosp_nosym/do_main.f",
    "common_sub/read_data.f",
    "common_sub/uj_sq.f",
    "phd_se_noso_nosp_nosym/edgedp.f",
}

def _read_omp_flags():
    import re
    txt = (ROOT.parent.parent.parent / "options.mk").read_text()
    m = re.search(r"^GFORTRAN_FFLAGS\s*=\s*(.*)$", txt, re.M)
    fl = m.group(1).split()
    if "-fopenmp" not in fl:
        fl.append("-fopenmp")
    return fl

OMP_FLAGS = _read_omp_flags()
print("[build_se_only] OMP recompile flags:", " ".join(OMP_FLAGS))

def recompile_stale(s_rel):
    src = pathlib.Path(s_rel)
    obj = pathlib.Path(bpath(s_rel))
    if not src.exists():
        return 0
    fver = src.stat().st_mtime
    if not obj.exists():
        # Missing object: leave to the normal "MISSING OBJECTS" path (do not
        # try to compile here — module dependencies may not be ready).
        return 0
    over = obj.stat().st_mtime
    if fver <= over:
        return 0
    # Same flags as the .mk: OMP objects get GFORTRAN_FFLAGS from options.mk
    # (which already contain -fopenmp); all others -O2 -ffast-math.
    if s_rel in OMP_SRCS:
        flags = list(OMP_FLAGS)
    else:
        flags = ["-O2", "-ffast-math"]
    if s_rel == "phd_se_noso_nosp_nosym/edgedp.f":
        flags += ["-ffixed-line-length-132"]
    argv = ["gfortran"] + flags + ["-J", "build", "-I", "build", "-fPIC", "-o", str(obj), "-c", str(src)]
    print(f"[recompile] {s_rel} (src {fver:.0f} > obj {over:.0f})", flush=True)
    r = subprocess.run(argv)
    if r.returncode != 0:
        print(f"[recompile] FAILED for {s_rel} (continuing with stale object)")
        return 0
    return 1

import subprocess
n_recompiled = 0

specs = [
    ("_phd_se_noso_nosp_nosym", shared + glob.glob(str(ROOT / "phd_se_noso_nosp_nosym/*.f")), "phd_se_noso_nosp_nosym/main.f", "_phd_se_noso_nosp_nosym.so"),
    ("_phd_mi_noso_nosp_nosym", shared + [s for s in glob.glob(str(ROOT / "phd_mi_noso_nosp_nosym/*.f")) if "lapack_axb" not in s], "phd_mi_noso_nosp_nosym/main.f", "_phd_mi_noso_nosp_nosym.so"),
    ("_phd_ce_noso_nosp_nosym", shared + [s for s in glob.glob(str(ROOT / "phd_ce_noso_nosp_nosym/*.f")) if "lapack_axb" not in s], "phd_ce_noso_nosp_nosym/main.f", "_phd_ce_noso_nosp_nosym.so"),
    ("_eig_mi", [s for s in shared + glob.glob(str(ROOT / "eig/common/*.f")) if "lapack_eig" not in s] + glob.glob(str(ROOT / "eig/mi/*.f")), "eig/mi/main.f", "_eig_mi.so"),
    ("_eig_pw", shared + glob.glob(str(ROOT / "eig/common/*.f")) + glob.glob(str(ROOT / "eig/pw/*.f")), "eig/pw/main.f", "_eig_pw.so"),
    ("_comp_curves", [str(ROOT / "treatment/comp_curves.f")], "treatment/main.f", "_comp_curves.so"),
]

for mod, srcs, main_f, so_out in specs[:1]:
    main_rel = pathlib.Path(main_f).as_posix()
    rel_srcs = [str(pathlib.Path(s).relative_to(ROOT)) for s in srcs]
    for r in rel_srcs:
        n_recompiled += recompile_stale(r)
    srcs = [s for s in srcs if pathlib.Path(s).relative_to(ROOT).as_posix() != main_rel]
    objs = [bpath(pathlib.Path(s).relative_to(ROOT).as_posix()) for s in srcs]
    missing = [s for s in objs if not pathlib.Path(s).exists()]
    if missing:
        print(f"[{mod}] MISSING OBJECTS: {missing[:6]}")
        continue
    print(f"\n===== [{mod}] {len(objs)} objects =====", flush=True)
    argv = ["f2py", "--f77exec=gfortran", "--f90exec=gfortran", "--opt=-O2 -fopenmp", "-llapack", "-lgomp",
            "-Ibuild", "-m", mod, "-c"] + objs + [str(pathlib.Path(main_f))]
    old = sys.argv
    try:
        sys.argv = argv
        f2py2e.main()
    except SystemExit as e:
        print(f"[{mod}] exited {e.code}")
    sys.argv = old
    cand = sorted(glob.glob(str(ROOT / (mod + "*.so"))), key=os.path.getmtime, reverse=True)
    if cand and pathlib.Path(cand[0]).exists():
        shutil.copy(cand[0], ROOT / so_out)
        print(f"[{mod}] -> {so_out}")
    else:
        print(f"[{mod}] build produced no .so")
