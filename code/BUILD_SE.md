# Building the series-expansion module

Needs gfortran (tested with 15.2.0), make, Python 3 with numpy, setuptools and the other requirements of MsSpec
(`src/pip.freeze`). From the folder `code`, with the Python of that environment on `PATH`:

    make pybinding NO_VENV=1 PYTHON=python

Do not use `make -j`: the modules share one build folder and the parallel build fails. This builds the phase-shift library (`libphagen.so`) and the Fortran modules, among them
`src/msspec/spec/fortran/_phd_se_noso_nosp_nosym.so`. The path-search, matrix and summation routines of this
module (list `OMP_SRCS` in `phd_se_noso_nosp_nosym.mk`) are compiled with `-O3 -march=native -ffast-math -fopenmp`,
all other routines with `-O2 -ffast-math`; the phase-shift library is serial and compiled with `-O2`.

Run with `PYTHONPATH=<repository>/code/src`. Set `MSSPEC_EDGEDP=1` to use the edge recursion (see the top-level README).

Notes:
- The Makefile has no module dependencies. After editing a Fortran module (`memalloc/modules.f`, `omp_se_mod.f`,
  `pathfast.f`, `stage_mod.f`), delete the build folder `src/msspec/spec/fortran/build` and build again.
- `edgedp.f` has lines longer than 72 columns and is compiled with `-ffixed-line-length-132`; `pathfast.f` is listed
  before `edgedp.f` because `edgedp.f` uses its module.
- `MSSPEC_EDGEDP_MAXGB` (default 1.5) is the memory budget of the triple table; above it the table is streamed.
  `MSSPEC_EDGEDP_STREAM=1` forces streaming. Results are identical in every mode.

## Baselines for the benchmark

`python baselines/make_trees.py` writes two further source trees, `work/trees/vanilla/src` (MsSpec path enumeration
on one thread) and `work/trees/parallel/src` (path enumeration with OpenMP over eight threads). Build each tree in its
`src` folder with the same command as above (`cd work/trees/vanilla/src && make pybinding NO_VENV=1 PYTHON=python`).
`benchmark/one.sh` selects a tree with the variable `TREE` (for example `TREE=work/trees/vanilla/src`).
