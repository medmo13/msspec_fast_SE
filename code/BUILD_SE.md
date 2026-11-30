# Building the SE module (edgedp_omp)

From a clean state (remove `src/msspec/spec/fortran/build` first):

    export PATH=/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/fresh/.venv/bin:$PATH
    cd edgedp_omp/src/msspec/spec/fortran
    make -f phd_se_noso_nosp_nosym.mk obj NATIVE=1 PYTHON=python
    cd ../../../.. && python build_se_only.py     # i.e. cd edgedp_omp

Result: `src/msspec/spec/fortran/_phd_se_noso_nosp_nosym.so`.

Notes:
- `edgedp.f` is in OMP_SRCS (both in the .mk and in build_se_only.py) and is
  compiled with `-fopenmp -ffixed-line-length-132` (it has lines > 72 columns).
- `pathfast.f` is listed before `edgedp.f` in the .mk source order because
  edgedp.f USEs module PATHFAST_MOD.
- `build_se_only.py` only recompiles objects whose source is newer than the
  object; it never builds missing objects, so run `make ... obj` first.
- Objects use `-O3 -march=native -ffast-math` (options.mk); the final f2py
  link uses `--opt=-O2 -fopenmp`.
- `build_se_only.py` recompiles stale OMP objects with the SAME flags as the
  .mk: it reads `GFORTRAN_FFLAGS` from `src/options.mk`
  (`-O3 -march=native -ffast-math -fopenmp`, plus `-ffixed-line-length-132` for
  edgedp.f); non-OMP objects get `-O2 -ffast-math`. (It used `-O2` before,
  which changed output at 5e-7 relative to `make obj`.) It prints the flags.
- The Makefile has no module dependencies. After editing a module (for example
  `memalloc/modules.f`, `omp_se_mod.f`, `pathfast.f`, `stage_mod.f`), delete the
  `.o` of EVERY file that USEs it (`grep -il "USE <MODULE>"`), then run
  `make ... obj` again; otherwise objects compiled against the old `.mod`
  silently mismatch.

## Edge-DP memory budget (2026-11-21)
- `MSSPEC_EDGEDP_MAXGB` (GB, default 1.5): the triple table is stored whole if it fits;
  otherwise the DP streams and keeps as many per-atom slabs as fit (built once, reused
  every order). Results are identical in every mode. The DP turns itself OFF if the
  state arrays alone exceed twice the budget.
- `MSSPEC_EDGEDP_STREAM=1` forces streaming (for tests).
- Example: 183 atoms, RA 3 needs a 4.9 GB table; `MSSPEC_EDGEDP_MAXGB=8` keeps it whole.
