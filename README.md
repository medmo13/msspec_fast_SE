# msspec_fast_SE

Edge-state dynamic programming for the multiple-scattering series expansion of MsSpec (photoelectron diffraction).
The path sum of each scattering order is computed by a recursion over directed edges (pairs of consecutive atoms)
in the Rehr–Albers separable representation, at a cost of order N³ N_λ² per scattering order instead of (N−1)ⁿ paths.

## Contents

| folder | what it holds |
|---|---|
| `code/` | MsSpec (Python 3 + Fortran) with the edge recursion in `src/msspec/spec/fortran/phd_se_noso_nosp_nosym/edgedp.f` and the path regrouping in `pathfast.f` |
| `benchmark/` | the speed campaign: `speed.py` (runner), `speed_an.py` (summary), `timeout_runs.py` (runs stopped after 120 s), `speed_lazy.py` (the pass at scattering order 2), `run_stereo.py` and `stereo_full.sh` (stereographic maps, one run per method, used for agreement only), `one.sh` (one timed process, `/usr/bin/time -v`), `run_se.py` (one calculation) |
| `paper_data/data/` | results of all runs (`full_records.jsonl`, `full_summary*.csv`, `order2_records.jsonl`, `order2_summary.csv`, `all_records.jsonl`, `timeout_records.jsonl`, `ke.json`, `stream.json`), polar scans (`scans/*.npy`) and stereographic maps (`stereo/*.npz`) of the comparison figures |
| `paper_data/scripts/` | scripts that write every number (`make_numbers.py`), figure (`figs.py`, `scans.py`, `stereo.py`) and table (`make_supp_table.py`) of the paper |
| `paper_data/figures/` | the plotted values of every figure, as CSV |

## Use

Build the series-expansion module (see `code/BUILD_SE.md`), then switch the edge recursion on with

```bash
export MSSPEC_EDGEDP=1            # use the edge recursion when the checks pass (else the path enumeration runs)
export MSSPEC_EDGEDP_MAXGB=1.5    # memory budget of the triple table; above it the table is streamed
export OMP_NUM_THREADS=8
```

At scattering order 2 only the triples that start at the emitter are computed and no table is built
(`MSSPEC_EDGEDP_LAZY2=0` switches this off). The triple table is kept after a calculation and used again by the next
calculation in the same Python process when the cluster, energy, t-matrices and settings are the same
(`MSSPEC_EDGEDP_CACHE=0` switches this off).

The edge recursion is used for the series-expansion PED module without spin–orbit, spin polarisation or symmetry,
Rehr–Albers truncation order 1 to 8, scattering order ≥ 2, without the plane-wave and distance filters.

## Comparison figures

The polar-scan and stereographic comparisons of the three methods are rebuilt from the stored data with

```bash
python paper_data/scripts/scans.py
python paper_data/scripts/stereo.py stfull Al_fcc:3:1:6,Ni_fcc:4:1:4,Fe_bcc:5:3:4,Al_fcc:5:8:3
```

## Licence

GPLv3, as MsSpec (`code/license.txt`).
