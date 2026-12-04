# Example: Cu(001) cluster, Cu 2p, polar scan

`run_example.py` runs the same copper cluster (4 planes, 50 atoms, emitter in plane 3, 297 eV, lmax 12, Rehr-Albers order 3,
scattering order 4) three ways. `reference/` holds the outputs that these runs gave on the authors' machine.

Build the code first (`code/BUILD_SE.md`).

```bash
export PYTHONPATH=$PWD/../code/src OMP_NUM_THREADS=4
python run_example.py enumeration out      # series, path by path
python run_example.py recursion  out      # series, edge recursion (MSSPEC_EDGEDP=1 is set by the script)
python compare.py out/recursion.csv out/enumeration.csv     # reference run: max|a-b|/peak = 6.5e-06
```
The full matrix inversion (`inversion` mode) needs the baseline tree: build it with `python baselines/make_trees.py` (it writes `work/trees/vanilla/src`; build that tree like `code/src`) and put
`work/trees/vanilla/src` first in `PYTHONPATH`; set `ulimit -s unlimited` and `OMP_STACKSIZE=512M`.
`python compare.py out/recursion.csv reference/inversion.csv` then gives the difference between the series and the inversion for this cluster.

Reference values from the files in `reference/`: recursion against enumeration, largest difference divided by the peak 6.5e-06;
recursion against inversion, relative L2 difference of the peak-normalised scans 0.21 (series of scattering order 4, Rehr-Albers order 3).
Wall times on a laptop with 4 threads: enumeration 7 s, recursion 1 s, inversion 27 s.
