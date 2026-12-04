# Precision test (Sec. S5 of the article)

`run_all.sh <variant> <planes> <order>` runs one Al(fcc) cluster of 3 or 4 planes (default Rehr-Albers order, see `run_cell.py`) with one thread:
`sgl` single-precision enumeration (the release code without the recursion), `dp` single-precision recursion, `dpd` recursion with
double-precision states and table (`dpd.patch`), `dbl` double-precision enumeration (`dbl.patch`, the reference). The patches are
`diff -ru` of the variants against the source tree from which the release was derived (paths in the patch headers are those of the
authors' working folders). `analyze.py` computes `summary.csv` (largest difference to `dbl` divided by the peak of `dbl`);
`paper_data/cpip/scripts/make_prec_table.py` turns it into the table of the supplement.
