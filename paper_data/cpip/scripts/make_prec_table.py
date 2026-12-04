"""tab_prec.tex from data/phys/precision_summary.csv (precision/analyze.py of the repository)."""
import csv, pathlib
H = pathlib.Path(__file__).resolve().parents[1]
r = list(csv.DictReader(open(H/'data/phys/precision_summary.csv')))
L = ['\\begin{tabular}{@{}lrrrr@{}}\\toprule', 'case & single enumeration & single recursion & double recursion & peak of reference\\\\\\midrule']
for x in r: L.append(f"{x['case']} & {float(x['err_single_enum']):.2e} & {float(x['err_single_DP']):.2e} & {float(x['err_DPD']):.2e} & {float(x['peak_judge']):.3g}\\\\")
L.append('\\bottomrule\\end{tabular}'); (H/'tab_prec.tex').write_text('\n'.join(L)+'\n'); print(len(r), 'cases')
