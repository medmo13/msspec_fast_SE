# Source of the CPiP article (self-contained)

`main.tex` (article) and `supp.tex` + `supp_body.tex` (supplement) with `refs.bib`, the class and style files, `numbers.tex` and
`numbers_phys.tex` (every number of the text, written by `scripts/make_numbers.py` and `scripts/make_phys.py`), the table files
`tab_*.tex`, `figures/` (PDF, PNG and the CSV of every plotted curve) and `data/` (results of all runs). Build order:
`pdflatex supp; pdflatex main; bibtex main; pdflatex supp; pdflatex main; pdflatex main`. `scripts/make_arxiv.py <tag>` builds the
single-document arXiv package. Scripts are run from this folder, e.g. `python scripts/make_phys.py` rewrites `numbers_phys.tex`
and `figures/fig_conv.*` and `figures/fig_edac.*` from `data/phys/`.
