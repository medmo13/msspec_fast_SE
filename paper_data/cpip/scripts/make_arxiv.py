"""Build the arXiv source package: one document (the supplement becomes the appendices), comments removed,
only the files that are needed (tex inputs, included figures, .bbl). Compiles it in an empty directory with
pdflatex only and writes work/arxiv_<v>.tar.gz and paper_arxiv_<v>.pdf."""
import pathlib, re, shutil, subprocess, sys, tarfile, os
H = pathlib.Path(__file__).resolve().parents[1]; v = sys.argv[1]; W = H/'work'/f'arxiv_{v}'; T = H/'work/tmp'
env = dict(os.environ, TMPDIR=str(T))
shutil.rmtree(W, ignore_errors=True); src = W/'src'; (src/'figures').mkdir(parents=True)
def strip(t):
    out = []
    for line in t.split('\n'):
        if re.match(r'\s*%', line): continue
        out.append(re.sub(r'(?<!\\)%.*', '%', line))
    return '\n'.join(out)
main = (H/'main.tex').read_text(); flag = r'\ifdefined\arxivbuild\arxivtrue\fi'; assert main.count(flag) == 1
files = {'ms.tex': main.replace(flag, r'\arxivtrue')}
todo = ['ms.tex']
while todo:
    t = strip(files[todo.pop()])
    for n in re.findall(r'\\input\{([^}]+)\}', t):
        n = n if n.endswith('.tex') else n + '.tex'
        if n not in files: files[n] = (H/n).read_text(); todo.append(n)
figs = set()
for n, t in files.items():
    t = strip(t)
    for f in re.findall(r'\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}', t):
        figs.add(f); t = t.replace('{' + f + '}', '{figures/' + f + '}')
    (src/n).write_text(t.replace('\\graphicspath{{figures/}}\n', ''))
for f in sorted(figs): shutil.copy(H/'figures'/f, src/'figures'/f)
shutil.copy(H/'elsarticle.cls', src/'elsarticle.cls')   # shipped so that the package builds on its own
# bibliography: bibtex in a separate scratch copy, ship only the .bbl
S = W/'bib'; shutil.copytree(src, S); shutil.copy(H/'refs.bib', S); shutil.copy(H/'elsarticle-num.bst', S)
def run(cmd, d):
    r = subprocess.run(cmd, cwd=d, env=env, capture_output=True); 
    if r.returncode: sys.exit(f'FAILED {cmd} in {d}\n' + r.stdout.decode(errors='replace')[-3000:])
run(['pdflatex', '-interaction=nonstopmode', '-halt-on-error', 'ms.tex'], S); run(['bibtex', 'ms'], S)
shutil.copy(S/'ms.bbl', src/'ms.bbl')
tgz = H/'work'/f'arxiv_{v}.tar.gz'
with tarfile.open(tgz, 'w:gz') as z:
    for p in sorted(src.rglob('*')):
        if p.is_file(): z.add(p, arcname=str(p.relative_to(src)))
# test: unpack into an empty directory, pdflatex only
E_ = W/'test'; E_.mkdir()
with tarfile.open(tgz) as z: z.extractall(E_, filter='data'); names = z.getnames()
for _ in range(4): run(['pdflatex', '-interaction=nonstopmode', '-halt-on-error', 'ms.tex'], E_)
log = (E_/'ms.log').read_text(errors='replace')
print('files', len(names), names)
print('bad file names', [n for n in names if not re.fullmatch(r'[A-Za-z0-9_+\-.,=/]+', n)])
print('log lines', [l for l in log.split('\n') if re.search(r'undefined|Overfull|multiply|Float too large|Rerun', l)][:20])
txt = subprocess.run(['pdftotext', str(E_/'ms.pdf'), '-'], capture_output=True, text=True).stdout
print('?? count', txt.count('??'))
print('comment lines left', sum(1 for n in names if n.endswith('.tex') for l in (src/n).read_text().split('\n') if re.search(r'(?<!\\)%.+', l)))
shutil.copy(E_/'ms.pdf', H/f'paper_arxiv_{v}.pdf'); print(tgz, tgz.stat().st_size, 'bytes')
print(subprocess.run(['pdfinfo', str(H/f'paper_arxiv_{v}.pdf')], capture_output=True, text=True).stdout)
