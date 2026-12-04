"""Write numbers.tex: every number quoted in main.tex and supp.tex.
Inputs: data/full_summary_wall.csv (scripts/wall_summary.py), data/full_records.jsonl, data/timeout_records.jsonl (copied from review/work/testplan by this script),
data/ke.json (scripts/ke_check.py), the Fortran sources (line counts) and the machine (lscpu, versions)."""
import csv, json, pathlib, shutil, statistics as st, subprocess, re, sys
H = pathlib.Path(__file__).resolve().parents[1]; ROOT = H.parents[1]; D = H/'data'
REPO = H.parent if (H.parent/'code').is_dir() else None   # inside the release repository: work in <repo>/work, code in <repo>/code/src
WORK = REPO/'work' if REPO else ROOT/'review/work'; CODE = REPO/'code/src' if REPO else ROOT/'edgedp_omp/src'
for f in ['full_summary.csv', 'full_records.jsonl', 'timeout_records.jsonl']:
    if (WORK/'testplan'/f).exists(): shutil.copy(WORK/'testplan'/f, D/f)
for s, t in [('lz2_records.jsonl', 'order2_records.jsonl'), ('lz2_summary.csv', 'order2_summary.csv')]:   # order-2 rerun
    if (WORK/'testplan'/s).exists(): shutil.copy(WORK/'testplan'/s, D/t)
import subprocess as _sp; _sp.run([sys.executable, str(H/'scripts/wall_summary.py')], check=True)
R = list(csv.DictReader(open(D/'full_summary_wall.csv')))  # times = median wall clock (process start to exit); print('columns:', list(R[0]))
REC = [json.loads(l) for l in open(D/'all_records.jsonl')]   # full_records.jsonl with order 2 replaced (wall_summary.py)
print('record keys:', sorted(set().union(*[r.keys() for r in REC])))
KE = json.load(open(D/'ke.json'))
num = lambda v: float(v) if v and not v.startswith('skip') and v != 'timeout' else None
tout = lambda v: v == 'timeout'
pend = lambda v: bool(v) and v.startswith('skip')   # skipped by the old rule, 120 s rerun not done yet
TODO = lambda s: f'\\TODOnum{{{s}}}'
M = {}
def put(k, v): M[k] = v
def g(v, d=2): return f'{v:.{d}f}'
def sci(v): m, e = f'{v:.1e}'.split('e'); return f'{m}\\times10^{{{int(e)}}}'
MAT = {'Al_fcc': 'Al', 'Cu_fcc': 'Cu', 'Ni_fcc': 'Ni', 'Fe_bcc': 'Fe'}
def case(r): return f"{MAT[r['mat']]}, {r['natoms']}~atoms, $\\nu$={r['RA']}, order~{r['order']}"

runs = [r for r in REC if not r.get('warmup') and not r.get('skipped')]
put('nCases', len(R)); put('nRuns', len(runs)); put('nFail', sum(not r['ok'] for r in runs))
put('nWarm', sum(1 for r in REC if r.get('warmup')))
put('nReps', max(r.get('rep', 0) for r in runs) + 1)
for k, n in [('dp1', 'DpOne'), ('dp8', 'DpEight'), ('van1', 'Van'), ('par8', 'Par')]:
    put(f'nRan{n}', sum(1 for r in R if num(r[k+'_t'])))
    np_ = sum(1 for r in R if pend(r[k+'_t'])); nt = sum(1 for r in R if tout(r[k+'_t']))
    put(f'nTO{n}', TODO(f'{np_} runs pending 120 s rerun') if np_ else nt); print(n, 'timeout', nt, 'pending', np_)
put('nAtomsMax', max(int(r['natoms']) for r in R))
for m, s in MAT.items():
    put(f'atoms{s}', ', '.join(sorted({r['natoms'] for r in R if r['mat'] == m}, key=int)))
    put(f'ke{s}', f"{KE['ke_eV'][s]:.0f}")
put('srcEnergy', f"{KE['source_eV']:.1f}")

# speed-ups, measured pairs only
def sp(a, b):
    rows = [(num(r[a+'_t'])/num(r[b+'_t']), r) for r in R if num(r[a+'_t']) and num(r[b+'_t'])]
    return sorted(rows, key=lambda x: x[0])
for a, b, n in [('van1', 'dp1', 'Van'), ('par8', 'dp8', 'Par'), ('van1', 'par8', 'VP')]:
    s = sp(a, b); print(n, 'n', len(s), 'min', s[0][0], case(s[0][1]), 'max', s[-1][0], case(s[-1][1]))
    put(f'sp{n}Min', g(s[0][0])); put(f'sp{n}Max', g(s[-1][0], 1)); put(f'sp{n}N', len(s))
    put(f'sp{n}MinCase', case(s[0][1])); put(f'sp{n}MaxCase', case(s[-1][1]))
    put(f'sp{n}Below', sum(1 for x, _ in s if x < 1))
    for o in ['2', '6']:
        so = [(x, r) for x, r in s if r['order'] == o]; w = "Two" if o == "2" else "Six"
        if so: put(f'sp{n}MedO{w}', g(st.median(x for x, _ in so))); put(f'sp{n}MedO{w}N', len(so)); put(f'sp{n}MedO{w}Atoms', max(int(r['natoms']) for _, r in so))
    # where the baseline takes over 10 s, is the DP always faster?
    big = [x for x, r in s if num(r[a+'_t']) > 10]
    put(f'sp{n}BigN', len(big)); put(f'sp{n}BigMin', g(min(big), 1)) if big else None
    print(n, 'baseline>10 s:', len(big), 'min speed-up', min(big) if big else None)
    # cases where DP slower: orders and RA
    slow = [r for x, r in s if x < 1]; print(n, 'below 1 by order', {o: sum(r['order'] == o for r in slow) for o in '2346'},
                                          'by RA', {ra: sum(r['RA'] == ra for r in slow) for ra in '1238'},
                                          'max baseline time among them', max(num(r[a+'_t']) for r in slow))
    put(f'sp{n}BelowMaxT', g(max(num(r[a+'_t']) for r in slow), 1))

def row(m, n, ra, o): return next(r for r in R if r['mat'] == m and r['natoms'] == str(n) and r['RA'] == str(ra) and r['order'] == str(o))
a = row('Al_fcc', 83, 1, 4); b = row('Al_fcc', 83, 8, 6)
print('big A', {k: a[k+'_t'] for k in ['dp1', 'dp8', 'van1', 'par8']}); print('big B', {k: b[k+'_t'] for k in ['dp1', 'dp8', 'van1', 'par8']})
put('bigAdpOne', g(num(a['dp1_t']))); put('bigAdpEight', g(num(a['dp8_t']))); put('bigApar', g(num(a['par8_t']), 1))
put('bigAvan', 'timed out' if tout(a['van1_t']) else (g(num(a['van1_t']), 1)+'~s' if num(a['van1_t']) else TODO('rerun pending'))); put('bigAsp', f"{num(a['par8_t'])/num(a['dp8_t']):.0f}")
put('bigBdpOne', g(num(b['dp1_t']), 1)); put('bigBdpEight', g(num(b['dp8_t']), 1)); put('bigBpar', 'timed out' if tout(b['par8_t']) else TODO('rerun pending'))
put('bigBvan', 'timed out' if tout(b['van1_t']) else TODO('rerun pending')); put('bigBthr', g(num(b['dp1_t'])/num(b['dp8_t']), 1))
put('bigBrss', g(float(b['dp1_rssGB'])))
v = max(((num(r[k+'_t']), r, k) for r in R for k in ['van1', 'par8'] if num(r[k+'_t'])), key=lambda x: x[0])
put('slowBase', g(v[0], 1)); put('slowBaseCase', case(v[1])); put('slowBaseMeth', 'serial' if v[2] == 'van1' else 'parallel')
put('limitS', 120); put('longS', 30)
# DP time growth with order, per (mat, size, RA)
gr = []
for r in R:
    if r['order'] == '6':
        r2 = row(r['mat'], int(r['natoms']), int(r['RA']), 2); gr.append((num(r['dp1_t'])/num(r2['dp1_t']), r))
gr.sort(key=lambda x: x[0]); put('dpGrowMax', g(gr[-1][0], 1)); put('dpGrowMaxCase', case(gr[-1][1]).rsplit(',', 1)[0])
put('dpGrowMed', g(st.median(x for x, _ in gr))); print('dp1 o6/o2: max', gr[-1][0], case(gr[-1][1]), 'median', st.median(x for x, _ in gr))
put('dpTmax', g(max(num(r['dp1_t']) for r in R), 1)); put('dpEightTmax', g(max(num(r['dp8_t']) for r in R), 1))
# memory
dm = max(((float(r[k+'_rssGB']), r) for r in R for k in ['dp1', 'dp8']), key=lambda x: x[0])
put('rssDpMax', g(dm[0])); put('rssDpMaxCase', case(dm[1]).rsplit(',', 1)[0])
vm = [float(r[k+'_rssGB']) for r in R for k in ['van1', 'par8'] if r.get(k+'_rssGB')]
put('rssVanMin', g(min(vm))); put('rssVanMax', g(max(vm)))
r1 = [float(r[k+'_rssGB']) for r in R for k in ['dp1', 'dp8'] if r['RA'] == '1']; put('rssDpRAoneMax', g(max(r1)))
print('rss dp max', dm[0], case(dm[1]), 'van range', min(vm), max(vm), 'dp RA1 max', max(r1))
# agreement
for lab, n in [('dp_van', 'DV'), ('dp_par', 'DP'), ('van_par', 'VP'), ('dp1_dp8', 'DD')]:
    x = [float(r[lab+'_max']) for r in R if r.get(lab+'_max')]; y = [float(r[lab+'_rms']) for r in R if r.get(lab+'_rms')]
    put(f'acc{n}Max', sci(max(x))); put(f'acc{n}N', len(x)); put(f'acc{n}Over', sum(v > 1e-5 for v in x)); put(f'acc{n}Rms', sci(max(y)))
    print(lab, 'n', len(x), 'max', max(x), 'over 1e-5', sum(v > 1e-5 for v in x), 'max rms', max(y))
# code size and memory budget
src = CODE/'msspec/spec/fortran/phd_se_noso_nosp_nosym'
for f, n in [('edgedp.f', 'linesEdge'), ('pathfast.f', 'linesPathfast')]:
    put(n, sum(1 for _ in open(src/f)))
mg = re.search(r'default ([0-9.]+)\)', (src/'edgedp.f').read_text()); put('maxGB', mg.group(1))
# machine
cpu = re.search(r'Model name:\s+(.*)', subprocess.run(['lscpu'], capture_output=True, text=True).stdout).group(1).replace('(R)', '').replace('(TM)', '')
put('cpu', cpu.strip()); put('ramGB', round(int(re.search(r'MemTotal:\s+(\d+)', open('/proc/meminfo').read()).group(1))/1048576))
put('gfortran', re.search(r'(\d+\.\d+\.\d+)', subprocess.run(['gfortran', '--version'], capture_output=True, text=True).stdout).group(1))
py = sys.executable
put('pyver', subprocess.run([py, '-c', 'import sys;print(sys.version.split()[0])'], capture_output=True, text=True).stdout.strip())
put('npver', subprocess.run([py, '-c', 'import numpy;print(numpy.__version__)'], capture_output=True, text=True).stdout.strip())
for a, b, n in [('van1', 'dp1', 'Van'), ('par8', 'dp8', 'Par')]:
    for o, w in [('2', 'Two'), ('3', 'Three')]:
        put(f'sp{n}Below{w}', sum(1 for x, r in sp(a, b) if x < 1 and r['order'] == o))
for n, w in [(50, 'Fifty'), (83, 'EightyThree')]:
    put(f'memRAeight{w}', g((8*45*45+1)*n**3/1e9))  # full triple table, (8 NLAM^2+1) N^3 bytes, NLAM=45
SJ = json.load(open(D/'stream.json')); put('gapMed', f"{SJ['gap_median']:.2f}"); put('gapMin', f"{SJ['gap_min']:.2f}"); put('gapMax', f"{SJ['gap_max']:.2f}")
put('nStream', len(SJ['streamed_cases'])); so = sorted({int(c[3]) for c in SJ['streamed_cases']})
put('nStreamOrders', ', '.join(map(str, so[:-1])) + ' and ' + str(so[-1]) if len(so) > 1 else str(so[0]))
put('nCasesTwo', sum(1 for r in R if r['order'] == '2'));put('nStreamAtoms', ' and '.join(sorted({str(next(int(r['natoms']) for r in R if r['mat'] == m and r['planes'] == p)) for m, p, _, _ in SJ['streamed_cases']}, key=int)))
put('nCmp', sum(1 for r in R if r.get('dp_van_max') or r.get('dp_par_max'))); put('nNoCmp', sum(1 for r in R if not (r.get('dp_van_max') or r.get('dp_par_max'))))
put('nTheta', 141)  # fixed by the scan definition (linspace(-70, 70, 141)) in msspec/calculator.py
# theta-scan and stereo comparison figures (scripts/scans.py, scripts/stereo.py): largest |method - vanilla| / peak per figure
for fig, pre, peak in [('fig_theta', 'th', 'peak_van1'), ('fig_stereo', 'st', 'max_van1')]:
    fc = H/'figures'/f'{fig}.csv'
    if not fc.exists(): continue
    FR = list(csv.DictReader(open(fc)))
    put(f'{pre}Cases', len({r['case'] for r in FR})); put(f'{pre}Points', len(FR))
    n_per = {sum(1 for r in FR if r['case'] == c) for c in {r['case'] for r in FR}}; assert len(n_per) == 1; put(f'{pre}PerCase', n_per.pop())
    for k, w in [('dp1', 'DV'), ('par8', 'PV')]:
        put(f'{pre}{w}Max', sci(max(abs(float(r[f'I_{k}']) - float(r['I_van1'])) / float(r[peak]) for r in FR)))
TH = list(csv.DictReader(open(H/'figures/fig_theta.csv')))
na = [int(r['case'].split('_')[2]) for r in TH]; put('thAtomsMin', min(na)); put('thAtomsMax', max(na))
ST = list(csv.DictReader(open(H/'figures/fig_stereo.csv')))
ts = [float(r['theta_deg']) for r in ST]; put('stNTheta', len(set(ts))); put('stThetaMax', f'{max(ts):.0f}')
c0 = ST[0]['case']; put('stNPhiMax', max(sum(1 for r in ST if r['case'] == c0 and float(r['theta_deg']) == t) for t in set(ts)))
# speed-up medians by scattering order and, at order 3, by cluster size
for a, b, n in [('van1', 'dp1', 'Van'), ('par8', 'dp8', 'Par')]:
    for o, w in [('3', 'Three'), ('4', 'Four')]:
        so = [x for x, r in sp(a, b) if r['order'] == o]; put(f'sp{n}MedO{w}', g(st.median(so))); put(f'sp{n}MedO{w}N', len(so))
    for na, w in [('10', 'Small'), ('83', 'Large')]:
        so = [x for x, r in sp(a, b) if r['order'] == '3' and r['natoms'] == na]; put(f'sp{n}OThree{w}', g(st.median(so)))
    print(n, 'min speed-up by order', {o: min(x for x, r in sp(a, b) if r['order'] == o) for o in '2346'})
# Fig. 1(c): applications of F on the 14-atom cluster (scripts/fig_scheme.py)
for r in csv.DictReader(open(H/'figures/fig_scheme.csv')):
    if r['kind'] == 'count' and r['index_or_order'] in '36':
        w = 'Three' if r['index_or_order'] == '3' else 'Six'
        put(f'schPath{w}', f"{int(r['path_by_path']):,}".replace(',', '\\,')); put(f'schEdge{w}', f"{int(r['edge_recursion']):,}".replace(',', '\\,'))
with open(H/'numbers.tex', 'w') as f:
    f.write('% Generated by scripts/make_numbers.py from data/full_summary_wall.csv, data/full_records.jsonl, data/stream.json, data/ke.json. Do not edit by hand.\n')
    f.write('\\newcommand{\\TODOnum}[1]{\\textbf{\\textcolor{red}{[#1]}}}\n')
    for k, v in M.items(): f.write(f'\\newcommand{{\\{k}}}{{{v}}}\n')
print('wrote numbers.tex with', len(M), 'macros'); print('\n'.join(f'{k} = {v}' for k, v in M.items()))
