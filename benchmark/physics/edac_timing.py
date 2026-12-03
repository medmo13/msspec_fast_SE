"""End-to-end run time of EDAC and of the edge-recursion series in MsSpec on the same copper clusters, one thread each.
Usage: edac_timing.py <EDAC executable> [reps]  (EDAC source: Garcia de Abajo, Van Hove, Fadley, PRB 63, 075404; compile with
  g++ -O3 -march=native -ffast-math -o edac edac.cpp -lm). Cluster: fcc Cu (001), 3-6 planes, orders 2-10, lmax 12, 141 directions
  (EDAC: theta 0-70 deg, phi 0 and 180 deg). Protocol: one untimed warm-up per method, 3 repetitions, the order of the methods
  rotated, one run at a time. Time = wall clock of the whole process (/usr/bin/time -v). Writes work/edac_timing.jsonl."""
import sys, os, re, json, subprocess, pathlib, itertools
H = pathlib.Path(__file__).resolve().parents[2]; W = H/'work'; W.mkdir(exist_ok=True); OUT = W/os.environ.get('EDAC_OUT', 'edac_timing.jsonl')
EDAC = str(pathlib.Path(sys.argv[1]).resolve()); REPS = int(sys.argv[2]) if len(sys.argv) > 2 else 3
(W/'edac').mkdir(exist_ok=True)
def tm(cmd, env=None, cwd=None):
    r = subprocess.run(['/usr/bin/time', '-v', 'timeout', '1800'] + cmd, capture_output=True, text=True, env=dict(os.environ, **(env or {})), cwd=cwd)
    wall = re.search(r'Elapsed \(wall clock\) time.*: (\S+)', r.stderr).group(1); p = wall.split(':')
    s = sum(float(x)*60**i for i, x in enumerate(reversed(p))); rss = int(re.search(r'Maximum resident set size \(kbytes\): (\d+)', r.stderr).group(1))
    return dict(t=s, rss_GB=rss/1e6, rc=r.returncode)
def edac(planes, order):
    ms, cf = f'work/edac/cu{planes}_o{order}.ms', f'work/edac/cu{planes}.cl'
    subprocess.run([sys.executable, str(pathlib.Path(__file__).with_name('mk_edac.py')), str(planes), str(order), '12', ms, cf], cwd=H, check=True, capture_output=True)
    return tm([EDAC, ms], cwd=H)
def msspec(planes, order, nu):
    return tm([sys.executable, str(H/'benchmark/run_se.py'), 'Cu_fcc', str(planes), str(order), str(W/f'edac/ms_{planes}_{order}_{nu}')],
              env=dict(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MSSPEC_EDGEDP='1', MSSPEC_REUSE_PHAGEN='0', RA=str(nu), LMAXT='12', KE='297',
                       PYTHONPATH=str(H/'code/src'), TMPDIR=str(W/'edac')))
METH = {'edac': lambda p, o: edac(p, o), 'dp_nu1': lambda p, o: msspec(p, o, 1), 'dp_nu3': lambda p, o: msspec(p, o, 3)}
cases = [(p, o) for p in [int(x) for x in os.environ.get('EDAC_PLANES', '3,4,5,6').split(',')] for o in (2, 4, 6, 10)]
if os.environ.get('EDAC_METHODS'): METH = {k: METH[k] for k in os.environ['EDAC_METHODS'].split(',')}   # e.g. rerun of one method
for k in METH: METH[k](3, 2)                         # untimed warm-up of every method
for rep in range(REPS):
    for p, o in cases:
        ks = list(METH); ks = ks[rep % len(ks):] + ks[:rep % len(ks)]
        for k in ks:
            r = METH[k](p, o); r.update(planes=p, order=o, method=k, rep=rep, load1=os.getloadavg()[0])
            open(OUT, 'a').write(json.dumps(r) + '\n'); print(k, p, o, rep, round(r['t'], 2), r['rc'], flush=True)
print('EDACDONE')
