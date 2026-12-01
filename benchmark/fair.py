"""Rerun of the one-thread methods with matched compiler settings: edge DP and vanilla path by path in one series.
Usage: fair.py [max_series] [orders]   (small test; default: every (metal, planes, truncation order) of full_records.jsonl)
One run at a time, one untimed warm-up per method, 3 repetitions, order of the two methods rotated between repetitions,
runs over 30 s timed once. Vanilla runs are stopped after 120 s; the higher scattering orders of that series are then
recorded as timed out without being run. Resumable: names already in fair_records.jsonl are not run again."""
import sys, subprocess, re, json, pathlib, os
(pathlib.Path(__file__).resolve().parents[1]/'work/testplan').mkdir(parents=True, exist_ok=True); H = pathlib.Path(__file__).resolve().parents[1]; W = H/'work'; RUNS = W/'promise/runs'; OUT = W/'testplan/fair_records.jsonl'
VAN = 'work/trees/vanilla/src'
METH = {'dp1': dict(OMP_NUM_THREADS=1, MSSPEC_EDGEDP=1, TO=600), 'van1': dict(OMP_NUM_THREADS=1, TREE=VAN, TO=120)}
R = [json.loads(l) for l in open(W/'testplan/full_records.jsonl')]
series = sorted({(r['MAT'], str(r['PLANES']), int(r['RA'])) for r in R if not r.get('warmup')})
if len(sys.argv) > 1: series = series[:int(sys.argv[1])]
ORDERS = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else [2, 3, 4, 6]
done = {r['name']: r for r in map(json.loads, open(OUT))} if OUT.exists() else {}
def put(rec):
    done[rec['name']] = rec
    with open(OUT, 'a') as f: f.write(json.dumps(rec)+'\n')
def run(name, k, m, p, ra, o, extra):
    e = ' '.join(f'{a}={b}' for a, b in dict(METH[k], RA=ra).items()); load = os.getloadavg()[0]
    subprocess.run(f'{e} LMAXT=12 {H}/benchmark/one.sh {name} {H}/benchmark/run_se.py {m} {p} {o} promise/runs/{name}', shell=True, cwd=W, capture_output=True)
    log = (RUNS/f'{name}.log').read_text(errors='replace') if (RUNS/f'{name}.log').exists() else ''
    g = lambda pat: (lambda x: x.group(1) if x else None)(re.search(pat, log))
    t, rss, wall, n, rc = g(r' t=([0-9.]+)'), g(r'Maximum resident set size \(kbytes\): (\d+)'), g(r'Elapsed \(wall clock\) time.*: (\S+)'), g(r'natoms=(\d+)'), g(r'Exit status: (\d+)')
    rec = dict(name=name, t=float(t) if t else None, wall=wall, rss_GB=int(rss)/1e6 if rss else None, natoms=int(n) if n else None,
               ok=bool(t), timeout=rc == '124', rc=rc, msgs=sorted(set(re.findall(r'(EDGEDP:[^\n]{0,60}|PATHFAST[^\n]{0,60})', log)))[:8],
               MAT=m, PLANES=p, ORDER=o, RA=ra, method=k, load1=load, **extra)
    put(rec); print(name, 'ok' if t else ('TIMEOUT' if rc == '124' else f'FAIL rc={rc}'), wall, rec['rss_GB'], flush=True); return rec
stamp = len(done)
for k in METH: run(f'fair_warm{stamp}_{k}', k, 'Al_fcc', '3', 1, 2, dict(warmup=True))
keys = list(METH)
for rep in range(3):
    for m, p, ra in series:
        for o in ORDERS:
            for k in keys[rep % 2:] + keys[:rep % 2]:
                name = f'fair_{m}_p{p}_ra{ra}_o{o}_{k}_r{rep}'
                if name in done: continue
                first = done.get(f'fair_{m}_p{p}_ra{ra}_o{o}_{k}_r0')
                if rep and first and (not first['ok'] or first['t'] > 30): continue
                low = [done.get(f'fair_{m}_p{p}_ra{ra}_o{q}_{k}_r0') for q in ORDERS if q < o]
                tl = [x for x in low if x and x.get('timeout')]
                if k == 'van1' and tl:
                    if rep == 0: put(dict(name=name, timeout=True, implied_by=tl[0]['ORDER'], ok=False, MAT=m, PLANES=p, ORDER=o, RA=ra, method=k))
                    continue
                run(name, k, m, p, ra, o, dict(rep=rep))
bad = [n for n, r in done.items() if not r['ok'] and not r.get('timeout')]
print('FAILED', bad); print('FAIRDONE', flush=True)
