"""Replace the predicted (skipped) path-by-path runs of full_records.jsonl by real runs stopped after 120 s.
Usage: timeout_runs.py [max_groups]   (max_groups for a small test; default all)
For each (metal, planes, RA, method) series with skipped orders, run the lowest skipped order with a 120 s
timeout (TO=120 in benchmark/one.sh). If it times out, the higher orders of the series are marked as timed out
too: a run at order o+ computes every path of order o, so it cannot be faster. If it finishes, it is repeated
(3 reps, or 1 rep if over 30 s, as in speed.py) and the next skipped order is tried.
Output: testplan/timeout_records.jsonl (one line per run; timeouts have timeout=True)."""
import sys, json, subprocess, re, pathlib, collections
(pathlib.Path(__file__).resolve().parents[1]/'work/testplan').mkdir(parents=True, exist_ok=True); H = pathlib.Path(__file__).resolve().parents[1]; W = H/'work'; RUNS = W/'promise/runs'
OUT = W/'testplan/timeout_records.jsonl'; LIMIT, LMAX = 120, 12
ENV = {'van1': dict(OMP_NUM_THREADS=1, TREE='work/trees/vanilla/src'),
       'par8': dict(OMP_NUM_THREADS=8, TREE='work/trees/parallel/src', MSSPEC_PATHFAST=0)}
REC = [json.loads(l) for l in open(W/'testplan/full_records.jsonl')]
grp = collections.defaultdict(list)
for r in REC:
    if r.get('skipped'): grp[(r['MAT'], r['PLANES'], r['RA'], r['method'])].append(r['ORDER'])
groups = sorted(grp.items())[:int(sys.argv[1])] if len(sys.argv) > 1 else sorted(grp.items())
print('groups', len(groups), 'tmp dir per run: promise/tmp/<name> (set by one.sh)', flush=True)

def run(name, k, m, p, ra, o):
    e = ' '.join(f'{a}={b}' for a, b in dict(ENV[k], RA=ra, TO=LIMIT).items())
    subprocess.run(f'{e} LMAXT={LMAX} {H}/benchmark/one.sh {name} {H}/benchmark/run_se.py {m} {p} {o} promise/runs/{name}',
                   shell=True, cwd=W, capture_output=True)
    log = (RUNS/f'{name}.log').read_text(errors='replace') if (RUNS/f'{name}.log').exists() else ''
    t = re.search(r' t=([0-9.]+)', log); rss = re.search(r'Maximum resident set size \(kbytes\): (\d+)', log)
    wall = re.search(r'Elapsed \(wall clock\) time.*: (\S+)', log); n = re.search(r'natoms=(\d+)', log)
    rec = dict(name=name, t=float(t.group(1)) if t else None, wall=wall.group(1) if wall else None,
               rss_GB=int(rss.group(1))/1e6 if rss else None, natoms=int(n.group(1)) if n else None,
               ok=bool(t), timeout=not t, msgs=[], MAT=m, PLANES=p, ORDER=o, method=k, RA=ra)
    with open(OUT, 'a') as f: f.write(json.dumps(rec)+'\n')
    print(name, 'ok' if t else 'TIMEOUT', rec['wall'], flush=True); return rec

for k in ENV:   # untimed warm-up per method, as in speed.py
    run(f'to_warm_{k}', k, 'Al_fcc', 3, 1, 2)
for (m, p, ra, k), orders in groups:
    orders = sorted(orders)
    for i, o in enumerate(orders):
        r = run(f'to_{m}_p{p}_ra{ra}_o{o}_{k}_r0', k, m, p, ra, o)
        if not r['ok']:
            for oo in orders[i+1:]:
                with open(OUT, 'a') as f: f.write(json.dumps(dict(name=f'to_{m}_p{p}_ra{ra}_o{oo}_{k}', timeout=True,
                    implied_by=o, ok=False, MAT=m, PLANES=p, ORDER=oo, method=k, RA=ra))+'\n')
            break
        if r['t'] <= 30:
            for rep in (1, 2): run(f'to_{m}_p{p}_ra{ra}_o{o}_{k}_r{rep}', k, m, p, ra, o)
print('TIMEOUTDONE', flush=True)
