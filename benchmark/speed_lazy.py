# speed.py with the vanilla time limit at 120 s and up to 8 log lines kept (lazy order-2 rerun, 2026-11-30).
"""Speed campaign (PLAN.md 2026-11-30): DP vs fixed vanilla (serial) vs fixed vanilla (parallel, path by path).
Usage: speed.py <clusters e.g. Al_fcc:3,Ni_fcc:4> <RAs e.g. 1,8> <orders e.g. 3,4> <prefix> [reps]
One run at a time. One untimed warm-up per method. Reps rotate the method order.
Vanilla methods are skipped for (cluster, RA, order) when the prediction from their previous order
  t = setup + (t_prev - setup) * (N-1)^(o - o_prev),  setup = DP 1-thread time of the same case,
exceeds LIMIT s (decided in rep 0, kept for later reps). End-to-end time and RSS come from benchmark/one.sh."""
import sys, subprocess, re, json, pathlib, itertools
(pathlib.Path(__file__).resolve().parents[1]/'work/testplan').mkdir(parents=True, exist_ok=True); H = pathlib.Path(__file__).resolve().parents[1]; W = H/'work'; RUNS = W/'promise/runs'
LIMIT, LMAX = 120.0, 12
cl = [tuple(s.split(':')) for s in sys.argv[1].split(',')]
RAS = [int(x) for x in sys.argv[2].split(',')]; ORDERS = sorted(int(x) for x in sys.argv[3].split(','))
pre = sys.argv[4]; REPS = int(sys.argv[5]) if len(sys.argv) > 5 else 3
OUT = W/'testplan'/f'{pre}_records.jsonl'
METH = {  # name: (env, vanilla?)
    'dp1':  (dict(OMP_NUM_THREADS=1, MSSPEC_EDGEDP=1), False),
    'dp8':  (dict(OMP_NUM_THREADS=8, MSSPEC_EDGEDP=1), False),
    'van1': (dict(OMP_NUM_THREADS=1, TREE='work/trees/vanilla/src', TO=120), True),
    'par8': (dict(OMP_NUM_THREADS=8, TREE='work/trees/parallel/src', MSSPEC_PATHFAST=0, TO=120), True)}
print('tmp dir per run: promise/tmp/<name> (set by one.sh)', flush=True)

def run(name, env, m, p, o, extra):
    e = ' '.join(f'{k}={v}' for k, v in env.items())
    subprocess.run(f'{e} LMAXT={LMAX} {H}/benchmark/one.sh {name} {H}/benchmark/run_se.py {m} {p} {o} promise/runs/{name}',
                   shell=True, cwd=W, capture_output=True)
    log = (RUNS/f'{name}.log').read_text(errors='replace') if (RUNS/f'{name}.log').exists() else ''
    t = re.search(r' t=([0-9.]+)', log); rss = re.search(r'Maximum resident set size \(kbytes\): (\d+)', log)
    n = re.search(r'natoms=(\d+)', log); wall = re.search(r'Elapsed \(wall clock\) time.*: (\S+)', log)
    msgs = sorted(set(re.findall(r'(EDGEDP:[^\n]{0,60}|PATHFAST[^\n]{0,60})', log)))[:8]
    rec = dict(name=name, t=float(t.group(1)) if t else None, wall=wall.group(1) if wall else None,
               rss_GB=int(rss.group(1))/1e6 if rss else None, natoms=int(n.group(1)) if n else None,
               ok=bool(t), msgs=msgs, MAT=m, PLANES=p, ORDER=o, **extra)
    with open(OUT, 'a') as f: f.write(json.dumps(rec)+'\n')
    print(name, 'ok' if rec['ok'] else 'FAIL', rec['t'], rec['rss_GB'], flush=True); return rec

# warm-up (untimed, not recorded as timing)
for k, (env, _) in METH.items():
    run(f'{pre}_warm_{k}', dict(env, RA=1), 'Al_fcc', 3, 2, dict(method=k, warmup=True, RA=1))

skip, last, natoms, first, dp1first, long_ = {}, {}, {}, {}, {}, {}          # skip[(m,p,ra,o,k)] = predicted s ; last[(m,p,ra,k)] = (o, t)
keys = list(METH)
for rep in range(REPS):
    order = keys[rep % len(keys):] + keys[:rep % len(keys)]
    for (m, p), ra, o in itertools.product(cl, RAS, ORDERS):
        setup = None
        for k in order:   # rep 0 order = keys, so dp1 (setup for the prediction) runs first
            env, van = METH[k]; tag = (m, p, ra, o, k); name = f'{pre}_{m}_p{p}_ra{ra}_o{o}_{k}_r{rep}'
            if van and rep == 0 and (m, p, ra, k) in last and setup is not None:
                # FIX 2026-11-30: setup s from the method's OWN lowest-order time (the DP setup was larger than
                # parallel vanilla's whole run at RA 8 and gave 25 s predicted vs 201 s measured).
                o0, t0 = last[(m, p, ra, k)]; N = natoms[(m, p)]; of, tf = first[(m, p, ra, k)]
                s = tf if o0 > of else min(dp1first[(m, p, ra)], 0.9 * t0)
                pred = s + max(t0 - s, 0.05) * (N - 1) ** (o - o0)
                if pred > LIMIT: skip[tag] = round(pred, 1)
            if rep > 0 and long_.get(tag): continue   # runs over 30 s in rep 0 are timed once
            if tag in skip:
                if rep == 0:
                    with open(OUT, 'a') as f: f.write(json.dumps(dict(name=name, skipped=True, predicted_s=skip[tag], method=k,
                        MAT=m, PLANES=p, RA=ra, ORDER=o))+'\n')
                    print(name, 'SKIP predicted %.0f s' % skip[tag], flush=True)
                continue
            r = run(name, dict(env, RA=ra), m, p, o, dict(method=k, rep=rep, RA=ra))
            if k == 'dp1': setup = r['t']; natoms[(m, p)] = r['natoms']; dp1first.setdefault((m, p, ra), r['t'])
            if rep == 0 and r['ok']:
                last[(m, p, ra, k)] = (o, r['t']); first.setdefault((m, p, ra, k), (o, r['t']))
                if r['t'] > 30: long_[tag] = True
            if van and rep == 0 and not r['ok']: skip.update({(m, p, ra, oo, k): -1 for oo in ORDERS if oo > o})
print('SPEEDDONE', flush=True)
