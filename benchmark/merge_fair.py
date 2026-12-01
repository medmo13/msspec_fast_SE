"""Merge testplan/fair_records.jsonl (edge DP and vanilla, one thread, matched compiler settings) into the record files
that speed_an.py and the paper scripts read. The old dp1/van1 records, logs and scan folders are kept in testplan/pre_fair
and promise/runs_prefair. The new run folders are renamed to the names speed_an.py expects (full_* from scattering order 3,
lz2_* for order 2). The eight-thread records (dp8, par8) are unchanged."""
import json, pathlib, shutil
(pathlib.Path(__file__).resolve().parents[1]/'work/testplan').mkdir(parents=True, exist_ok=True); H = pathlib.Path(__file__).resolve().parents[1]; W = H/'work'; T = W/'testplan'; RUNS = W/'promise/runs'; OLD = RUNS.parent/'runs_prefair'
P = T/'pre_fair'; P.mkdir(exist_ok=True); OLD.mkdir(exist_ok=True)
files = ['full_records.jsonl', 'full_summary.csv', 'lz2_records.jsonl', 'lz2_summary.csv', 'timeout_records.jsonl']
for f in files:
    if not (P/f).exists(): shutil.copy(T/f, P/f)
rd = lambda f: [json.loads(l) for l in open(P/f)]
NEW = [json.loads(l) for l in open(T/'fair_records.jsonl')]
keep = lambda r: r.get('method') not in ('dp1', 'van1')
full, lz2, tout = [r for r in rd('full_records.jsonl') if keep(r)], [r for r in rd('lz2_records.jsonl') if keep(r)], [r for r in rd('timeout_records.jsonl') if keep(r)]
def move(old, new):
    for suf in ('', '.log'):
        s = RUNS/(old+suf)
        if s.exists(): s.rename(RUNS/(new+suf)) if not (RUNS/(new+suf)).exists() else None
for r in rd('full_records.jsonl') + rd('lz2_records.jsonl') + rd('timeout_records.jsonl'):
    if not keep(r):
        for suf in ('', '.log'):
            s = RUNS/(r['name']+suf)
            if s.exists(): s.rename(OLD/(r['name']+suf))
n = 0
for r in NEW:
    if r.get('warmup'): full.append(r); continue
    pre = 'lz2' if r['ORDER'] == 2 else 'full'; new = f"{pre}_{r['MAT']}_p{r['PLANES']}_ra{r['RA']}_o{r['ORDER']}_{r['method']}" + (f"_r{r['rep']}" if 'rep' in r else '')
    old = r['name']; r = dict(r, name=new)
    if r.get('timeout'):
        full.append(dict(name=new, skipped=True, predicted_s=-1, method=r['method'], MAT=r['MAT'], PLANES=r['PLANES'], RA=r['RA'], ORDER=r['ORDER']))
        tout.append(r)
        if r.get('rep') is not None or r.get('ok') is False and 'implied_by' not in r: pass
    else: (lz2 if pre == 'lz2' else full).append(r)
    move(old, new); n += 1
for f, L in [('full_records.jsonl', full), ('lz2_records.jsonl', lz2), ('timeout_records.jsonl', tout)]:
    with open(T/f, 'w') as o: o.writelines(json.dumps(x)+'\n' for x in L)
    print(f, len(L))
print('merged', n)
