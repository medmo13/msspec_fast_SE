"""data/full_summary_wall.csv: full_summary.csv with every *_t replaced by the median of the /usr/bin/time wall clock
(process start to exit) over the repetitions. Skip entries and agreement columns are kept. Also prints the gap wall - t,
and writes data/stream.json (which edge-DP cases ran in streaming mode, from the EDGEDP log lines)."""
import csv, json, pathlib, statistics as st
H = pathlib.Path(__file__).resolve().parents[1]; D = H/'data'
R = list(csv.DictReader(open(D/'full_summary.csv'))); cols = list(R[0]); print('columns:', cols)
REC = [json.loads(l) for l in open(D/'full_records.jsonl')]
# Scattering order 2 was run again with the lazy order-2 code (all four methods, testplan/speed_lazy.py, prefix lz2):
# its records replace the order-2 records of full_records.jsonl, and its summary (data/order2_summary.csv, from
# speed_an.py) gives the order-2 memory and agreement columns. data/all_records.jsonl is the merged record list.
O2 = [json.loads(l) for l in open(D/'order2_records.jsonl')]
REC = [r for r in REC if r.get('warmup') or str(r.get('ORDER')) != '2'] + [r for r in O2 if not r.get('warmup')]
with open(D/'all_records.jsonl', 'w') as f: f.writelines(json.dumps(r)+'\n' for r in REC)
S2 = {(r['mat'], r['planes'], r['RA'], r['order']): r for r in csv.DictReader(open(D/'order2_summary.csv'))}
n2 = 0
for row in R:
    s = S2.get((row['mat'], row['planes'], row['RA'], row['order']))
    if row['order'] == '2':
        assert s is not None, row
        for c in cols:
            if c not in ('mat', 'planes', 'RA', 'order', 'natoms'): row[c] = s.get(c, '')
        n2 += 1
print('order-2 rows taken from order2_summary.csv:', n2, 'of', len(S2))
runs = [r for r in REC if not r.get('warmup') and not r.get('skipped') and r['ok']]
def w(s): return sum(float(x)*60**i for i, x in enumerate(reversed(s.split(':'))))
gap = [w(r['wall'])-r['t'] for r in runs]; print('runs', len(runs), 'gap wall-t median %.3f min %.3f max %.3f' % (st.median(gap), min(gap), max(gap)))
key = lambda r: (r['MAT'], str(r['PLANES']), str(r['RA']), str(r['ORDER']), r['method'])
by = {}
for r in runs: by.setdefault(key(r), []).append(w(r['wall']))
n = 0
for row in R:
    for k in ['dp1', 'dp8', 'van1', 'par8']:
        v = by.get((row['mat'], row['planes'], row['RA'], row['order'], k))
        if v: row[k+'_t'] = round(st.median(v), 3); n += 1
# runs that were skipped by the old prediction rule and rerun with a 120 s stop (testplan/timeout_runs.py):
# finished -> median wall time; stopped -> 'timeout'. Entries not rerun yet stay 'skip(...)' (shown as pending).
TO = D/'timeout_records.jsonl'
if TO.exists():
    TR = [json.loads(l) for l in open(TO) if not json.loads(l)['name'].startswith('to_warm')]
    tby, tout = {}, set()
    for r in TR:
        k = (r['MAT'], str(r['PLANES']), str(r['RA']), str(r['ORDER']), r['method'])
        if r.get('timeout'): tout.add(k)
        else: tby.setdefault(k, []).append(w(r['wall']))
    nt = nf = 0
    for row in R:
        for k in ['van1', 'par8']:
            kk = (row['mat'], row['planes'], row['RA'], row['order'], k)
            if not str(row[k+'_t']).startswith('skip'): continue
            if kk in tout: row[k+'_t'] = 'timeout'; nt += 1
            elif kk in tby: row[k+'_t'] = round(st.median(tby[kk]), 3); nf += 1
    print('timeout reruns merged:', nt, 'timed out,', nf, 'finished under 120 s')
with open(D/'full_summary_wall.csv', 'w', newline='') as f:
    x = csv.DictWriter(f, cols); x.writeheader(); x.writerows(R)
print('wrote full_summary_wall.csv,', n, 'times replaced')
stream = sorted({(r['MAT'], r['PLANES'], r['RA'], r['ORDER']) for r in runs if r['method'] in ('dp1', 'dp8') and any('mode streaming' in m for m in r['msgs'])
                 and not any('lazy order 2' in m for m in r['msgs'])})   # lazy order 2 never builds the full table
json.dump(dict(gap_median=st.median(gap), gap_min=min(gap), gap_max=max(gap), streamed_cases=stream), open(D/'stream.json', 'w'), indent=1)
print('streamed cases', len(stream), sorted({(a, b, c) for a, b, c, _ in stream}))
