"""data/full_summary_wall.csv: full_summary.csv with every *_t replaced by the median of the /usr/bin/time wall clock
(process start to exit) over the repetitions. Skip entries and agreement columns are kept. Also prints the gap wall - t,
and writes data/stream.json (which edge-DP cases ran in streaming mode, from the EDGEDP log lines)."""
import csv, json, pathlib, statistics as st
H = pathlib.Path(__file__).resolve().parents[1]; D = H/'data'
R = list(csv.DictReader(open(D/'full_summary.csv'))); cols = list(R[0]); print('columns:', cols)
REC = [json.loads(l) for l in open(D/'full_records.jsonl')]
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
stream = sorted({(r['MAT'], r['PLANES'], r['RA'], r['ORDER']) for r in runs if r['method'] in ('dp1', 'dp8') and any('mode streaming' in m for m in r['msgs'])})
json.dump(dict(gap_median=st.median(gap), gap_min=min(gap), gap_max=max(gap), streamed_cases=stream), open(D/'stream.json', 'w'), indent=1)
print('streamed cases', len(stream), sorted({(a, b, c) for a, b, c, _ in stream}))
