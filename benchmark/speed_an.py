"""Analyse <prefix>_records.jsonl from speed.py: median time and RSS per (case, method), DP vs vanilla errors, figures.
Usage: speed_an.py <prefix>"""
import sys, json, pathlib, csv, statistics as st
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
W = pathlib.Path('/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/review/work'); pre = sys.argv[1]
R = [json.loads(l) for l in open(W/'testplan'/f'{pre}_records.jsonl')]
print('record keys:', sorted(set().union(*[r.keys() for r in R])))
runs = [r for r in R if not r.get('warmup') and not r.get('skipped')]
skips = {(r['MAT'], int(r['PLANES']), r['RA'], r['ORDER'], r['method']): r['predicted_s'] for r in R if r.get('skipped')}
fails = [r['name'] for r in runs if not r['ok']]
cases = sorted({(r['MAT'], int(r['PLANES']), r['RA'], r['ORDER']) for r in runs} | {k[:4] for k in skips})
M = ['dp1', 'dp8', 'van1', 'par8']
rows = []
for c in cases:
    row = dict(mat=c[0], planes=c[1], RA=c[2], order=c[3])
    for k in M:
        rr = [r for r in runs if (r['MAT'], int(r['PLANES']), r['RA'], r['ORDER'], r['method']) == (*c, k) and r['ok']]
        if rr:
            row['natoms'] = rr[0]['natoms']; row[f'{k}_t'] = round(st.median(x['t'] for x in rr), 3)
            row[f'{k}_n'] = len(rr); row[f'{k}_rssGB'] = round(max(x['rss_GB'] for x in rr), 3)
        elif (*c, k) in skips: row[f'{k}_t'] = f"skip(pred {skips[(*c, k)]} s)"
    # accuracy, rep 0 arrays
    def cs(k):
        f = W/'promise/runs'/f'{pre}_{c[0]}_p{c[1]}_ra{c[2]}_o{c[3]}_{k}_r0'/'cs.npy'
        return np.load(f) if f.exists() else None
    d, v, p = cs('dp1'), cs('van1'), cs('par8')
    for lab, a, b in [('dp_van', d, v), ('dp_par', d, p), ('van_par', v, p), ('dp1_dp8', d, cs('dp8'))]:
        if a is not None and b is not None:
            pk = np.abs(b).max(); row[f'{lab}_max'] = float(np.abs(a-b).max()/pk); row[f'{lab}_rms'] = float(np.sqrt(np.mean((a-b)**2))/pk)
    rows.append(row)
cols = list(dict.fromkeys(k for r in rows for k in r))
with open(W/'testplan'/f'{pre}_summary.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, cols); w.writeheader(); w.writerows(rows)
print('columns:', cols); print('runs', len(runs), 'fails', fails, 'skips', len(skips))
for r in rows:
    print(r['mat'], r['planes'], r.get('natoms'), 'RA', r['RA'], 'o', r['order'], '|',
          ' '.join(f"{k}={r.get(k+'_t')}" for k in M), '| err max dp-van', '%.2e' % r['dp_van_max'] if 'dp_van_max' in r else '-',
          'dp-par', '%.2e' % r['dp_par_max'] if 'dp_par_max' in r else '-', 'van-par', '%.2e' % r['van_par_max'] if 'van_par_max' in r else '-')
# figures: time bars per case, and error
fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
lab = [f"{r['mat'][:2]} {r.get('natoms')}at\nRA{r['RA']} o{r['order']}" for r in rows]; x = np.arange(len(rows)); wd = 0.2
col = dict(dp1='#1f77b4', dp8='#6baed6', van1='#d62728', par8='#ff9896')
for i, k in enumerate(M):
    for j, r in enumerate(rows):
        t = r.get(f'{k}_t')
        if isinstance(t, float): ax[0].bar(j+(i-1.5)*wd, t, wd, color=col[k])
        elif isinstance(t, str): ax[0].bar(j+(i-1.5)*wd, skips[(r['mat'], r['planes'], r['RA'], r['order'], k)], wd, color='none', edgecolor=col[k], hatch='//')
h = [plt.Rectangle((0, 0), 1, 1, color=col[k]) for k in M] + [plt.Rectangle((0, 0), 1, 1, fc='none', ec='k', hatch='//')]
ax[0].legend(h, ['DP 1 thread', 'DP 8 threads', 'vanilla serial', 'vanilla parallel 8 th', 'skipped: predicted time'], fontsize=8)
ax[0].set_yscale('log'); ax[0].set_xticks(x); ax[0].set_xticklabels(lab, fontsize=7, rotation=90); ax[0].set_ylabel('end-to-end time [s] (median of reps)')
ax[0].set_title('Time per case (lmax 12)')
for lab2, mk in [('dp_van', 'o'), ('dp_par', 's'), ('van_par', '^')]:
    ys = [r.get(f'{lab2}_max', np.nan) for r in rows]; ax[1].semilogy(x, np.maximum(ys, 1e-17), mk, label=lab2.replace('_', ' vs '))
ax[1].axhline(1e-5, color='k', ls='--', lw=0.8, label='pass line 1e-5'); ax[1].set_xticks(x); ax[1].set_xticklabels(lab, fontsize=7, rotation=90)
ax[1].set_ylabel('max |diff| / peak'); ax[1].set_title('Agreement (rep 0)'); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig(W/'testplan'/f'{pre}_pilot.png', dpi=130); print('wrote', W/'testplan'/f'{pre}_pilot.png')
