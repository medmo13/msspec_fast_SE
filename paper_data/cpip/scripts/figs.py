"""Figures of the CPC paper from data/full_summary_wall.csv. Each figure is written as PDF, PNG and CSV (plotted values).
fig_time: time vs atoms, RA 1 and 8, orders 2/3/4/6.  figS_time_all: the same for RA 1/2/3/8.
fig_speedup: speed-up vs baseline time.  fig_mem_acc: peak memory and agreement."""
import csv, pathlib, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = pathlib.Path(__file__).resolve().parents[1]; F = H/'figures'; F.mkdir(exist_ok=True)
R = list(csv.DictReader(open(H/'data/full_summary_wall.csv'))); print('columns:', list(R[0]))
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'xtick.direction': 'out',
                     'ytick.direction': 'out', 'legend.frameon': False, 'savefig.bbox': 'tight', 'pdf.fonttype': 42})
num = lambda v: float(v) if v and not v.startswith('skip') and v != 'timeout' else None
tout = lambda v: v == 'timeout'
MS = {'dp1': ('#1f4e9c', 'edge recursion, 1 thread'), 'dp8': ('#4fa3d9', 'edge recursion, 8 threads'),
      'van1': ('#c0392b', 'serial path enumeration'), 'par8': ('#e69f00', 'parallel path enumeration')}
MK = {'Al_fcc': 'o', 'Cu_fcc': 's', 'Ni_fcc': '^', 'Fe_bcc': 'D'}
LIM = 120
def lab(a, s): a.text(-0.12, 1.06, f'({s})', transform=a.transAxes, fontweight='bold', fontsize=10, va='bottom')
def save(fig, name, rows, cols):
    fig.savefig(F/f'{name}.pdf'); fig.savefig(F/f'{name}.png', dpi=200)
    with open(F/f'{name}.csv', 'w', newline='') as f: w = csv.writer(f); w.writerow(cols); w.writerows(rows)
    print('wrote', name, len(rows), 'csv rows')

def time_fig(ras, name, h):
    fig, ax = plt.subplots(len(ras), 4, figsize=(7.2, h), sharex=True, sharey=True); ax = np.atleast_2d(ax); rows = []
    for i, ra in enumerate(ras):
        for j, o in enumerate(['2', '3', '4', '6']):
            a = ax[i, j]
            for mat, mk in MK.items():
                rr = sorted([r for r in R if r['RA'] == ra and r['order'] == o and r['mat'] == mat], key=lambda r: int(r['natoms']))
                for k, (c, _) in MS.items():
                    m = [(int(r['natoms']), num(r[k+'_t'])) for r in rr if num(r[k+'_t'])]
                    p = [(int(r['natoms']), LIM) for r in rr if tout(r[k+'_t'])]
                    if m: a.plot(*zip(*m), '-', marker=mk, color=c, ms=3, lw=0.8)
                    if p: a.plot([x for x, _ in p], [y*1.5 for _, y in p], ls='none', marker=mk, mfc='none', mec=c, ms=4, mew=0.8)
                    rows += [[ra, o, mat, n, k, t, 'measured'] for n, t in m] + [[ra, o, mat, n, k, '', 'timeout'] for n, t in p]
            a.axhline(120, color='gray', ls='--', lw=0.7); a.set_yscale('log'); a.set_ylim(0.4, 400)
            a.set_title(f'$\\nu$={ra}, order {o}', fontsize=8.5)
            if i == len(ras)-1: a.set_xlabel('atoms in cluster')
            if j == 0: a.set_ylabel('time [s]')
            if j == 3 and i == 0: a.text(85, 95, 'time limit (120 s)', ha='right', va='top', fontsize=6.5, color='gray')
            lab(a, 'abcdefghijklmnop'[4*i+j])
    hd = [plt.Line2D([], [], color=c, lw=2, label=l) for c, l in MS.values()]
    hd += [plt.Line2D([], [], color='k', marker=m, ls='none', ms=4, label=t.split('_')[0]) for t, m in MK.items()]
    hd += [plt.Line2D([], [], color='k', marker='o', mfc='none', ls='none', ms=4, label='timed out (> 120 s)')]
    fig.legend(handles=hd, loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=4, fontsize=7.5)
    fig.tight_layout(h_pad=1.6); save(fig, name, rows, ['RA', 'order', 'material', 'natoms', 'method', 'time_s', 'kind'])
time_fig(['1', '8'], 'fig_time', 4.4)
time_fig(['1', '2', '3', '8'], 'figS_time_all', 8.4)

# speed-up vs baseline time
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=True); rows = []
OC = {'2': '#999999', '3': '#66a61e', '4': '#7570b3', '6': '#d95f02'}
for a, (ref, dp, ttl), s in zip(ax, [('van1', 'dp1', 'serial path enumeration / edge recursion (1 thread)'), ('par8', 'dp8', 'parallel path enumeration / edge recursion (8 threads)')], 'ab'):
    for r in R:
        if num(r[ref+'_t']):
            t, x = num(r[ref+'_t']), num(r[ref+'_t'])/num(r[dp+'_t'])
            a.plot(t, x, MK[r['mat']], color=OC[r['order']], ms=3.5, mfc='none' if r['RA'] in '12' else OC[r['order']], mew=0.8)
            rows.append([ref, r['mat'], r['natoms'], r['RA'], r['order'], t, num(r[dp+'_t']), x])
    a.axhline(1, color='k', lw=0.7, ls='--'); a.text(70, 1.12, 'equal time', fontsize=7, ha='right')
    a.set_xscale('log'); a.set_yscale('log'); a.set_xlabel('path-by-path time [s]'); a.set_title(ttl, fontsize=8.5); lab(a, s)
ax[0].set_ylabel('speed-up of the edge recursion')
hd = [plt.Line2D([], [], color=c, marker='o', ls='none', ms=4, label=f'order {o}') for o, c in OC.items()]
hd += [plt.Line2D([], [], color='k', marker=m, ls='none', mfc='none', ms=4, label=t.split('_')[0]) for t, m in MK.items()]
hd += [plt.Line2D([], [], color='k', marker='o', ls='none', mfc='none', ms=4, label='open: $\\nu$=1, 2'), plt.Line2D([], [], color='k', marker='o', ls='none', ms=4, label='filled: $\\nu$=3, 8')]
ax[0].legend(handles=hd, fontsize=6.5, ncol=2, loc='upper left')
fig.tight_layout(); save(fig, 'fig_speedup', rows, ['baseline', 'material', 'natoms', 'RA', 'order', 'baseline_s', 'dp_s', 'speedup'])

# memory and agreement
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0)); rows = []
RC = {'1': '#1b9e77', '2': '#d95f02', '3': '#7570b3', '8': '#e7298a'}
a = ax[0]
for ra, c in RC.items():
    for mat, mk in MK.items():
        rr = sorted([r for r in R if r['RA'] == ra and r['mat'] == mat], key=lambda r: int(r['natoms']))
        ns = sorted({int(r['natoms']) for r in rr})
        y = [max(float(r[k+'_rssGB']) for r in rr if int(r['natoms']) == n for k in ['dp1', 'dp8']) for n in ns]
        a.plot(ns, y, '-', marker=mk, color=c, ms=3.5, lw=0.8); rows += [['dp', ra, mat, n, v] for n, v in zip(ns, y)]
vm = [(int(r['natoms']), float(r[k+'_rssGB']), r['mat']) for r in R for k in ['van1', 'par8'] if r.get(k+'_rssGB')]
a.plot([x for x, _, _ in vm], [y for _, y, _ in vm], 'x', color='gray', ms=3.5, mew=0.7); rows += [['path_by_path', '', m, n, v] for n, v, m in vm]
a.axhline(1.5, color='k', ls='--', lw=0.7); a.text(9, 1.54, 'table budget 1.5 GB', fontsize=6.5, va='bottom', ha='left')
a.set_xlabel('atoms in cluster'); a.set_ylabel('peak resident memory [GB]'); a.set_ylim(0, 2.1); lab(a, 'a')
hd = [plt.Line2D([], [], color=c, lw=2, label=f'edge recursion, $\\nu={ra}$') for ra, c in RC.items()] + [plt.Line2D([], [], color='gray', marker='x', ls='none', label='path by path (all)')]
a.legend(handles=hd, fontsize=6.5, loc='center right', bbox_to_anchor=(1, 0.5))
a = ax[1]; bins = np.linspace(-8, -4, 33)
for labl, c, t in [('dp_van', '#c0392b', 'edge recursion vs serial'), ('dp_par', '#e69f00', 'edge recursion vs parallel'), ('van_par', '#555555', 'serial vs parallel'), ('dp1_dp8', '#1f4e9c', 'edge recursion 1 vs 8 threads')]:
    v = np.array([float(r[labl+'_max']) for r in R if r.get(labl+'_max')])
    a.hist(np.log10(np.maximum(v, 1e-12)), bins=bins, histtype='step', lw=1.2, color=c, label=t)
    rows += [['agreement_'+labl, '', '', '', x] for x in v]
a.axvline(-5, color='k', ls='--', lw=0.7); a.text(-4.97, a.get_ylim()[1]*0.95, '$10^{-5}$', fontsize=7, va='top')
a.set_xlabel(r'$\log_{10}$ (max |difference| / peak)'); a.set_ylabel('cases'); a.legend(fontsize=6.5, loc='upper left'); lab(a, 'b')
fig.tight_layout(); save(fig, 'fig_mem_acc', rows, ['quantity', 'RA', 'material', 'natoms', 'value'])
