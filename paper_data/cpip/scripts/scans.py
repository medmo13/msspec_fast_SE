"""fig_theta: polar scans I(theta) of the three methods for four cases where all methods finished, and their
differences divided by the peak. The scans (rep 0 of the main pass) are copied from review/work/promise/runs into
data/scans/ so that the figure can be rebuilt from the repository alone. Writes figures/fig_theta.{pdf,png,csv}."""
import csv, pathlib, shutil
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = pathlib.Path(__file__).resolve().parents[1]; ROOT = H.parents[1]; S = H/'data/scans'; S.mkdir(exist_ok=True)
REPO = H.parent if (H.parent/'code').is_dir() else None   # inside the release repository: work in <repo>/work, code in <repo>/code/src
WORK = REPO/'work' if REPO else ROOT/'review/work'; CODE = REPO/'code/src' if REPO else ROOT/'edgedp_omp/src'
RUNS = WORK/'promise/runs'
CASES = [('Al_fcc', 3, 14, 1, 6), ('Ni_fcc', 4, 50, 1, 4), ('Fe_bcc', 5, 39, 3, 4), ('Al_fcc', 5, 83, 8, 3)]
METH = [('van1', 'serial path enumeration', 'k', '-', 2.2), ('par8', 'parallel path enumeration', '#e69f00', '--', 1.4),
        ('dp1', 'edge recursion, 1 thread', '#0072b2', ':', 1.6)]
theta = np.linspace(-70, 70, 141)   # default polar scan of msspec/calculator.py get_theta_scan
def load(m, p, ra, o, k):
    f = S/f'{m}_p{p}_ra{ra}_o{o}_{k}.npy'; src = RUNS/f'full_{m}_p{p}_ra{ra}_o{o}_{k}_r0'/'cs.npy'
    if src.exists(): shutil.copy(src, f)
    a = np.load(f); assert a.shape == theta.shape and np.isfinite(a).all(), (f, a.shape); return a
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False,
                     'xtick.direction': 'out', 'ytick.direction': 'out'})
fig, ax = plt.subplots(2, 4, figsize=(7.2, 3.6), sharex=True, gridspec_kw=dict(height_ratios=[2, 1.2]))
rows = []
for c, (m, p, n, ra, o) in enumerate(CASES):
    I = {k: load(m, p, ra, o, k) for k, *_ in METH}; pk = np.abs(I['van1']).max()
    for k, lab, col, ls, lw in METH:
        ax[0, c].plot(theta, I[k]/pk, color=col, ls=ls, lw=lw, label=lab)
    for k, lab, col, ls, lw in METH[1:]:
        ax[1, c].plot(theta, (I[k]-I['van1'])/pk*1e6, color=col, ls=ls, lw=1.0)
    ax[1, c].axhline(0, color='0.6', lw=0.5)
    ax[0, c].set_title(f"{m.split('_')[0]}, {n} atoms\n$\\nu$={ra}, order {o}", fontsize=7.5)
    ax[0, c].text(-0.2, 1.08, f'({"abcd"[c]})', transform=ax[0, c].transAxes, fontweight='bold')
    ax[1, c].set_xlabel(r'polar angle $\theta$ [deg]'); ax[1, c].set_ylim(-15, 15)
    print(m, n, 'RA', ra, 'o', o, 'max|dp1-van|/peak %.2e' % (np.abs(I['dp1']-I['van1']).max()/pk),
          'max|par-van|/peak %.2e' % (np.abs(I['par8']-I['van1']).max()/pk))
    for i, t in enumerate(theta):
        rows.append(dict(case=f'{m}_{n}_ra{ra}_o{o}', theta_deg=t, **{f'I_{k}': I[k][i] for k, *_ in METH}, peak_van1=pk))
ax[0, 0].set_ylabel('intensity / peak'); ax[1, 0].set_ylabel(r'difference / peak [$10^{-6}$]')
fig.legend(*ax[0, 0].get_legend_handles_labels(), loc='upper center', ncol=3, fontsize=7, frameon=False)
fig.tight_layout(h_pad=0.4, w_pad=0.6, rect=(0, 0, 1, 0.93))
for e in ['pdf', 'png']: fig.savefig(H/'figures'/f'fig_theta.{e}', dpi=200)
with open(H/'figures/fig_theta.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, list(rows[0])); w.writeheader(); w.writerows(rows)
print('wrote fig_theta', len(rows), 'csv rows')
