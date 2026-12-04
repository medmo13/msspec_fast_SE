"""fig_stereo: stereographic PED maps I(theta, phi) of the three methods and the absolute differences to vanilla
divided by the vanilla maximum, in the house style of research_symmetric_inversion/ped_stereo/methods_scan.py
(polar pcolormesh, gouraud, r = tan(theta/2), gray on one shared scale, magma for the differences).
The scans are copied from review/work/promise/runs/<prefix>_<case>_<method>/stereo.npz into data/stereo/.
Usage: stereo.py <prefix> <case,case,...>  with case = Mat_lat:planes:RA:order. Writes figures/fig_stereo.{pdf,png,csv}."""
import csv, pathlib, shutil, sys
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = pathlib.Path(__file__).resolve().parents[1]; ROOT = H.parents[1]; S = H/'data/stereo'; S.mkdir(exist_ok=True)
REPO = H.parent if (H.parent/'code').is_dir() else None   # inside the release repository: work in <repo>/work, code in <repo>/code/src
WORK = REPO/'work' if REPO else ROOT/'review/work'; CODE = REPO/'code/src' if REPO else ROOT/'edgedp_omp/src'
RUNS = WORK/'promise/runs'
pre = sys.argv[1]; CASES = [tuple(c.split(':')) for c in sys.argv[2].split(',')]
METH = [('van1', 'serial\npath enumeration'), ('par8', 'parallel\npath enumeration'), ('dp1', 'edge recursion')]
NAT, RAW = {}, {}

def load(m, p, ra, o, k):
    f = S/f'{m}_p{p}_ra{ra}_o{o}_{k}.npz'; src = RUNS/f'{pre}_{m}_p{p}_ra{ra}_o{o}_{k}'/'stereo.npz'
    if src.exists(): shutil.copy(src, f)
    d = np.load(f); th, ph, cs = d['th'], d['ph'], d['cs']; RAW[(m, p, ra, o, k)] = (th, ph, cs)
    # MsSpec uses fewer phi points on rings near the pole (1 point at theta 0): interpolate each ring
    # (periodic in phi) onto one common phi axis of NP points.
    ut, up = np.unique(th), np.linspace(0, 360, int(d['NP'])); G = np.full((ut.size, up.size), np.nan)
    for i, t in enumerate(ut):
        r = th == t; x, y = ph[r], cs[r]
        if x.size > 1: keep = x < 360; x, y = x[keep], y[keep]
        G[i] = np.interp(up, x, y, period=360) if x.size > 1 else y[0]
    assert not np.isnan(G).any() and np.isfinite(G).all(), f    # every (theta, phi) cell filled
    return ut, up, G

plt.rcParams.update({'font.size': 7})
nr = len(CASES); fig = plt.figure(figsize=(7.2, 1.38*nr + 0.3))
rows = []
for r, (m, p, ra, o) in enumerate(CASES):
    G = {k: load(m, p, ra, o, k) for k, _ in METH}
    ut, up, ref = G['van1']
    vmin, vmax = float(ref.min()), float(ref.max())
    dmax = max(np.abs(G[k][2]-ref).max() for k in ('dp1', 'par8'))/vmax   # one scale for both diff panels
    PHI, R = np.meshgrid(np.radians(up), np.tan(np.radians(ut/2)))
    panels = [(k, G[k][2], 'gray', vmin, vmax, lab) for k, lab in METH] + \
             [(k+'d', np.abs(G[k][2]-ref)/vmax*1e6, 'magma', 0, dmax*1e6, f'|{"recursion" if k=="dp1" else "parallel"} $-$ serial|\n/ max [$10^{{-6}}$]')
              for k, lab in [('dp1', 'edge recursion'), ('par8', 'parallel')]]
    for c, (k, Z, cm, lo, hi, title) in enumerate(panels):
        ax = fig.add_subplot(nr, 5, 5*r + c + 1, projection='polar')
        im = ax.pcolormesh(PHI, R, Z, shading='gouraud', cmap=cm, vmin=lo, vmax=hi, rasterized=True)
        ax.set_theta_zero_location('N'); ax.set_theta_direction(-1)
        ax.set_yticks(np.tan(np.radians(np.arange(0, 91, 30)/2))); ax.set_yticklabels(['', '30°', '60°', ''] if c == 0 else [], fontsize=5.5, color='0.85')
        ax.set_xticks(np.radians(np.arange(0, 360, 90))); ax.set_xticklabels([])
        ax.grid(lw=0.3, alpha=0.5)
        cb = fig.colorbar(im, ax=ax, shrink=0.75, pad=0.12); cb.ax.tick_params(labelsize=5.5)
        if r == 0: ax.set_title(title, fontsize=7, pad=9)
        if c == 0:
            ax.text(-0.3, 0.5, f"({'abcd'[r]}) {m.split('_')[0]}, $\\nu$={ra}\norder {o}", transform=ax.transAxes,
                    rotation=90, va='center', ha='center', fontsize=7)
    th0, ph0, c0 = RAW[(m, p, ra, o, 'van1')]
    for k, _ in METH[1:]:   # differences on the computed points, no interpolation
        th1, ph1, c1 = RAW[(m, p, ra, o, k)]; assert np.array_equal(th0, th1) and np.array_equal(ph0, ph1)
        print(m, p, 'RA', ra, 'o', o, f'{c0.size} points', f'max|{k}-van1|/max = %.2e' % (np.abs(c1-c0).max()/c0.max()))
    for i in range(c0.size):
        rows.append(dict(case=f'{m}_p{p}_ra{ra}_o{o}', theta_deg=th0[i], phi_deg=ph0[i],
                         **{f'I_{k}': RAW[(m, p, ra, o, k)][2][i] for k, _ in METH}, max_van1=c0.max()))
fig.subplots_adjust(left=0.06, right=0.97, top=1 - 0.4/(1.38*nr + 0.3), bottom=0.02, wspace=0.5, hspace=0.12)
for e in ['pdf', 'png']: fig.savefig(H/'figures'/f'fig_stereo.{e}', dpi=300)
with open(H/'figures/fig_stereo.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, list(rows[0])); w.writeheader(); w.writerows(rows)
print('wrote fig_stereo', len(rows), 'csv rows')
