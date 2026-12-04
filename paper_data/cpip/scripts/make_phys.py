"""Convergence figure, EDAC figure and numbers_phys.tex of the CPiP paper.
Reads data/phys/{inv,conv}_p<planes>_e<KE>.npz, data/phys/eig_p<planes>.npz and data/phys/edac_timing.jsonl (copied from the campaign).
Writes figures/fig_conv.{pdf,png,csv}, figures/fig_edac.{pdf,png,csv}, numbers_phys.tex."""
import json, csv, pathlib, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = pathlib.Path(__file__).resolve().parents[1]; D = H/'data/phys'; F = H/'figures'
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'xtick.direction': 'out',
                     'ytick.direction': 'out', 'legend.frameon': False, 'savefig.bbox': 'tight', 'pdf.fonttype': 42})
NAT = {4: 50, 5: 83}; KES = (297, 120); NUS = (1, 2, 4, 6, 8); NUSHOW = 6
def lab(a, s): a.text(-0.14, 1.06, f'({s})', transform=a.transAxes, fontweight='bold', fontsize=10, va='bottom')
def save(fig, name, rows, cols):
    fig.savefig(F/f'{name}.pdf'); fig.savefig(F/f'{name}.png', dpi=200)
    with open(F/f'{name}.csv', 'w', newline='') as f: w = csv.writer(f); w.writerow(cols); w.writerows(rows)
    print('wrote', name, len(rows), 'csv rows')
pk = lambda y: y/np.max(y)
def err(a, b): a, b = pk(a), pk(b); return np.linalg.norm(a-b)/np.linalg.norm(b)
inv, conv, E = {}, {}, {}
for pl in NAT:
    for ke in KES:
        inv[pl, ke] = np.load(D/f'inv_p{pl}_e{ke}.npz'); conv[pl, ke] = np.load(D/f'conv_p{pl}_e{ke}.npz')
        assert np.allclose(inv[pl, ke]['theta'], conv[pl, ke]['theta'])
    E[pl] = np.load(D/f'eig_p{pl}.npz')
orders = list(conv[4, 297]['orders']); nus = list(conv[4, 297]['nus'])
ERR = {(pl, ke, nu, o): err(conv[pl, ke]['cs'][nus.index(nu), orders.index(o)], inv[pl, ke]['cs'])
       for pl in NAT for ke in KES for nu in nus for o in orders}
ratio = {(pl, ke): float(conv[pl, ke]['cs'][-1, -1].mean()/inv[pl, ke]['cs'].mean()) for pl in NAT for ke in KES}
# ---- figure
fig = plt.figure(figsize=(7.2, 5.6)); gs = fig.add_gridspec(2, 2, hspace=0.45, wspace=0.32); ax = [fig.add_subplot(gs[i, j]) for i in (0, 1) for j in (0, 1)]
rows = []; pl, ke = 5, KES[0]; th = inv[pl, ke]['theta']
ax[0].plot(th, pk(inv[pl, ke]['cs']), 'k', lw=1.4, label='full inversion')
for o, c in zip((1, 2, 3, 10), ('#c0392b', '#e69f00', '#4fa3d9', '#1f4e9c')):
    y = pk(conv[pl, ke]['cs'][nus.index(NUSHOW), orders.index(o)]); ax[0].plot(th, y, color=c, lw=0.9, label=f'series, order {o}')
    rows += [['a', f'order{o}', t, v] for t, v in zip(th, y)]
rows += [['a', 'inversion', t, v] for t, v in zip(th, pk(inv[pl, ke]['cs']))]
ax[0].set_xlabel(r'polar angle $\theta$ [deg]'); ax[0].set_ylabel('intensity / peak'); ax[0].set_ylim(0, 1.5); ax[0].set_yticks([0, 0.5, 1]); ax[0].legend(fontsize=6.5, ncol=3, loc='upper center', columnspacing=0.8, handlelength=1.2); lab(ax[0], 'a')
cm = {1: '#c0392b', 2: '#e69f00', 4: '#4fa3d9', 6: '#2a9d8f', 8: '#1f4e9c'}
for a, ke_, s in ((ax[1], KES[0], 'b'), (ax[2], KES[1], 'c')):
    for pl in (5, 4):
        for nu in NUS:
            y = [ERR[pl, ke_, nu, o]*100 for o in orders]
            a.plot(orders, y, '-', marker='o', ms=3.5, lw=0.8, color=cm[nu], mfc=cm[nu] if pl == 5 else 'none', label=rf'$\nu={nu}$' if pl == 5 else None)
            rows += [[s, f'p{pl}_nu{nu}', o, v] for o, v in zip(orders, y)]
    a.set_yscale('log'); a.set_xlabel('scattering order'); a.set_ylabel(r'relative $L^2$ difference [%]'); a.set_title(rf'{ke_} eV', fontsize=8.5); lab(a, s)
ax[1].legend(fontsize=6.5, ncol=3)
for pl_, mk, mf in ((5, 'o', None), (4, 'o', 'none')):
    e, r = E[pl_]['energy'], E[pl_]['rho']; ax[3].plot(e, r, '-', marker=mk, ms=4, lw=0.8, color='k', mfc='k' if mf is None else 'none', label=f'{NAT[pl_]} atoms')
    rows += [['d', f'p{pl_}', x, y] for x, y in zip(e, r)]
ax[3].axhline(1, color='gray', ls='--', lw=0.7); ax[3].set_xlabel('kinetic energy [eV]'); ax[3].set_ylabel(r'spectral radius $\rho(G_{0}\,t)$'); ax[3].legend(fontsize=7); lab(ax[3], 'd')
save(fig, 'fig_conv', rows, ['panel', 'series', 'x', 'y'])
# ---- numbers
pa, pb = 4, 5; best = min(((ERR[pa, KES[0], nu, o], nu, o) for nu in nus if nu >= 4 for o in orders)); eb, nub, ob = best
f1 = lambda x: f'{x*100:.0f}'
def rng(pl, ke, nu_min=4): v = [ERR[pl, ke, nu, o]*100 for nu in nus if nu >= nu_min for o in orders if o >= 4]; return min(v), max(v)
txt = []
txt.append(f"At the lowest scattering order the series is far from the inversion, as expected for a cluster in which a photoelectron scatters many times: at order 1 the difference is {ERR[pa, KES[0], 4, 1]*100:.0f}\\,\\% ({NAT[pa]} atoms, {KES[0]}\\,eV). "
           f"Raising the order does not lower the difference steadily. For the {NAT[pa]}-atom cluster at {KES[0]}\\,eV and $\\nu\\ge4$ it falls to between {rng(pa, KES[0])[0]:.0f} and {rng(pa, KES[0])[1]:.0f}\\,\\% from order 4 on, with the lowest value of {eb*100:.1f}\\,\\% at order {ob} and $\\nu={nub}$ (Fig.~\\ref{{fig:conv}}b). "
           f"For the {NAT[pb]}-atom cluster the difference stays between {rng(pb, KES[0])[0]:.0f} and {rng(pb, KES[0])[1]:.0f}\\,\\% at orders 4 to 10, and it varies from one order to the next. "
           f"At {KES[1]}\\,eV the differences are larger, between {rng(pa, KES[1])[0]:.0f} and {rng(pa, KES[1])[1]:.0f}\\,\\% for {NAT[pa]} atoms and between {rng(pb, KES[1])[0]:.0f} and {rng(pb, KES[1])[1]:.0f}\\,\\% for {NAT[pb]} atoms (Fig.~\\ref{{fig:conv}}c).")
nu_d = [min(ERR[pb, KES[0], nu, o] for o in orders if o >= 4)*100 for nu in nus]
fac = lambda pl, ke: max(ERR[pl, ke, 4, o]/ERR[pl, ke, 8, o] for o in orders if o >= 4)
txt.append(f"The Rehr--Albers order matters: for $\\nu=1$ the difference does not fall below {min(ERR[pa, KES[0], 1, o] for o in orders if o>=4)*100:.0f}\\,\\% in the {NAT[pa]}-atom cluster at {KES[0]}\\,eV, and going from $\\nu=4$ to 8 lowers it by a factor of up to {fac(pa, KES[0]):.1f} there and up to {fac(pb, KES[0]):.1f} for {NAT[pb]} atoms.")
r5, r4 = E[pb], E[pa]
rho = lambda pl, e: float(E[pl]['rho'][list(E[pl]['energy']).index(e)])
e10 = ERR[pa, KES[0], nub, 10]*100
txt.append(f"The spectral radius of the kernel (Fig.~\\ref{{fig:conv}}d) explains this. At {KES[0]}\\,eV it is {rho(pa, 297.0):.2f} for {NAT[pa]} atoms and {rho(pb, 297.0):.2f} for {NAT[pb]} atoms, so that the series diverges for both clusters; "
           f"for {NAT[pb]} atoms it is above one at all the energies tested ({min(r5['rho']):.2f} to {max(r5['rho']):.2f} between {int(r5['energy'].min())} and {int(r5['energy'].max())}\\,eV), and for {NAT[pa]} atoms it ranges from {min(r4['rho']):.2f} to {max(r4['rho']):.2f}. "
           f"The lowest difference of {eb*100:.1f}\\,\\% at order {ob} is therefore a minimum of a series that diverges at higher orders (the difference is {e10:.1f}\\,\\% at order 10), and it must not be read as convergence. "
           f"For these clusters the series cannot be used at high orders without a renormalisation~\\cite{{Takatsu2022}}, which is not available together with the recursion (Sec.~\\ref{{sec:program}}).")
open(H/'phys_conv_text.tex', 'w').write(' '.join(txt)+'\n')
lo = lambda pl: min(ERR[pl, KES[0], nu, o] for nu in nus if nu >= 4 for o in orders if o >= 4)*100
hi = lambda pl: max(ERR[pl, KES[0], nu, o] for nu in nus if nu >= 4 for o in orders if o >= 4)*100
N = {'physErrLo': f'{lo(4):.0f}', 'physErrHi': f'{hi(4):.0f}', 'physErrLoB': f'{lo(5):.0f}', 'physErrHiB': f'{hi(5):.0f}',
     'physRhoA': f'{rho(4, 297.0):.2f}', 'physRhoB': f'{rho(5, 297.0):.2f}', 'physRhoAmin': f'{min(E[4]["rho"]):.2f}', 'physRhoAmax': f'{max(E[4]["rho"]):.2f}',
     'physAtomsMax': NAT[5], 'physAtomsA': NAT[4], 'physAtomsB': NAT[5], 'physKeA': KES[0], 'physKeB': KES[1], 'physOrderBest': ob,
     'physErrBestPct': f'{eb*100:.1f}', 'physRatioRange': f'{min(abs(v-1) for v in ratio.values())*100:.0f} to {max(abs(v-1) for v in ratio.values())*100:.0f}', 'physNuShow': NUSHOW}
N['nAtomsMin'] = min(int(r['natoms']) for r in csv.DictReader(open(H/'data/full_summary_wall.csv')))
edac_file = D/'edac_timing.jsonl'
if edac_file.exists():
    exec(open(H/'scripts/make_edac_part.py').read())
else: N['physEdacText'] = '\\textbf{[EDAC pending]}'; N['physConcl'] = '\\textbf{[pending]}'
with open(H/'numbers_phys.tex', 'w') as f:
    f.write('% Generated by scripts/make_phys.py from data/phys. Do not edit by hand.\n')
    for k, v in N.items():
        f.write(f'\\newcommand{{\\{k}}}{{{v}}}\n' if k not in ('physConvText', 'physEdacText', 'physConcl') else f'\\newcommand{{\\{k}}}{{{v}}}\n')
    f.write('\\newcommand{\\physConvText}{\\input{phys_conv_text}}\n')
print(open(H/'numbers_phys.tex').read()); print(open(H/'phys_conv_text.tex').read())
