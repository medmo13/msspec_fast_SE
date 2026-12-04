# exec'd by make_phys.py: EDAC vs edge recursion timing. Uses H, D, F, plt, np, json, save, lab, N.
AT = {3: 14, 4: 50, 5: 83, 6: 183}
recs = [json.loads(l) for l in open(D/'edac_timing.jsonl')]
assert all(r['rc'] == 0 for r in recs), 'failed runs in edac_timing.jsonl'
med = {}
for m in ('edac', 'dp_nu1', 'dp_nu3'):
    for p in AT:
        for o in (2, 4, 6, 10):
            v = [r['t'] for r in recs if r['method'] == m and r['planes'] == p and r['order'] == o]
            assert len(v) == 3, (m, p, o, len(v)); med[m, p, o] = float(np.median(v))
ns = [json.loads(l) for l in open(D/'edac_timing_nostream.jsonl')]
strm = {o: med['dp_nu3', 6, o] for o in (2, 4, 6, 10)}; rss_ns = max(r['rss_GB'] for r in ns if r['method'] == 'dp_nu3')
for o in (2, 4, 6, 10): med['dp_nu3', 6, o] = float(np.median([r['t'] for r in ns if r['method'] == 'dp_nu3' and r['order'] == o]))   # table in memory (budget raised to 8 GB)
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.7), sharey=True); rows = []
cl = {'edac': 'k', 'dp_nu1': '#1f4e9c', 'dp_nu3': '#4fa3d9'}; nm = {'edac': 'EDAC', 'dp_nu1': r'edge recursion, $\nu=1$', 'dp_nu3': r'edge recursion, $\nu=3$'}
for i, o in enumerate((2, 6, 10)):
    for m in cl:
        y = [med[m, p, o] for p in AT]; ax[i].plot(list(AT.values()), y, '-o', ms=3.5, lw=0.9, color=cl[m], label=nm[m])
        rows += [[m, o, AT[p], med[m, p, o]] for p in AT]
    ax[i].set_xscale('log'); ax[i].set_yscale('log'); ax[i].set_xticks(list(AT.values())); ax[i].set_xticklabels([str(v) for v in AT.values()], fontsize=7); ax[i].minorticks_off(); ax[i].set_xlabel('atoms in cluster'); ax[i].set_title(f'scattering order {o}', fontsize=8.5); lab(ax[i], 'abc'[i])
ax[0].set_ylabel('time [s]'); ax[0].legend(fontsize=6.5)
save(fig, 'fig_edac', rows, ['method', 'order', 'atoms', 'median_time_s'])
wins = [(p, o) for p in AT for o in (2, 4, 6, 10) if med['dp_nu1', p, o] < med['edac', p, o]]
w3 = [(p, o) for p in AT for o in (2, 4, 6, 10) if med['dp_nu3', p, o] < med['edac', p, o]]
fmt = lambda L: ', '.join(f"{AT[p]} atoms at order {o}" for p, o in L)
tx = (f"The times are medians of three runs of the whole process. The time of MsSpec contains a part that does not depend on the scattering order, "
      f"about {med['dp_nu1', 3, 2]:.1f}\\,s for the {AT[3]}-atom cluster, against {med['edac', 3, 2]:.2f}\\,s for the whole EDAC run. "
      f"For the small clusters EDAC is therefore faster: at {AT[3]} atoms by a factor of {med['dp_nu1', 3, 10]/med['edac', 3, 10]:.0f} to {med['dp_nu1', 3, 2]/med['edac', 3, 2]:.0f}, "
      f"at {AT[5]} atoms and order 4 by a factor of {med['dp_nu1', 5, 4]/med['edac', 5, 4]:.1f}. "
      f"The time of EDAC grows with the scattering order and with the number of atoms, from {med['edac', 3, 2]:.2f}\\,s to {med['edac', 6, 10]:.1f}\\,s over the clusters and orders of Fig.~\\ref{{fig:edac}}, "
      f"while the time of the recursion at $\\nu=1$ changes little with the order ({med['dp_nu1', 6, 4]:.1f}\\,s at order 4 and {med['dp_nu1', 6, 10]:.1f}\\,s at order 10 for {AT[6]} atoms). "
      f"The recursion at $\\nu=1$ is faster than EDAC for {fmt(wins)}"
      f"; at $\\nu=3$ it is " + (f"faster only for {fmt(w3)}, " if w3 else "not faster in any of these cases, ") + ""
      f"and for {AT[6]} atoms at order 10 it needs {med['dp_nu3', 6, 10]:.0f}\\,s against {med['edac', 6, 10]:.0f}\\,s for EDAC. "
      f"For this cluster at $\\nu=3$ the table needs {rss_ns:.1f}\\,GB; with the default budget it is streamed and the time at order 10 is {strm[10]:.0f}\\,s instead, so that the streaming costs a factor of {strm[4]/med['dp_nu3', 6, 4]:.1f} to {strm[10]/med['dp_nu3', 6, 10]:.1f}. The values in Fig.~\\ref{{fig:edac}} for this cluster are those with the table in memory. "
      f"Both programs thus have a range in which they are faster, and the recursion is not a replacement for EDAC: its purpose in MsSpec is to give the series the same path rule and filter as the path enumeration at orders at which the enumeration cannot be run.")
inc = lambda m: (med[m, 6, 10]-med[m, 6, 4])/6
tx += (f" At {AT[6]} atoms the time increases by {inc('dp_nu1'):.2f}\\,s per scattering order for the recursion at $\\nu=1$, by {inc('dp_nu3'):.1f}\\,s at $\\nu=3$ and by {inc('edac'):.1f}\\,s for EDAC (orders 4 to 10). "
       f"The speed of the recursion at $\\nu=1$ does not come with accuracy: Sec.~\\ref{{sec:conv}} shows that the series at $\\nu=1$ stays far from the full inversion.")
N['physEdacText'] = tx
N['physConcl'] = ("it shows that for compact copper clusters the series is limited by its convergence and not by its cost: the spectral radius of the kernel is above one for the larger cluster at all the energies tested, and the series then differs from the full inversion at every order")
print('EDAC medians (s):'); [print(k, round(v, 2)) for k, v in sorted(med.items())]
