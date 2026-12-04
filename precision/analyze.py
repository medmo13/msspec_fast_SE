import numpy as np, csv, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
cases=[(3,3),(3,4),(3,5),(4,3),(4,4)]
L=lambda v,p,o: np.load(f'runs/{v}_p{p}o{o}/cs.npy')
rows=[['case','peak_judge','err_single_enum','err_single_DP','err_DPD','single_DP_minus_DPD_rel','single_enum_vs_DP_rel']]
for p,o in cases:
    j=L('dbl',p,o); pk=np.abs(j).max(); e=lambda x: np.abs(x-j).max()/pk
    s,d,q=L('sgl',p,o),L('dp',p,o),L('dpd',p,o)
    assert np.isfinite(j).all() and j.shape==s.shape
    rows.append([f'p{p}o{o}',pk,e(s),e(d),e(q),np.abs(d-q).max()/pk,np.abs(s-d).max()/pk])
w=csv.writer(open('summary.csv','w')); w.writerows(rows)
print(rows[0]); 
for r in rows[1:]: print(r[0],' '.join(f'{x:.3e}' for x in r[1:]))
x=np.arange(len(cases)); fig,ax=plt.subplots(figsize=(8,4.5))
for k,(c,l) in enumerate([(2,'single enumeration'),(3,'single DP'),(4,'DP, double state (DPD)')]):
    ax.bar(x+(k-1)*0.27,[r[c] for r in rows[1:]],0.27,label=l)
ax.set_yscale('log'); ax.set_ylim(1e-7,1e-4); ax.axhline(1e-6,color='k',ls=':',lw=1); ax.text(4.4,1.15e-6,'cs output quantum ~1e-6 (E12.6)',ha='right',fontsize=8); ax.set_xticks(x); ax.set_xticklabels([r[0] for r in rows[1:]])
ax.set_ylabel('max|x - judge| / peak(judge)'); ax.set_title('Error vs full-double enumeration (Al fcc, 1 thread)'); ax.legend(); ax.grid(axis='y',alpha=.3)
fig.tight_layout(); fig.savefig('dpdbl.png',dpi=130)
