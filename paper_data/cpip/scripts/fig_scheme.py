"""fig_scheme: path-by-path summation against the edge recursion, drawn on the 14-atom fcc Al cluster of the test
set (3 atomic planes, emitter in the third plane from the surface), plus the number of times a scattering matrix F is
applied up to scattering order n by each method. Writes figures/fig_scheme.{pdf,png,csv} (csv: atom coordinates and
counts). Needs msspec on PYTHONPATH for the cluster builder."""
import csv, pathlib
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, Polygon
from ase.build import bulk
from msspec.utils import hemispherical_cluster
H = pathlib.Path(__file__).resolve().parents[1]
cl = hemispherical_cluster(bulk('Al', crystalstructure='fcc', a=4.05), planes=3, emitter_plane=2)
X = cl.positions.round(3); N = len(X)
assert N == 14 and np.allclose(X[0], 0)
def atom(x, y, z): return int(np.argmin(np.linalg.norm(X - np.array([x, y, z]), axis=1)))
e = 0
az, el = np.radians(24), np.radians(20)
def proj(p):
    x, y, z = p; u = x*np.cos(az) - y*np.sin(az); v = x*np.sin(az) + y*np.cos(az)
    return np.array([u, z*np.cos(el)*1.25 + v*np.sin(el)]), v*np.cos(el) - z*np.sin(el)
P = np.array([proj(p)[0] for p in X]); depth = np.array([proj(p)[1] for p in X])
BLUE, RED, ORANGE, GREEN, MAG = '#0072b2', '#d55e00', '#e69f00', '#009e73', '#cc3399'

def cluster(ax, label):
    for z in sorted(np.unique(X[:, 2])):
        q = [proj((x, y, z))[0] for x, y in [(-4.9, 0), (0, -4.9), (4.9, 0), (0, 4.9)]]
        ax.add_patch(Polygon(q, closed=True, fc='0.55', ec='0.55', alpha=0.10, lw=0.6, zorder=0))
    far = depth.max() - depth
    for i in np.argsort(-depth):
        col = MAG if i == e else '#c9ced6'; r = 0.40 + 0.06*far[i]/far.max()
        ax.add_patch(Circle(P[i], r, fc=col, ec='0.25', lw=0.6, zorder=2))
        ax.add_patch(Circle(P[i] + r*np.array([-0.3, 0.3]), r*0.3, fc='white', ec='none', alpha=0.55, zorder=2.1))
        if i in label:
            ax.text(*P[i], label[i], ha='center', va='center', fontsize=8.5, zorder=6, fontweight='bold')
    ax.set_xlim(-5.6, 6.0); ax.set_ylim(-1.9, 7.9); ax.set_aspect('equal'); ax.axis('off')

def arrow(ax, p, q, col, off=0.0, ls='-', lw=1.6, shrink=0.45, z=4):
    d = (q - p)/np.linalg.norm(q - p); n = np.array([-d[1], d[0]])*off
    ax.add_patch(FancyArrowPatch(p + d*shrink + n, q - d*shrink + n, arrowstyle='-|>', mutation_scale=9,
                                 color=col, lw=lw, ls=ls, zorder=z, shrinkA=0, shrinkB=0))

def detector(ax, p, col, d=(0.35, 1.0), length=1.9):
    d = np.array(d)/np.linalg.norm(d); q = p + d*length
    arrow(ax, p, q, col, ls=(0, (3, 2)), lw=1.3, shrink=0.4)
    ax.text(*(q + d*0.45), r'$\hat{\mathbf{k}}$', color=col, ha='center', va='center', fontsize=9)

plt.rcParams.update({'font.size': 8, 'mathtext.fontset': 'stix'})
fig = plt.figure(figsize=(7.2, 2.85))
axA = fig.add_axes([0.0, 0.17, 0.355, 0.82]); axB = fig.add_axes([0.355, 0.17, 0.355, 0.82])
axC = fig.add_axes([0.79, 0.19, 0.195, 0.69])

# (a) two order-3 paths that share the legs e -> a -> b
a, b, c, d = atom(-2.025, 0, 2.025), atom(0, 0, 4.05), atom(-4.05, 0, 4.05), atom(2.025, -2.025, 4.05)
cluster(axA, {e: '$e$', a: '$a$', b: '$b$', c: '$c$', d: '$d$'})
for col, off, end in [(ORANGE, 0.17, c), (GREEN, -0.17, d)]:
    arrow(axA, P[e], P[a], col, off); arrow(axA, P[a], P[b], col, off); arrow(axA, P[b], P[end], col, 0.0)
detector(axA, P[c], ORANGE, (-0.35, 1.0)); detector(axA, P[d], GREEN, (0.55, 1.0))

# (b) all partial waves arriving at j along different bonds, combined into the bond j -> l
j = atom(2.025, 0, 2.025)
i1, i2, i3, l = e, atom(0, 2.025, 2.025), atom(0, 0, 4.05), atom(4.05, 0, 4.05)
cluster(axB, {e: '$i_1$', j: '$j$', l: '$l$', i2: '$i_2$', i3: '$i_3$'})
for i in (i1, i2, i3): arrow(axB, P[i], P[j], BLUE)
arrow(axB, P[j], P[l], RED, lw=2.4); detector(axB, P[l], RED, (0.3, 1.0))
axB.annotate(r'$\mathbf{S}_n(i,j)$', xy=(P[e] + P[j])/2, xytext=(3.4, -1.5), color=BLUE, fontsize=9,
             arrowprops=dict(arrowstyle='-', color=BLUE, lw=0.6), ha='center')
axB.annotate(r'$\mathbf{S}_{n+1}(j,l)$', xy=(P[j] + P[l])/2, xytext=(4.5, 1.4), color=RED, fontsize=9,
             arrowprops=dict(arrowstyle='-', color=RED, lw=0.6), ha='center')

for x, t in [(0.01, '(a)'), (0.365, '(b)'), (0.715, '(c)')]: fig.text(x, 0.94, t, fontsize=9, fontweight='bold')
fig.text(0.04, 0.095, r'$\mathbf{\Phi}_{bc}\,\mathbf{F}(a,b,c)\;\mathbf{F}(e,a,b)\,\mathbf{R}_{ea}$', color='#a86f00', fontsize=9)
fig.text(0.04, 0.025, r'$\mathbf{\Phi}_{bd}\,\mathbf{F}(a,b,d)\;\mathbf{F}(e,a,b)\,\mathbf{R}_{ea}$', color='#00704f', fontsize=9)
fig.text(0.40, 0.06, r'$\mathbf{S}_{n+1}(j,l)=\sum_{i\neq j}\;\mathbf{F}(i,j,l)\,\mathbf{S}_n(i,j)$', fontsize=9.5)

# (c) applications of F up to scattering order n
orders = np.arange(2, 7)
van = [sum((m - 1)*(N - 1)**m for m in range(2, n + 1)) for n in orders]
dp = [(N - 1)**2 + (n - 2)*N*(N - 1)**2 for n in orders]
axC.semilogy(orders, van, 'ks-', ms=4, lw=1.4, label='path enumeration')
axC.semilogy(orders, dp, 'o--', color=BLUE, ms=4, lw=1.4, label='edge recursion')
axC.set_xticks(orders); axC.set_xlabel('scattering order $n$')
axC.set_ylabel(r'applications of $\mathbf{F}$'); axC.legend(frameon=False, fontsize=7, loc='upper left')
axC.spines[['top', 'right']].set_visible(False)

for ext in ('pdf', 'png'): fig.savefig(H/'figures'/f'fig_scheme.{ext}', dpi=250)
with open(H/'figures/fig_scheme.csv', 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['kind', 'index_or_order', 'x_A', 'y_A', 'z_A', 'path_by_path', 'edge_recursion'])
    for i, p in enumerate(X): w.writerow(['atom', i, *p, '', ''])
    for n, v, q in zip(orders, van, dp): w.writerow(['count', n, '', '', '', v, q])
print('atoms e,a,b,c,d', e, a, b, c, d, 'i,j,l', i1, i2, i3, j, l); print('van', van); print('dp', dp)
