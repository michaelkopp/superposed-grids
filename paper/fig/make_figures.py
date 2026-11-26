"""Figures for the paper; run from this directory with grids.py on the path."""
import sys, pickle, numpy as np
import os
CODE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'code')
sys.path.insert(0, CODE)
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection
from grids import Overlay, grid_segments, shape_key
plt.rcParams.update({'font.family': 'serif', 'font.size': 9, 'mathtext.fontset': 'cm'})
PAL = ['#D9A441', '#2F5D8C', '#8FB9B3', '#B5654A', '#6B4E71', '#7A9A4A', '#C9C3B3', '#3E7C59', '#E0805F', '#4F6D8A', '#A88C5A', '#5C6573', '#B493BB']
def label(p):
    if len(p) == 3: return 'tri'
    a = np.degrees(min(abs(np.angle((p[(k+1) % 4] - p[k])/(p[k-1] - p[k]))) for k in range(4)))
    return round(a, 2)
def order_labels(n):
    from grids import family
    F = family(n); d = F['d']
    if F['m'] == 3:
        return ['tri'] + [round(60*k/d, 2) for k in range(1, int(1.5*d) + 1) if k != d]
    return [round(90*k/d, 2) for k in range(d, 0, -1)]
from matplotlib.colors import LinearSegmentedColormap
RAMP = LinearSegmentedColormap.from_list('ramp', ['#E3EEE9', '#9CC5C0', '#3F6E8C', '#1B2A49'])
GOLD = '#D9A441'
def colour(p):
    """tiles at grid vertices (triangles, and squares of the square family) gold; rhombi at crossings by angle"""
    L = label(p)
    if L == 'tri': return GOLD
    return RAMP(0.08 + 0.92*L/90.)
def draw_tiles(ax, tiles, n, box, lw=0.25):
    polys = []; fc = []; sq_gold = (n & (n - 1) == 0)
    for p in tiles:
        if np.max(np.abs(p.real)) > box + 1.5 or np.max(np.abs(p.imag)) > box + 1.5: continue
        polys.append(np.c_[p.real, p.imag]); fc.append(GOLD if (sq_gold and label(p) == 90.0) else colour(p))
    ax.add_collection(PolyCollection(polys, facecolors=fc, edgecolors='#1d2430', linewidths=lw))
    ax.set_xlim(-box, box); ax.set_ylim(-box, box); ax.set_aspect('equal'); ax.axis('off')
def draw_grids(ax, segs, box, cols=('#C0392B', '#1E8449', '#2F5D8C', '#6C3483'), lw=0.8):
    for j, S in enumerate(segs):
        ax.add_collection(LineCollection([[(a.real, a.imag), (b.real, b.imag)] for a, b in S], colors=cols[j % len(cols)], linewidths=lw))
    ax.set_xlim(-box, box); ax.set_ylim(-box, box); ax.set_aspect('equal'); ax.axis('off')

q9 = [0.13, -0.21, 0.05, 0.05]
# Figure 1: the three grids and the tiling (n = 9)
O = Overlay(9, q9); tl, ty = O.tiles(26.)
fig, axs = plt.subplots(1, 2, figsize=(6.6, 3.3))
draw_grids(axs[0], grid_segments(O, 26.), 11)
draw_tiles(axs[1], tl, 9, 11)
for ax, t in zip(axs, ['(a)', '(b)']): ax.text(-11, 11.6, t, fontsize=9)
plt.subplots_adjust(wspace=0.05, left=0.01, right=0.99, top=0.93, bottom=0.01)
plt.savefig('fig_grids9.pdf'); plt.close()

# Figure 2: the family, n = 8, 12, 16, 24
fig, axs = plt.subplots(2, 2, figsize=(6.4, 6.4))
for ax, n, t in zip(axs.ravel(), [8, 12, 16, 24], ['$n=8$', '$n=12$', '$n=16$', '$n=24$']):
    F = Overlay(n, np.zeros(40)).F
    q = np.random.default_rng(n).uniform(-0.4, 0.4, 2*(F['d'] - 1))
    tl, _ = Overlay(n, q).tiles(16.)
    draw_tiles(ax, tl, n, 8.5, lw=0.3); ax.text(-8.5, 9.0, t, fontsize=9)
plt.subplots_adjust(wspace=0.06, hspace=0.1, left=0.01, right=0.99, top=0.95, bottom=0.01)
plt.savefig('fig_family.pdf'); plt.close()

# Figure 3: n = 9 near the symmetric slice, radius 40
qs = 1e-6*np.array([0.3, -0.7, 0.5, 0.2])
O = Overlay(9, qs); tl, _ = O.tiles(42.)
fig, ax = plt.subplots(figsize=(6.4, 6.4))
draw_tiles(ax, tl, 9, 28, lw=0.2)
plt.subplots_adjust(left=0.005, right=0.995, top=0.995, bottom=0.005)
plt.savefig('fig_symmetric9.pdf'); plt.close()
print("figures 1-3 done")

# Figure 4: the twelve most frequent vertex stars (n = 9), frequencies from the window sample
from collections import defaultdict
W = pickle.load(open(os.path.join(CODE, 'winstars9.pkl'), 'rb')); st = W['stars']; Nw = W['nin']
T = pickle.load(open(os.path.join(CODE, 'ov_9_200.pkl'), 'rb'))['tiles']
corn = defaultdict(list)
for p in T:
    for k in range(len(p)):
        corn[(round(p[k].real, 6), round(p[k].imag, 6))].append((p, k))
def key_at(v, lst):
    dirs = set()
    for p, k in lst:
        for nb in (p[(k + 1) % len(p)], p[k - 1]): dirs.add(round(np.degrees(np.angle(nb - v)) % 360, 3) % 360)
    d = sorted(dirs); seq = [round((d[(i + 1) % len(d)] - d[i]) % 360, 1) for i in range(len(d))]
    var = [tuple(seq[i:] + seq[:i]) for i in range(len(seq))]; rs = seq[::-1]; var += [tuple(rs[i:] + rs[:i]) for i in range(len(rs))]
    return min(var)
examples = {}
for key, lst in corn.items():
    v = complex(*key)
    if abs(v) > 150: continue
    s = key_at(v, lst)
    if s not in examples: examples[s] = [p - v for p, k in lst]
top = [s for s, c in st.most_common(12)]
fig, axs = plt.subplots(2, 6, figsize=(6.6, 2.6))
for ax, s in zip(axs.ravel(), top):
    polys = examples[s]
    ax.add_collection(PolyCollection([np.c_[p.real, p.imag] for p in polys], facecolors=[colour(p) for p in polys], edgecolors='#1d2430', linewidths=0.5))
    ax.plot([0], [0], 'o', ms=1.6, color='#1d2430')
    ax.set_xlim(-2.05, 2.05); ax.set_ylim(-2.05, 2.05); ax.set_aspect('equal'); ax.axis('off')
    ax.set_title('%.4f' % (st[s]/Nw), fontsize=8, pad=1)
plt.subplots_adjust(wspace=0.04, hspace=0.18, left=0.01, right=0.99, top=0.92, bottom=0.01)
plt.savefig('fig_stars9.pdf'); plt.close()
print("star with 18 edges:", [(s, st[s]/Nw) for s in st if len(s) >= 17])

# Figure 5: diffraction (n = 9)
D = pickle.load(open(os.path.join(CODE, 'diffr9.pkl'), 'rb'))
kp, I = D['kp'], D['I']; m = I > 1e-3
fig, ax = plt.subplots(figsize=(3.4, 3.4))
ax.scatter(kp[m].real, kp[m].imag, s=90*I[m], c='#1d2430', edgecolors='none')
ax.set_xlim(-2.55, 2.55); ax.set_ylim(-2.55, 2.55); ax.set_aspect('equal')
ax.tick_params(labelsize=7); ax.set_xlabel(r'$k_1$', fontsize=8); ax.set_ylabel(r'$k_2$', fontsize=8)
plt.subplots_adjust(left=0.16, right=0.98, top=0.98, bottom=0.13)
plt.savefig('fig_diffraction9.pdf'); plt.close()
print("figures 4-5 done")
