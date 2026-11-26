"""Vertex stars of the n = 9 tiling from a Sobol sample of the window. Usage: python3 vertex_stars_window9.py 320  (chunks of 2^20 points)"""
import numpy as np, itertools, time, pickle, sys
from scipy.spatial import ConvexHull
from scipy.stats import qmc
from collections import Counter
z = np.exp(2j*np.pi/9); w = np.exp(2j*np.pi/3)
def vec(j, a): return np.array([z**j*a, z**(2*j)*np.conj(a), z**(4*j)*a])
def intp(v): return np.array([v[1].real, v[1].imag, v[2].real, v[2].imag])
hexa = [np.exp(1j*np.pi/6 + 1j*np.pi*k/3)/np.sqrt(3) for k in range(6)]
units = [np.exp(1j*np.pi*k/3) for k in range(6)]
def hull_eq(pts):
    H = ConvexHull(pts); return np.unique(np.round(H.equations, 10), axis=0)
# window
Wpts = [sum(intp(vec(j, hexa[c[j]])) for j in range(3)) for c in itertools.product(range(6), repeat=3)]
EW = hull_eq(np.array(Wpts))
# facet windows W_u for the 18 edge vectors u = zeta^j e
Wu = []; dirs = []
for j in range(3):
    for e in units:
        seg = [e/2 + t*1j*e/np.sqrt(3) for t in (-0.5, 0.5)]
        others = [k for k in range(3) if k != j]
        pts = [intp(vec(j, s)) + intp(vec(others[0], hexa[c0])) + intp(vec(others[1], hexa[c1])) for s in seg for c0 in range(6) for c1 in range(6)]
        Wu.append(hull_eq(np.array(pts)))
        dirs.append(round(np.degrees(np.angle(z**j*e)) % 360, 3))
print("facets: W %d, W_u %s" % (len(EW), [len(x) for x in Wu][:6]))
lo = np.array(Wpts).min(axis=0); hi = np.array(Wpts).max(axis=0)
def inside(E, Y, tol=0.0): return np.all(Y @ E[:, :4].T + E[:, 4] <= tol, axis=1)
def star_of(code):
    d = sorted(dirs[u] for u in range(18) if code >> u & 1)
    seq = [round((d[(i + 1) % len(d)] - d[i]) % 360, 1) for i in range(len(d))]
    var = [tuple(seq[i:] + seq[:i]) for i in range(len(seq))]
    rs = seq[::-1]; var += [tuple(rs[i:] + rs[:i]) for i in range(len(rs))]
    return min(var)
Nchunks = int(sys.argv[1]); M = 2**20
sob = qmc.Sobol(4, scramble=True, seed=1)
sig = Counter(); nin = 0; t0 = time.time()
for c in range(Nchunks):
    Y = lo + (hi - lo)*sob.random(M)
    Y = Y[inside(EW, Y)]; nin += len(Y)
    B = np.zeros((len(Y), 18), bool)
    for u in range(18): B[:, u] = inside(Wu[u], Y)
    code = B @ (1 << np.arange(18))
    sig.update(Counter(code.tolist()))
    if (c + 1) % 16 == 0:
        st = set(star_of(k) for k in sig)
        print(c + 1, nin, len(sig), len(st), "%.0f s" % (time.time() - t0), flush=True)
stars = Counter()
for c, k in sig.items(): stars[star_of(c)] += k
print("samples in W", nin, " signatures", len(sig), " stars", len(stars))
pickle.dump(dict(sig=sig, stars=stars, nin=nin, dirs=dirs), open('winstars9.pkl', 'wb'))
print("rarest frequencies:", sorted(v/nin for v in stars.values())[:8])
