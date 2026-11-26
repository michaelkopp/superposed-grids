"""Dual of the overlay of d grids for Z[zeta_n] = sum_j zeta^j Z[zeta_m] (m = 4 square grids, m = 3 hexagonal grids)."""
import numpy as np, math
from collections import defaultdict

def family(n):
    if n >= 8 and n & (n - 1) == 0:
        m = 4
    else:
        k = n
        while k % 2 == 0: k //= 2
        while k % 3 == 0: k //= 3
        assert k == 1 and n % 3 == 0 and n not in (3, 6), "n not in the family"
        m = 3
    ks = [k for k in range(1, n // 2 + 1) if math.gcd(k, n) == 1]
    d = len(ks)
    conj = {k: (k % m != 1) for k in ks}          # sigma_k restricted to Q(zeta_m): identity or conjugation
    return dict(n=n, m=m, d=d, ks=ks, conj=conj, zeta=np.exp(2j*np.pi/n))

def units(m):
    return np.exp(2j*np.pi*np.arange(6)/6) if m == 3 else np.array([1, 1j, -1, -1j])

def nearest(m, z):
    z = np.asarray(z)
    if m == 4:
        return np.round(z.real) + 1j*np.round(z.imag)
    w = np.exp(2j*np.pi/3)
    v = z.imag/w.imag; u = z.real - v*w.real
    best = None; bd = None
    for du in (0, 1):
        for dv in (0, 1):
            c = np.floor(u) + du + (np.floor(v) + dv)*w
            dd = np.abs(z - c)
            if best is None: best, bd = c, dd
            else:
                sel = dd < bd; best = np.where(sel, c, best); bd = np.where(sel, dd, bd)
    return best

def lattice_points(m, centre, radius):
    """points of Z[zeta_m] within radius of centre (in a-space)"""
    if m == 4:
        xs = np.arange(math.floor(centre.real - radius) - 1, math.ceil(centre.real + radius) + 2)
        ys = np.arange(math.floor(centre.imag - radius) - 1, math.ceil(centre.imag + radius) + 2)
        P = (xs[:, None] + 1j*ys[None, :]).ravel()
    else:
        w = np.exp(2j*np.pi/3); r = radius*1.2 + 2
        v0 = centre.imag/w.imag; u0 = centre.real - v0*w.real
        us = np.arange(math.floor(u0 - 2*r), math.ceil(u0 + 2*r) + 1); vs = np.arange(math.floor(v0 - 2*r), math.ceil(v0 + 2*r) + 1)
        P = (us[:, None] + vs[None, :]*w).ravel()
    return P[np.abs(P - centre) <= radius]

class Overlay:
    def __init__(self, n, q):
        self.F = F = family(n); self.n = n; m = F['m']; d = F['d']; z = F['zeta']
        q = np.asarray(q, float); qc = q[0::2] + 1j*q[1::2]          # internal slice point, one complex number per k in ks[1:]
        self.qc = dict(zip(F['ks'][1:], qc))
        self.t = []
        for j in range(d):
            s = 0j
            for k in F['ks'][1:]:
                v = z**(-k*j)*self.qc[k]
                s += np.conj(v) if F['conj'][k] else v
            self.t.append(s/d)
        # Voronoi cell vertices (relative to a centre) and the cells sharing them
        if m == 3:
            self.cellv = np.exp(1j*np.pi/6 + 1j*np.pi*np.arange(6)/3)/np.sqrt(3)
        else:
            self.cellv = np.exp(1j*np.pi/4 + 1j*np.pi*np.arange(4)/2)/np.sqrt(2)
    def zj(self, j, x):            # a-space coordinate of grid j at physical x
        F = self.F; return F['zeta']**(-j)*x/F['d'] + self.t[j]
    def xj(self, j, a):            # physical position of a-space point a of grid j
        F = self.F; return F['d']*F['zeta']**j*(a - self.t[j])
    def lam(self, A):              # physical lattice point sum_j zeta^j a_j
        z = self.F['zeta']; return sum(z**j*A[j] for j in range(len(A)))
    def tiles(self, R):
        F = self.F; m, d = F['m'], F['d']; U = units(m)
        out = []; types = []
        rr = R/d + 2
        # vertices of grid j
        for j in range(d):
            C = lattice_points(m, self.zj(j, 0), rr)
            V = {}
            for a in C:
                for v in a + self.cellv:
                    V.setdefault((round(v.real, 7), round(v.imag, 7)), (v, []))[1].append(a)
            for key, (v, cells) in V.items():
                if len(cells) != (3 if m == 3 else 4): continue
                x = self.xj(j, v)
                if abs(x) > R + 2: continue
                cells = sorted(cells, key=lambda a: np.angle(a - v))
                A = [nearest(m, self.zj(k, x)) for k in range(d)]
                poly = []
                for a in cells:
                    A[j] = a; poly.append(self.lam(A))
                out.append(poly); types.append(('v', j))
        # crossings of edges of grids i < j
        E = []
        for j in range(d):
            C = lattice_points(m, self.zj(j, 0), rr)
            Cset = set((round(a.real, 6), round(a.imag, 6)) for a in C)
            segs = []
            for a in C:
                for u in U[: len(U)//2]:
                    b = a + u
                    if (round(b.real, 6), round(b.imag, 6)) not in Cset: continue
                    # common edge of the cells of a and b: perpendicular bisector segment
                    mid = (a + b)/2; half = (1/(2*np.sqrt(3)) if m == 3 else 0.5)*1j*u
                    p0, p1 = self.xj(j, mid - half), self.xj(j, mid + half)
                    segs.append((p0, p1, a, b))
            E.append(segs)
        for i in range(d):
            for j in range(i + 1, d):
                bins = defaultdict(list); h = d
                for s in E[j]:
                    c = (s[0] + s[1])/2; bins[(math.floor(c.real/h), math.floor(c.imag/h))].append(s)
                for (p0, p1, a, b) in E[i]:
                    c = (p0 + p1)/2
                    if abs(c) > R + 2*d: continue
                    bx, by = math.floor(c.real/h), math.floor(c.imag/h)
                    for dx in (-1, 0, 1):
                        for dy in (-1, 0, 1):
                            for (r0, r1, e, f) in bins.get((bx + dx, by + dy), []):
                                # intersection of p0p1 and r0r1
                                rv = p1 - p0; sv = r1 - r0
                                den = (np.conj(rv)*sv).imag
                                if abs(den) < 1e-14: continue
                                tt = (np.conj(r0 - p0)*sv).imag/den; uu = (np.conj(r0 - p0)*rv).imag/den
                                if not (1e-12 < tt < 1 - 1e-12 and 1e-12 < uu < 1 - 1e-12): continue
                                x = p0 + tt*rv
                                if abs(x) > R + 2: continue
                                A = [nearest(m, self.zj(k, x)) for k in range(d)]
                                poly = []
                                for (ai, aj) in ((a, e), (b, e), (b, f), (a, f)):
                                    A[i] = ai; A[j] = aj; poly.append(self.lam(A))
                                out.append(poly); types.append(('x', i, j))
        keep = [k for k, p in enumerate(out) if max(abs(np.array(p))) <= R]
        return [np.array(out[k]) for k in keep], [types[k] for k in keep]

def shape_key(p):
    s = np.abs(np.roll(p, -1) - p)
    ang = []
    L = len(p)
    for k in range(L):
        u = p[(k + 1) % L] - p[k]; v = p[k - 1] - p[k]
        ang.append(abs(np.angle(u/v)))
    return (L, tuple(np.round(sorted(s), 6)), tuple(np.round(sorted(ang), 6)))

def grid_segments(O, R):
    """edges of the d grids within radius R, as lists of (p0, p1) per grid"""
    F = O.F; m, d = F['m'], F['d']; U = units(m); out = []
    for j in range(d):
        C = lattice_points(m, O.zj(j, 0), R/d + 2)
        Cset = set((round(a.real, 6), round(a.imag, 6)) for a in C); segs = []
        for a in C:
            for u in U[: len(U)//2]:
                b = a + u
                if (round(b.real, 6), round(b.imag, 6)) not in Cset: continue
                mid = (a + b)/2; half = (1/(2*np.sqrt(3)) if m == 3 else 0.5)*1j*u
                segs.append((O.xj(j, mid - half), O.xj(j, mid + half)))
        out.append(segs)
    return out
