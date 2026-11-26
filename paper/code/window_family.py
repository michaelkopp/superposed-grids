import numpy as np, itertools
from grids import family
def window(n):
    F = family(n); m, d, ks = F['m'], F['d'], F['ks']; z = F['zeta']
    cellv = (np.exp(1j*np.pi/6 + 1j*np.pi*np.arange(6)/3)/np.sqrt(3)) if m == 3 else (np.exp(1j*np.pi/4 + 1j*np.pi*np.arange(4)/2)/np.sqrt(2))
    def iv(j, a):
        out = []
        for k in ks[1:]:
            v = np.exp(2j*np.pi*k*j/n)*(np.conj(a) if F['conj'][k] else a); out += [v.real, v.imag]
        return np.array(out)
    P = np.array([sum(iv(j, cellv[c[j]]) for j in range(d)) for c in itertools.product(range(len(cellv)), repeat=d)])
    E = [iv(j, cellv[k+1] - cellv[k]) for j in range(d) for k in range(len(cellv)//2)]
    D = P.shape[1]; normals = []
    for S in itertools.combinations(range(len(E)), D - 1):
        M = np.array([E[i] for i in S]); u, s, vt = np.linalg.svd(M)
        if s[-1] < 1e-10: continue
        nv = vt[-1]
        for sg in (1, -1):
            nn = sg*nv; h = (P @ nn).max(); face = P[P @ nn >= h - 1e-9]
            if np.linalg.matrix_rank(face - face[0], tol=1e-8) == D - 1:
                if not any(np.linalg.norm(nn - x[0]) < 1e-8 for x in normals): normals.append((nn, h))
    return F, P, normals
for n in (9, 16, 24):
    F, P, nrm = window(n)
    D = P.shape[1]; npl = D//2
    N = np.array([x[0] for x in nrm])
    comp = np.array([[np.linalg.norm(v[2*i:2*i+2]) for i in range(npl)] for v in N])
    pairs = {(i, j): int(((comp[:, i] > 1e-9) & (comp[:, j] > 1e-9)).sum()) for i in range(npl) for j in range(i+1, npl)}
    print("n=%d: %d facets; normals with both components nonzero per pair of internal planes: %s; normals vanishing on some plane: %d" % (n, len(N), pairs, int((comp < 1e-9).any(axis=1).sum())))
