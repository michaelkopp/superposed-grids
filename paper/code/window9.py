import numpy as np, itertools, math
from scipy.spatial import ConvexHull
z = np.exp(2j*np.pi/9); w = np.exp(2j*np.pi/3)
ks = [1, 2, 4]                         # physical k=1, internal k=2,4
# theta = zeta + 1/zeta in the three real embeddings
th = {k: 2*np.cos(2*np.pi*k/9) for k in ks}
# units +-theta^a (theta-1)^b ; list Pisot ones (phys > 1, internal < 1)
P = []
for a in range(-12, 13):
    for b in range(-12, 13):
        v = {k: th[k]**a*(th[k]-1)**b for k in ks}
        if abs(v[1]) > 1 and abs(v[2]) < 1 and abs(v[4]) < 1:
            P.append((abs(v[1]), a, b, v[2], v[4]))
P.sort()
print("Pisot units (|phys|, a, b, sigma2, sigma4):")
for p in P[:8]: print("  %.4f  a=%d b=%d  %.4f %.4f" % p)
# the earlier eps = 1/(theta (theta^2-2)^3); theta^2-2 as element: value in embedding k is th[k]**2-2
eps = {k: 1/(th[k]*(th[k]**2-2)**3) for k in ks}
print("eps:", eps)
# window W: internal projection of the Voronoi cell of Z[zeta9] (trace form) = sum of internal projections of three hexagons
def emb(x_coeffs):  # element sum_i c_i zeta^i -> (phys, s2, s4) complex
    return np.array([sum(c*np.exp(2j*np.pi*k*i/9) for i, c in enumerate(x_coeffs)) for k in ks])
# hexagon of Z[w] in a-space: vertices e^{i pi/6} w^k / sqrt3; map a -> (zeta^j a, sigma2(zeta^j a), sigma4(zeta^j a)),
# sigma2 acts on Z[w] by conjugation, sigma4 trivially
hexa = [np.exp(1j*np.pi/6 + 1j*np.pi*k/3)/np.sqrt(3) for k in range(6)]
def vec(j, a):
    return np.array([z**j*a, z**(2*j)*np.conj(a), z**(4*j)*a])
# check: lattice points of zeta^j Z[w] are vec(j, a) with a in Z[w]: compare with emb
for j in range(3):
    a = 2 + 3*w
    coeffs = np.zeros(6); 
    # zeta^j (2 + 3 zeta^3)
    coeffs[j] += 2; coeffs[j+3] += 3
    assert np.allclose(emb(coeffs), vec(j, a))
V = []
for c in itertools.product(range(6), repeat=3):
    v = sum(vec(j, hexa[c[j]]) for j in range(3))
    V.append([v[1].real, v[1].imag, v[2].real, v[2].imag])
V = np.array(V)
H = ConvexHull(V)
Wv = V[H.vertices]
print("window: %d vertices, %d facets (triangulated), volume %.4f" % (len(Wv), len(H.simplices), H.volume))
# facet normals (merge coplanar)
eqs = np.unique(np.round(H.equations, 8), axis=0)
print("distinct facet hyperplanes:", len(eqs))
def inside(X, tol=1e-9):
    return np.all(X @ eqs[:, :4].T + eqs[:, 4] <= tol, axis=1)
for name, u in [("eps 15.58", eps)] + [("unit %.3f" % p[0], {1: None, 2: p[3], 4: p[4]}) for p in P[:4]]:
    S = Wv.copy()
    S[:, 0:2] *= u[2]; S[:, 2:4] *= u[4]
    print(name, " u*W inside W:", inside(S).all(), "  max violation", (S @ eqs[:, :4].T + eqs[:, 4]).max())
# facet normals of eps*W vs W
D = np.diag([eps[2], eps[2], eps[4], eps[4]])
Di = np.linalg.inv(D)
n = eqs[:, :4]; n2 = n @ Di; n2 /= np.linalg.norm(n2, axis=1)[:, None]
common = sum(np.min(np.minimum(np.linalg.norm(n - x, axis=1), np.linalg.norm(n + x, axis=1))) < 1e-6 for x in n2)
print("facet normals of eps*W that are normals of W:", common, "of", len(n2))
np.save("W9_vertices.npy", Wv); np.save("W9_eqs.npy", eqs)
