"""Bragg peaks of the n = 9 vertex set; needs ov_9_200.pkl from patch9.py; writes diffr9.pkl."""
import numpy as np, pickle, itertools, time, sys
n = 9; ks = [1, 2, 4]
B = []
for i in range(6):
    row = []
    for k in ks:
        z = np.exp(2j*np.pi*k*i/9); row += [z.real, z.imag]
    B.append(row)
B = np.array(B); Bs = np.linalg.inv(B).T
print("dual basis norms", np.round(np.linalg.norm(Bs, axis=1), 3), " phys", np.round(np.linalg.norm(Bs[:, :2], axis=1), 3))
T = pickle.load(open('ov_9_200.pkl', 'rb'))
X = np.unique(np.round(np.concatenate([np.array(p) for p in T['tiles']]), 7))
X = X[np.abs(X) <= 190]
print("points", len(X))
rng = range(-4, 5)
C = np.array(list(itertools.product(rng, repeat=6)))
K = C @ Bs
kp = K[:, 0] + 1j*K[:, 1]; kperp = np.linalg.norm(K[:, 2:], axis=1)
sel = (np.abs(kp) <= 2.6) & (kperp <= 1.2)
print("candidates", sel.sum())
kp = kp[sel]; kperp = kperp[sel]
t0 = time.time()
A = np.empty(len(kp), complex)
for s in range(0, len(kp), 200):
    A[s:s+200] = np.exp(2j*np.pi*np.real(np.conj(kp[s:s+200])[:, None]*X[None, :])).mean(axis=1)
I = np.abs(A)**2
print("amplitudes %.1f s" % (time.time() - t0))
o = np.argsort(-I)
for j in o[:12]: print("  |k|=%.4f  arg=%.1f  |k_perp|=%.4f  I=%.4f" % (abs(kp[j]), np.degrees(np.angle(kp[j])), kperp[j], I[j]))
pickle.dump(dict(kp=kp, kperp=kperp, I=I), open('diffr9.pkl', 'wb'))
