import numpy as np, sys, time
from collections import Counter
from grids import Overlay, shape_key, family
def exact(n):
    F = family(n); d = F['d']; m = F['m']; res = Counter()
    if m == 3:
        res['tri'] = 4/(np.sqrt(3)*d)
        for k in range(1, d):
            dl = 60*k/d
            for a in (dl, 60 - dl, min(dl + 60, 120 - dl)):
                res[round(a, 2)] += (d - k)*3*4/(9*d*d)*np.sin(np.radians(a))
    else:
        res['sq'] = 1/d
        for k in range(1, d):
            dl = 90*k/d
            for a in (dl, 90 - dl):
                res[round(a, 2)] += (d - k)*2/(d*d)*np.sin(np.radians(a))
    return res
n = int(sys.argv[1]); R = float(sys.argv[2])
F = family(n); q = np.random.default_rng(5).uniform(-2, 2, 2*(F['d'] - 1))
t0 = time.time(); tl, ty = Overlay(n, q).tiles(R)
cnt = Counter()
for p in tl:
    L, s, a = shape_key(p)
    cnt['tri' if L == 3 else round(min(np.degrees(a)), 2)] += 1
ex = exact(n); area = np.pi*R*R
print("n=%d d=%d R=%g tiles %d (%.0f s)" % (n, F['d'], R, len(tl), time.time() - t0))
for k in sorted(ex, key=str):
    kk = 'sq' if k == 'sq' else k
    obs = cnt.get(90.0 if k == 'sq' else k, 0)/area
    print("  %-6s exact %.5f  observed %.5f  ratio %.3f" % (k, ex[k], obs, obs/ex[k]))
