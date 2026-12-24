"""Diagnostic: same-centre B-C pairs in Granville's model, broken down by v = t_C - t_B and by t_B/H.
Normalised by Y H^2 log H / L^4 so that a bounded total is what Theorem 2 predicts."""
import math, sys
import numpy as np
from numba import njit, prange
from model import w, tvals

NV = 24
@njit(cache=True)
def pairs(n, H, hv, ht):
    r = math.sqrt(n); R = 3 + 3 * H * H / r
    s0 = int(r) - 2; s1 = int(r + R) + 2
    tb = np.zeros(256, np.int64); wb = np.zeros(256); tc = np.zeros(256, np.int64); wc = np.zeros(256)
    for s in range(s0, s1 + 1):
        nb = 0; nc = 0
        tmin, tmax = tvals(s, n, 1, s)
        for t in range(tmin, tmax + 1):
            p = s - t; q = s + t; m = p * q; j = m - n
            if j <= 0 or j >= p or p - j < r - H: continue
            wt = w(p) if t == 0 else w(p) * w(q)
            if wt > 0 and nb < 256: tb[nb] = t; wb[nb] = wt; nb += 1
        tmin, tmax = tvals(s, n, -int(H + R) - 4, -1)
        for t in range(tmin, tmax + 1):
            p = s - t; q = s + t; m = p * q
            if m >= n or p < 2 or m + p - n < r - H: continue
            wt = w(p) if t == 0 else w(p) * w(q)
            if wt > 0 and nc < 256: tc[nc] = t; wc[nc] = wt; nc += 1
        for x in range(nb):
            for y in range(nc):
                v = tc[y] - tb[x]
                b = 0 if v <= 0 else min(NV - 1, int(math.log2(v)) + 1)
                hv[b] += wb[x] * wc[y]
                ht[min(9, int(10 * tb[x] / H))] += wb[x] * wc[y]

@njit(parallel=True, cache=True)
def run(ns, H):
    HV = np.zeros((ns.shape[0], NV)); HT = np.zeros((ns.shape[0], 10))
    for i in prange(ns.shape[0]):
        pairs(ns[i], H, HV[i], HT[i])
    return HV, HT

rng = np.random.default_rng(2)
u = 0.1
for e in (24, 28, 34, 40, 46):
    X = 1 << e; Y = math.sqrt(X); L = math.log(Y); H = u * X ** 0.25 * math.log(X)
    ns = (X + rng.integers(0, X, 400000)).astype(np.int64)
    hv, ht = run(ns, H); hv = hv.mean(0); ht = ht.mean(0)
    norm = Y * H * H * math.log(H) / L ** 4 / X      # per-n normalisation
    print(f"2^{e}: H={H:.0f} total={hv.sum()/norm:.4f}  sqrtH={math.sqrt(H):.0f}")
    print("   v-bins (v in [2^(b-1),2^b)):", " ".join(f"{x/norm:.3f}" for x in hv[:int(math.log2(H))+3]))
    print("   t_B/H deciles:", " ".join(f"{x/norm:.3f}" for x in ht))
    sys.stdout.flush()
