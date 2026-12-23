"""Numerical test of Yu's Theorem 1.1 (zenodo 25065057) for Erdos 463.
E_A(X,H) = #{n in [X,2X] : G(n) >= sqrt(n) - H}; Yu: |E_A| ~ 4(sqrt2-1) sqrt(X) H^2/(log X)^2
for X^{1/15+d} <= H = o(X^{1/4} log X). We sample K windows of 2^22 consecutive n spread over
[X,2X], count exactly in each, and scale by (X+1)/(sampled n). Also report the Poisson model
of Tong section 8: P(G(n) < sqrt(n) - H) = exp(-4 sqrt(n) a(H/sqrt n)/log^2 n), a(e)=e+(1-e)log(1-e).
Usage: python yu_check.py"""
import math, sys
import numpy as np
from numba import njit, prange

def small_primes(limit):
    s = np.ones(limit + 1, dtype=np.bool_); s[:2] = False
    for i in range(2, int(limit ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)

@njit(cache=True)
def gvals(a, S, ps):
    # exact G(n) for n in [a, a+S); same algorithm as search.py, but with an exact start:
    # run must be max m with m - p(m) <= n-1 over ALL composite m; any such m with m>n has
    # m < n + sqrt(m), so sieving [a - W, a+S+W) and seeding run from m < a suffices.
    W = int(math.sqrt(a + S)) + 3
    lo = max(a - W, 2); hi = a + S + W; L = hi - lo
    lp = np.zeros(L, np.int64)
    for j in range(ps.shape[0]):
        p = ps[j]
        if p * p >= hi: break
        start = max(p * p, ((lo + p - 1) // p) * p)
        for x in range(start - lo, L, p):
            if lp[x] == 0: lp[x] = p
    B = np.zeros(S, np.int64); run = 0
    for x in range(L):
        if lp[x] == 0: continue
        m = lo + x; k = m - lp[x] - (a - 1)
        if k < 0:
            if m > run: run = m
        elif k < S:
            if m > B[k]: B[k] = m
    g = np.zeros(S, np.int64)
    for k in range(S):
        n = a + k
        if B[k] > run: run = B[k]
        g[k] = run - n if run > n else 0
    return g

@njit(parallel=True, cache=True)
def counts(starts, S, ps, Hs):
    out = np.zeros((starts.shape[0], Hs.shape[0]))      # empirical counts
    mod = np.zeros((starts.shape[0], Hs.shape[0]))      # Poisson model expectation
    for i in prange(starts.shape[0]):
        a = starts[i]; g = gvals(a, S, ps)
        for k in range(S):
            n = a + k; r = math.sqrt(n); ln2 = math.log(n) ** 2
            for h in range(Hs.shape[0]):
                H = Hs[h]
                if g[k] >= r - H: out[i, h] += 1
                e = H / r
                mod[i, h] += 1 - math.exp(-4 * r * (e + (1 - e) * math.log(1 - e)) / ln2)
    return out, mod

if __name__ == "__main__":
    S = 1 << 22; K = 16
    for e in (26, 29, 32, 34):
        X = 1 << e
        ps = small_primes(int(math.sqrt(2 * X + 2 * S)) + 100)
        starts = np.array([X + (i * X) // K for i in range(K)], np.int64)
        lx = math.log(X); c = X ** 0.25 * lx
        Hs = np.array([0.05 * c, 0.1 * c, 0.2 * c, 0.4 * c, 0.8 * c])
        out, mod = counts(starts, S, ps, Hs)
        scale = (X + 1) / (K * S)
        print(f"X=2^{e}  X^(1/4)logX={c:.0f}")
        for h, H in enumerate(Hs):
            emp = out[:, h].sum() * scale; yu = 4 * (math.sqrt(2) - 1) * math.sqrt(X) * H * H / lx ** 2
            print(f"  H={H/c:.2f}*X^(1/4)logX  empirical={emp:.4g}  Yu={yu:.4g}  ratio={emp/yu:.3f}"
                  f"  Poisson={mod[:, h].sum()*scale:.4g}  frac={emp/(X+1):.4f}")
        sys.stdout.flush()
