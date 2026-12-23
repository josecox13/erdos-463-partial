"""Exact G(n) for all n < N (segmented), Erdos 463.
G(n) = max{m-n : m composite, n < m < n+p(m)} (0 if none).
For each segment [a, a+S) we sieve least prime factors on [a-W, a+S+W), W = sqrt(a+S)+3
(every relevant m satisfies m < n + p(m) <= n + sqrt(m)), then
M(n) = max{m composite : m - p(m) <= n-1} by a running maximum.
Prints, for each dyadic range, min G, min G/sqrt(n), and all n with G(n)=0.
Usage: python search.py N   (N a multiple of 2^24 is convenient)"""
import sys, time, math
import numpy as np
from numba import njit, prange

def small_primes(limit):
    s = np.ones(limit + 1, dtype=np.bool_); s[:2] = False
    for i in range(2, int(limit ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)

@njit(cache=True)
def segment(a, S, ps):
    W = int(math.sqrt(a + S)) + 3
    lo = max(a - W, 2)
    hi = a + S + W
    L = hi - lo
    lp = np.zeros(L, np.int64)
    for j in range(ps.shape[0]):
        p = ps[j]
        if p * p >= hi:
            break
        start = max(p * p, ((lo + p - 1) // p) * p)
        for x in range(start - lo, L, p):
            if lp[x] == 0:
                lp[x] = p
    # B[k] = max m with m - p(m) = a - 1 + k  (k in [0, S)), run0 = max m with m-p(m) < a-1
    B = np.zeros(S, np.int64)
    run = 0
    for x in range(L):
        if lp[x] == 0:
            continue
        m = lo + x
        Lm = m - lp[x]
        k = Lm - (a - 1)
        if k < 0:
            if m > run:
                run = m
        elif k < S:
            if m > B[k]:
                B[k] = m
    gmin = 1 << 60; gat = -1; rmin = 1e18; rat = -1
    zeros = np.zeros(128, np.int64); nz = 0
    for k in range(S):
        n = a + k
        if B[k] > run:
            run = B[k]          # now run = max m with m - p(m) <= n - 1
        g = run - n if run > n else 0
        if n >= 4:
            if g == 0:
                if nz < 128:
                    zeros[nz] = n
                nz += 1
            if g < gmin:
                gmin = g; gat = n
            r = g / math.sqrt(n)
            if r < rmin:
                rmin = r; rat = n
    return gmin, gat, rmin, rat, zeros, nz

@njit(parallel=True, cache=True)
def scan(S, nseg, ps, res, zs, nzs):
    for k in prange(nseg):
        gmin, gat, rmin, rat, zeros, nz = segment(k * S, S, ps)
        res[k, 0] = gmin; res[k, 1] = gat; res[k, 2] = rmin; res[k, 3] = rat
        zs[k, :] = zeros; nzs[k] = nz

if __name__ == "__main__":
    N = int(float(sys.argv[1]))
    S = 1 << 24
    nseg = (N + S - 1) // S
    ps = small_primes(int(math.sqrt(N + S)) + 100)
    res = np.zeros((nseg, 4)); zs = np.zeros((nseg, 128), np.int64); nzs = np.zeros(nseg, np.int64)
    t = time.time()
    scan(S, nseg, ps, res, zs, nzs)
    assert nzs.max() <= 128
    zeros = sorted(int(v) for k in range(nseg) for v in zs[k, :nzs[k]])
    print(f"N={nseg*S}: {time.time()-t:.1f}s; n>=4 with G(n)=0: {len(zeros)}, largest {zeros[-1]}")
    print(zeros)
    k = 1
    while k < nseg:
        sl = slice(k, 2 * k)
        i = k + int(np.argmin(res[sl, 0])); j = k + int(np.argmin(res[sl, 2]))
        print(f"[2^{24+int(math.log2(k))}, 2^{25+int(math.log2(k))}): min G = {int(res[i,0])} at n={int(res[i,1])};"
              f" min G/sqrt n = {res[j,2]:.4f} at n={int(res[j,3])}")
        k *= 2
