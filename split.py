"""Split sum_n Z_B Z_C into same-centre pairs (the witnesses share s = (p+q)/2: Theorem 2's main
term) and different-centre pairs. Conjecture: different-centre / independent -> 1, and
same-centre / independent ~ kappa / log X (relative weight sqrt(X) L / H^2).
Usage: python split.py [emin] [emax]"""
import math, sys, time
import numpy as np
from numba import njit, prange
from law import small_primes

@njit(cache=True)
def zsplit(a, S, ps, H):
    W = int(math.sqrt(a + S)) + 5
    lo = max(a - 2 * W, 2); hi = a + S + 2 * W; L = hi - lo
    lp = np.zeros(L, np.int64)
    for j in range(ps.shape[0]):
        p = ps[j]
        if p * p >= hi: break
        start = max(p * p, ((lo + p - 1) // p) * p)
        for x in range(start - lo, L, p):
            if lp[x] == 0: lp[x] = p
    ms = []; pp = []
    for x in range(L):
        if lp[x] != 0:
            m = lo + x
            if lp[x] >= math.sqrt(m) - H - 3:
                ms.append(m); pp.append(lp[x])
    M = np.array(ms); P = np.array(pp)
    out = np.zeros(4)   # sumZB sumZC sumZBZC sumZBZC_same
    sb = np.zeros(64, np.int64); sc = np.zeros(64, np.int64)
    i0 = 0
    for k in range(S):
        n = a + k; r = math.sqrt(n)
        while i0 < M.shape[0] and M[i0] < n - H - 2: i0 += 1
        zb = 0; zc = 0
        i = i0
        while i < M.shape[0] and M[i] <= n + r + 2:
            m = M[i]; p = P[i]; s2 = p + m // p     # 2s
            if m < n:
                if m + p - n >= r - H and zc < 64:
                    sc[zc] = s2; zc += 1
            elif m > n:
                j = m - n
                if j < p and p - j >= r - H and zb < 64:
                    sb[zb] = s2; zb += 1
            i += 1
        same = 0
        for x in range(zb):
            for y in range(zc):
                if sb[x] == sc[y]: same += 1
        out[0] += zb; out[1] += zc; out[2] += zb * zc; out[3] += same
    return out

@njit(parallel=True, cache=True)
def run(starts, S, ps, H):
    res = np.zeros((starts.shape[0], 4))
    for i in prange(starts.shape[0]):
        res[i] = zsplit(starts[i], S, ps, H)
    return res

if __name__ == "__main__":
    S, G = 1 << 18, 16
    KU = {0.1: 8192, 0.2: 2048, 0.3: 1024}
    emin = int(sys.argv[1]) if len(sys.argv) > 1 else 24
    emax = int(sys.argv[2]) if len(sys.argv) > 2 else 38
    print("  X    u   | BC/ind        same/ind      diff/ind      | same*logX | sec")
    for e in range(emin, emax + 1, 2):
        X = 1 << e; t0 = time.time()
        ps = small_primes(int(math.sqrt(2 * X + 2 * S)) + 100)
        for u in (0.1, 0.2, 0.3):
            K = min(KU[u], X // S)
            starts = np.array([X + (i * X) // K for i in range(K)], np.int64)
            H = u * X ** 0.25 * math.log(X)
            res = run(starts, S, ps, H)
            grp = res.reshape(G, K // G, 4).sum(1); Ng = (K // G) * S
            tot = res.sum(0); N = K * S
            cols = []
            for num in (lambda r: r[..., 2], lambda r: r[..., 3], lambda r: r[..., 2] - r[..., 3]):
                f = lambda r, NN: num(r) * NN / (r[..., 0] * r[..., 1])
                cols.append((f(tot, N), f(grp, Ng).std(ddof=1) / math.sqrt(G)))
            print(f"2^{e} {u:.1f} | " + "  ".join(f"{v:6.3f}±{s:.3f}" for v, s in cols) +
                  f"  |  {cols[1][0]*math.log(X):6.2f}   | {time.time()-t0:.0f}")
            sys.stdout.flush()
