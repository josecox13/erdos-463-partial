"""Exact second moments with multiplicity: Z_T(n) = number of witnesses m giving deficit_T(n) <= H.
All witnesses have p(m) >= sqrt(n) - H (balanced semiprimes or prime squares), so we list those m and
count per n. Reports  S_TT' = sum_n Z_T Z_T'  against the independence value (sum Z_T)(sum Z_T')/N,
and the theorem scales  H^4/L^4  (A-B, A-C)  and  sqrt(X) H^2/L^3  (B-C), L = log sqrt(X).
Usage: python moments.py"""
import math, sys
import numpy as np
from numba import njit, prange
from law import small_primes

@njit(cache=True)
def zcounts(a, S, ps, H):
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
    out = np.zeros(6)   # sumZA sumZB sumZC sumZAZB sumZAZC sumZBZC
    i0 = 0
    for k in range(S):
        n = a + k; r = math.sqrt(n)
        while i0 < M.shape[0] and M[i0] < n - H - 2: i0 += 1
        za = 0; zb = 0; zc = 0
        i = i0
        while i < M.shape[0] and M[i] <= n + r + 2:
            m = M[i]; p = P[i]
            if m < n:
                if m + p - n >= r - H: zc += 1
            elif m > n:
                j = m - n
                if j < p:
                    if j >= r - H: za += 1
                    if p - j >= r - H: zb += 1
            i += 1
        out[0] += za; out[1] += zb; out[2] += zc
        out[3] += za * zb; out[4] += za * zc; out[5] += zb * zc
    return out

@njit(parallel=True, cache=True)
def run(starts, S, ps, H):
    res = np.zeros((starts.shape[0], 6))
    for i in prange(starts.shape[0]):
        res[i] = zcounts(starts[i], S, ps, H)
    return res

if __name__ == "__main__":
    K = 256; S = 1 << 18
    print(" X     u    | sumZB/N  | AB/indep AC/indep BC/indep | AB/(H^4/L^4)  BC/(sqrtX H^2/L^3)")
    for e in (24, 28, 32):
        X = 1 << e; Ll = math.log(math.sqrt(X))
        ps = small_primes(int(math.sqrt(2 * X + 2 * S)) + 100)
        starts = np.array([X + (i * X) // K for i in range(K)], np.int64)
        for u in (0.05, 0.1, 0.2, 0.4):
            H = u * X ** 0.25 * math.log(X)
            res = run(starts, S, ps, H).sum(0); N = K * S
            ind = lambda a, b: res[a] * res[b] / N
            # theorem scales, rescaled from the sample to the whole of [X, 2X]
            scale = X / N
            print(f"2^{e} {u:4.2f} | {res[1]/N:.4f}  | {res[3]/ind(0,1):6.3f} {res[4]/ind(0,2):6.3f} {res[5]/ind(1,2):6.3f}  |"
                  f"  {res[3]*scale/(H**4/Ll**4):.3f}   {res[5]*scale/(math.sqrt(X)*H*H/Ll**3):.3f}")
            sys.stdout.flush()
