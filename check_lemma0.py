"""Exhaustive check of Lemma 0 on sample windows: every witness m for A, B, C with deficit <= H is
m = pq (two primes, p = p(m)), and with s=(p+q)/2, t=(q-p)/2 the stated form of n holds with
k >= 1, t + k <= H + (s - r), |s - r| <= 1 + 3H^2/Y. Usage: python check_lemma0.py"""
import math
import numpy as np
from numba import njit, prange
from law import small_primes

@njit(cache=True)
def check(a, S, ps, H, Y):
    W = int(math.sqrt(a + S)) + 5
    lo = max(a - 2 * W, 2); hi = a + S + 2 * W; L = hi - lo
    lp = np.zeros(L, np.int64)
    for j in range(ps.shape[0]):
        p = ps[j]
        if p * p >= hi: break
        start = max(p * p, ((lo + p - 1) // p) * p)
        for x in range(start - lo, L, p):
            if lp[x] == 0: lp[x] = p
    bad = 0; nw = 0
    for k0 in range(S):
        n = a + k0; r = math.sqrt(n)
        for m in range(max(n - int(H) - 2, lo), min(n + int(r) + 3, hi)):
            p = lp[m - lo]
            if p == 0 or m == n: continue
            kind = -1
            if m > n:
                j = m - n
                if j < p and j >= r - H: kind = 0
                if j < p and p - j >= r - H:
                    kind = 1 if kind == -1 else 3   # both A and B
            else:
                if m + p - n >= r - H: kind = 2
            if kind == -1: continue
            k1 = 0 if kind == 3 else kind
            k2 = 1 if kind == 3 else kind
            for kk in range(k1, k2 + 1):
                nw += 1
                q = m // p
                # q must be prime: test by trial division
                isp = q >= 2
                d = 2
                while d * d <= q:
                    if q % d == 0:
                        isp = False; break
                    d += 1
                if not isp or q < p:
                    bad += 1; continue
                s = (p + q) // 2; t = (q - p) // 2
                if kk == 0: k = n - (s * s - s - t * t + t)
                elif kk == 1: k = s * s - t * t - n
                else: k = n - (s * s - t * t)
                if not (k >= 1 and t + k <= H + (s - r) + 1e-9 and abs(s - r) <= 1 + 3 * H * H / Y):
                    bad += 1
    return bad, nw

@njit(parallel=True, cache=True)
def run(starts, S, ps, H, Y):
    out = np.zeros((starts.shape[0], 2), np.int64)
    for i in prange(starts.shape[0]):
        b, w = check(starts[i], S, ps, H, Y)
        out[i, 0] = b; out[i, 1] = w
    return out

if __name__ == "__main__":
    for e in (22, 26, 30):
        X = 1 << e; Y = math.sqrt(X); S = 1 << 14; K = 64
        ps = small_primes(int(math.sqrt(2 * X + 2 * S)) + 100)
        starts = np.array([X + (i * X) // K for i in range(K)], np.int64)
        for u in (0.1, 0.5, 1.0):
            H = u * X ** 0.25 * math.log(X)
            o = run(starts, S, ps, H, Y).sum(0)
            print(f"X=2^{e} u={u}: {o[1]} witnesses checked, {o[0]} violations")
