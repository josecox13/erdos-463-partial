"""Diagnostic for the correlations in law.py: centre s=(p+q)/2 of the best witness m=pq of each of
A, B, C. For n with two deficits <= H, how often do the two best witnesses share the centre, and what
is the offset of n from s^2? Usage: python centers.py [K] [log2 S]"""
import math, sys
import numpy as np
from numba import njit, prange
from law import small_primes

@njit(cache=True)
def window_m(a, S, ps):
    W = int(math.sqrt(a + S)) + 5
    lo = max(a - 2 * W, 2); hi = a + S + 2 * W; L = hi - lo
    lp = np.zeros(L, np.int64)
    for j in range(ps.shape[0]):
        p = ps[j]
        if p * p >= hi: break
        start = max(p * p, ((lo + p - 1) // p) * p)
        for x in range(start - lo, L, p):
            if lp[x] == 0: lp[x] = p
    mA = np.zeros(S, np.int64); mB = np.zeros(S, np.int64); mC = np.zeros(S, np.int64)
    Bk = np.zeros(S, np.int64); run = 0
    for x in range(L):
        if lp[x] == 0: continue
        m = lo + x; k = m - lp[x] - (a - 1)
        if k < 0:
            if m > run: run = m
        elif k < S:
            if m > Bk[k]: Bk[k] = m
    for k in range(S):
        if Bk[k] > run: run = Bk[k]
        mA[k] = run
    sm = np.zeros(L + 1, np.int64); sx = np.zeros(L + 1, np.int64); sm[L] = 1 << 62
    for x in range(L - 1, -1, -1):
        sm[x] = sm[x + 1]; sx[x] = sx[x + 1]
        if lp[x] != 0 and lo + x - lp[x] < sm[x]:
            sm[x] = lo + x - lp[x]; sx[x] = lo + x
    for k in range(S):
        mB[k] = sx[a + k + 1 - lo]
    pm = 0; px = 0
    for x in range(L):
        n = lo + x
        if n >= a and n < a + S: mC[n - a] = px
        if lp[x] != 0 and n + lp[x] > pm:
            pm = n + lp[x]; px = n
    return mA, mB, mC, lp, lo

@njit(cache=True)
def centre(m, lp, lo):
    p = lp[m - lo]; q = m // p
    return (p + q) // 2

@njit(parallel=True, cache=True)
def diag(starts, S, ps, us, X):
    K = starts.shape[0]; nu = us.shape[0]; c = X ** 0.25 * math.log(X)
    joint = np.zeros((K, 3, nu)); same = np.zeros((K, 3, nu))
    for i in prange(K):
        a = starts[i]
        mA, mB, mC, lp, lo = window_m(a, S, ps)
        for k in range(S):
            n = a + k; r = math.sqrt(n)
            dA = r - (mA[k] - n); pB = lp[mB[k] - lo]; dB = r - (n - mB[k] + pB)
            pC = lp[mC[k] - lo]; dC = r - (mC[k] + pC - n)
            sA = centre(mA[k], lp, lo); sB = centre(mB[k], lp, lo); sC = centre(mC[k], lp, lo)
            for h in range(nu):
                H = us[h] * c
                if dA <= H and dB <= H:
                    joint[i, 0, h] += 1; same[i, 0, h] += sA == sB
                if dA <= H and dC <= H:
                    joint[i, 1, h] += 1; same[i, 1, h] += sA == sC
                if dB <= H and dC <= H:
                    joint[i, 2, h] += 1; same[i, 2, h] += sB == sC
    return joint, same

if __name__ == "__main__":
    K = int(sys.argv[1]) if len(sys.argv) > 1 else 32
    S = 1 << (int(sys.argv[2]) if len(sys.argv) > 2 else 21)
    us = np.array([0.1, 0.2, 0.4, 0.8])
    for e in (28, 34):
        X = 1 << e
        ps = small_primes(int(math.sqrt(2 * X + 2 * S)) + 100)
        starts = np.array([X + (i * X) // K for i in range(K)], np.int64)
        joint, same = diag(starts, S, ps, us, float(X))
        print(f"X=2^{e}: fraction of joint events whose two best witnesses share the centre")
        for h, u in enumerate(us):
            J = joint[:, :, h].sum(0); Sm = same[:, :, h].sum(0)
            print(f"  u={u}: A&B {Sm[0]/J[0]:.3f} (n={J[0]:.0f})  A&C {Sm[1]/J[1]:.3f}  B&C {Sm[2]/J[2]:.3f} (n={J[2]:.0f})")
