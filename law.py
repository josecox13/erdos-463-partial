"""Limit law of the deficits at scale n^(1/4) log n, for three quantities (exact, sampled windows):
  A(n) = max{m-n : m composite, n<m<n+p(m)}            (= G(n); Erdos 463, Yu's A)
  B(n) = n - min{m-p(m) : m>n composite}                (= D(n); Erdos 463, Yu's B, OEIS A401176)
  C(n) = F(n) - n, F(n) = max{m+p(m) : m<n composite}   (Erdos 385)
Deficit d_T(n) = sqrt(n) - T(n). Conjecture: for n uniform in [X,2X] and H = u X^(1/4) log X,
  P(d_T <= H) -> F(u) = 1 - int_1^2 exp(-2u^2/sqrt t) dt, for each T, and the three are
  asymptotically independent. Usage: python law.py [K windows] [log2 window]"""
import math, sys
import numpy as np
from numba import njit, prange
from scipy.integrate import quad

def small_primes(limit):
    s = np.ones(limit + 1, dtype=np.bool_); s[:2] = False
    for i in range(2, int(limit ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)

@njit(cache=True)
def window(a, S, ps):
    # every relevant m lies within sqrt(m)+1 of n (all three quantities), so W suffices
    W = int(math.sqrt(a + S)) + 5
    lo = max(a - 2 * W, 2); hi = a + S + 2 * W; L = hi - lo
    lp = np.zeros(L, np.int64)
    for j in range(ps.shape[0]):
        p = ps[j]
        if p * p >= hi: break
        start = max(p * p, ((lo + p - 1) // p) * p)
        for x in range(start - lo, L, p):
            if lp[x] == 0: lp[x] = p
    A = np.zeros(S, np.int64); B = np.zeros(S, np.int64); C = np.zeros(S, np.int64)
    # A: M(n) = max{m composite: m - p(m) <= n-1}
    Bk = np.zeros(S, np.int64); run = 0
    for x in range(L):
        if lp[x] == 0: continue
        m = lo + x; k = m - lp[x] - (a - 1)
        if k < 0:
            if m > run: run = m
        elif k < S:
            if m > Bk[k]: Bk[k] = m
    for k in range(S):
        n = a + k
        if Bk[k] > run: run = Bk[k]
        A[k] = run - n if run > n else 0
    # B: suffix minimum of m - p(m) over composite m > n
    best = 1 << 62
    sm = np.zeros(L + 1, np.int64); sm[L] = best
    for x in range(L - 1, -1, -1):
        v = sm[x + 1]
        if lp[x] != 0:
            w = lo + x - lp[x]
            if w < v: v = w
        sm[x] = v
    for k in range(S):
        n = a + k
        B[k] = n - sm[n + 1 - lo]
    # C: prefix maximum of m + p(m) over composite m < n
    pm = 0
    for x in range(L):
        n = lo + x
        if n >= a and n < a + S:
            C[n - a] = pm - n
        if lp[x] != 0:
            w = n + lp[x]
            if w > pm: pm = w
    return A, B, C

@njit(parallel=True, cache=True)
def stats(starts, S, ps, us, X):
    K = starts.shape[0]; nu = us.shape[0]
    single = np.zeros((K, 3, nu)); pair = np.zeros((K, 3, nu)); triple = np.zeros((K, nu))
    c = X ** 0.25 * math.log(X)
    for i in prange(K):
        A, B, C = window(starts[i], S, ps)
        for k in range(S):
            r = math.sqrt(starts[i] + k)
            for h in range(nu):
                H = us[h] * c
                a = A[k] >= r - H; b = B[k] >= r - H; cc = C[k] >= r - H
                single[i, 0, h] += a; single[i, 1, h] += b; single[i, 2, h] += cc
                pair[i, 0, h] += a and b; pair[i, 1, h] += a and cc; pair[i, 2, h] += b and cc
                triple[i, h] += a and b and cc
    return single, pair, triple

def brute_check():
    # direct definitions on a small range
    N = 30000
    lpf = np.zeros(N + 400, np.int64)
    for i in range(2, N + 400):
        if lpf[i] == 0: lpf[i::i][lpf[i::i] == 0] = i
    comp = [m for m in range(4, N + 400) if lpf[m] != m]
    ps = small_primes(1000)
    a0 = 5000
    A, B, C = window(a0, 20000, ps)
    for n in range(a0, a0 + 20000, 7):
        aa = max([m - n for m in comp if n < m < n + lpf[m]] + [0])
        bb = n - min(m - lpf[m] for m in comp if m > n)
        cc = max(m + lpf[m] for m in comp if m < n) - n
        assert (A[n - a0], B[n - a0], C[n - a0]) == (aa, bb, cc), n
    print("window() agrees with the definitions on a sample of [5000, 25000)")

if __name__ == "__main__":
    brute_check()
    K = int(sys.argv[1]) if len(sys.argv) > 1 else 32
    S = 1 << (int(sys.argv[2]) if len(sys.argv) > 2 else 21)
    us = np.array([0.1, 0.2, 0.3, 0.4, 0.6, 0.8, 1.0])
    Fu = [1 - quad(lambda t: math.exp(-2 * u * u / math.sqrt(t)), 1, 2)[0] for u in us]
    # independent prediction for pairs: E over n of q(n)^2, q(n)=1-exp(-2u^2 sqrt(X/n))
    F2 = [quad(lambda t: (1 - math.exp(-2 * u * u / math.sqrt(t))) ** 2, 1, 2)[0] for u in us]
    for e in (28, 31, 34):
        X = 1 << e
        ps = small_primes(int(math.sqrt(2 * X + 2 * S)) + 100)
        starts = np.array([X + (i * X) // K for i in range(K)], np.int64)
        single, pair, triple = stats(starts, S, ps, us, float(X))
        N = K * S
        print(f"\nX=2^{e}: {N} values of n")
        print("   u    F(u)    A      B      C   | A&B  A&C  B&C  (/ indep. pred.)")
        for h, u in enumerate(us):
            s = single[:, :, h].sum(0) / N; p = pair[:, :, h].sum(0) / N
            print(f"  {u:.1f}  {Fu[h]:.4f}  {s[0]:.4f} {s[1]:.4f} {s[2]:.4f} | "
                  + " ".join(f"{p[j]/F2[h]:.3f}" for j in range(3)))
        sys.stdout.flush()
