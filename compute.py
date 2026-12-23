"""Erdos 463: for each n, G(n) = max{m-n : m composite, n < m < n+p(m)} (0 if none),
D(n) = n - F(n), F(n) = min_{m>n composite} (m - p(m)).
Usage: python compute.py N"""
import sys, time
import numpy as np
from numba import njit

@njit(cache=True)
def lpf_sieve(N):
    lp = np.zeros(N + 1, np.int32)
    for i in range(2, N + 1):
        if lp[i] == 0:
            lp[i] = i
            if i * i <= N:
                for j in range(i * i, N + 1, i):
                    if lp[j] == 0:
                        lp[j] = i
    return lp

@njit(cache=True)
def analyse(lp, N, nmax, out_G, out_D):
    # M(n) = max{m composite : m - p(m) < n}; G(n) = M(n) - n if M(n) > n
    A = np.zeros(N + 1, np.int32)
    for m in range(4, N + 1):
        if lp[m] != m:
            L = m - lp[m]
            if m > A[L]:
                A[L] = m
    run = 0
    for n in range(1, nmax + 1):
        if A[n - 1] > run:
            run = A[n - 1]
        out_G[n] = run - n if run > n else 0
    # D(n) = n - min_{m>n composite} L(m): suffix min
    suf = np.int64(1) << 40
    for m in range(N, 0, -1):
        if m <= nmax:
            out_D[m] = m - suf
        if lp[m] != m and m >= 4:
            L = m - lp[m]
            if L < suf:
                suf = L

N_ = int(float(sys.argv[1]))
t = time.time()
nmax = N_
N = N_ + int(N_ ** 0.5) + 10
lp = lpf_sieve(N)
G = np.zeros(nmax + 1, np.int32); D = np.zeros(nmax + 1, np.int32)
analyse(lp, N, nmax, G, D)
print("time", round(time.time() - t, 1))
zero = np.nonzero(G[2:] == 0)[0] + 2
print("n with no m at all (G=0): count", len(zero), "largest", zero[-1]); print(" ".join(map(str, zero)))
# record lows of G: smallest G on dyadic ranges
k = 4
while k <= nmax:
    lo, hi = k, min(2 * k, nmax + 1)
    seg = G[lo:hi]; i = int(np.argmin(seg))
    d = D[lo:hi] / np.sqrt(np.arange(lo, hi))
    j = int(np.argmin(d))
    g = seg / np.sqrt(np.arange(lo, hi)); gi = int(np.argmin(g))
    assert (D[lo:hi] < np.sqrt(np.arange(lo, hi))).all() and (seg < np.sqrt(np.arange(lo, hi))).all()
    print(f"[{lo},{hi}): min G={seg[i]} at n={lo+i}; min G/sqrt n={g[gi]:.4f} at {lo+gi}; median G/sqrt n={np.median(g):.3f};  min D/sqrt n={d[j]:.4f} at {lo+j}; median D/sqrt n={np.median(d):.3f}")
    k *= 2

# brute-force check of G from the definition, small n
from sympy import factorint
def G_brute(n):
    best = 0
    for m in range(n + 1, n + int(n ** 0.5) + 3):
        f = factorint(m)
        if sum(f.values()) >= 2 and m - n < min(f):
            best = m - n
    return best
B = min(nmax, 30000)
assert all(G_brute(n) == G[n] for n in range(2, B + 1))
print("brute-force check of G for n <=", B, "ok")
