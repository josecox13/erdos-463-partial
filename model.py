"""Expected correlations in Granville's random model of the primes: each integer x is 'prime'
independently with probability w(x) = (1/log x) * prod_{l <= 13} 1[l does not divide x] * l/(l-1).
Witnesses are m = (s-t)(s+t) with s-t, s+t 'prime' (t = 0: a prime square). For the same n a
B-witness and a C-witness never share a prime (m - m' <= H < sqrt m), and an A- and a B/C-witness
likewise, so E[Z_T Z_T'](n) = e_T(n) e_T'(n) exactly, e_T(n) = sum of weights over the witness set.
Reports the model's analogues of decay.py / split.py at any X, from random samples of n.
Usage: python model.py [emin] [emax] [samples]"""
import math, sys, time
import numpy as np
from numba import njit, prange

SMALL = np.array([2, 3, 5, 7, 11, 13], np.int64)

@njit(cache=True)
def w(x):
    if x < 2: return 0.0
    f = 1.0 / math.log(x)
    for l in SMALL:
        if x % l == 0: return 0.0
        f *= l / (l - 1.0)
    return f

@njit(cache=True)
def isqrt(x):
    r = int(math.sqrt(x))
    while r * r > x: r -= 1
    while (r + 1) * (r + 1) <= x: r += 1
    return r

@njit(cache=True)
def tvals(s, n, alpha, beta):
    # t >= 0 with n + alpha <= s^2 - t^2 <= n + beta
    hi = s * s - n - alpha; lo = s * s - n - beta
    if hi < 0: return 1, 0
    tmax = isqrt(hi)
    tmin = 0 if lo <= 0 else isqrt(lo - 1) + 1
    return tmin, tmax

@njit(cache=True)
def one(n, H):
    r = math.sqrt(n); R = 3 + 3 * H * H / r
    s0 = int(r) - 2; s1 = int(r + R) + 2
    eA = 0.0; eB = 0.0; eC = 0.0; same = 0.0
    for s in range(s0, s1 + 1):
        bs = 0.0; cs = 0.0
        # m > n with j = m - n < p <= s : m in (n, n + s)
        tmin, tmax = tvals(s, n, 1, s)
        for t in range(tmin, tmax + 1):
            p = s - t; q = s + t; m = p * q; j = m - n
            if j <= 0 or j >= p: continue
            wt = w(p) if t == 0 else w(p) * w(q)
            if wt == 0.0: continue
            if j >= r - H: eA += wt
            if p - j >= r - H: bs += wt
        # m < n with m + p - n >= r - H : m in [n - H - (s - r) - 2, n)
        tmin, tmax = tvals(s, n, -int(H + R) - 4, -1)
        for t in range(tmin, tmax + 1):
            p = s - t; q = s + t; m = p * q
            if m >= n or p < 2: continue
            if m + p - n >= r - H:
                wt = w(p) if t == 0 else w(p) * w(q)
                cs += wt
        eB += bs; eC += cs; same += bs * cs
    return eA, eB, eC, same

@njit(parallel=True, cache=True)
def run(ns, H):
    out = np.zeros((ns.shape[0], 7))
    for i in prange(ns.shape[0]):
        a, b, c, sm = one(ns[i], H)
        out[i, 0] = a; out[i, 1] = b; out[i, 2] = c
        out[i, 3] = a * b; out[i, 4] = a * c; out[i, 5] = b * c; out[i, 6] = sm
    return out

if __name__ == "__main__":
    emin = int(sys.argv[1]) if len(sys.argv) > 1 else 24
    emax = int(sys.argv[2]) if len(sys.argv) > 2 else 60
    NS = int(float(sys.argv[3])) if len(sys.argv) > 3 else 10 ** 6
    rng = np.random.default_rng(1)
    print("  X    u   | eB      | AB/ind  AC/ind  BC/ind  same/ind diff/ind | same*logX | sec")
    for e in range(emin, emax + 1, 2):
        X = 1 << e
        ns = (X + rng.integers(0, X, NS)).astype(np.int64)
        for u in (0.1, 0.2, 0.3):
            t0 = time.time(); H = u * X ** 0.25 * math.log(X)
            o = run(ns, H).mean(0)
            ab = o[3] / (o[0] * o[1]); ac = o[4] / (o[0] * o[2]); bc = o[5] / (o[1] * o[2])
            sm = o[6] / (o[1] * o[2])
            print(f"2^{e} {u:.1f} | {o[1]:.4f}  | {ab:6.3f}  {ac:6.3f}  {bc:6.3f}  {sm:6.3f}   {bc-sm:6.3f}  |  {sm*math.log(X):6.2f}   | {time.time()-t0:.0f}")
            sys.stdout.flush()
