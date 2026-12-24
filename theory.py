"""Heuristic derivation of the same-centre B-C term.
In a model where s-t, s+t, s-t', s+t' (t' = t+v) are prime with probability prod_l (local factor)/log^4,
  sum_n same(n) ~ I4 * S(H),     S(H) = sum_{t>=0, v>=1} Sg4(t,v) N(t,v),
  sum_n e_B(n)  ~ I2 * SB(H),    SB(H) = sum_{t>=0} Sg2(t) (H - t),
with N(t,v) = #{k,k' >= 1 : k + k' = v(2t+v), k <= H - t, k' <= H - t - v} and I_j = sum_{s in [Y, sqrt2 Y]} log(s)^-j.
Compares the predicted same/indep ratio with model.py, and the constants of the asymptotic
  S(H) = (Sg4bar/4) H^2 (log H - kappa) + o(H^2).
Usage: python theory.py"""
import math, sys
import numpy as np
from numba import njit

def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

def local4_mean(l):
    # mean over (t, v) mod l of (#s mod l avoiding +-t, +-(t+v)) / l * (l/(l-1))^4
    tot = 0
    for t in range(l):
        for v in range(l):
            bad = {t % l, (-t) % l, (t + v) % l, (-t - v) % l}
            tot += l - len(bad)
    return tot / l ** 3 * (l / (l - 1)) ** 4

@njit(cache=True)
def sg(vals, k, ls):
    # local factor of the tuple vals[0..k) (distinct integers), product over l in ls
    f = 1.0
    for l in ls:
        bad = 0
        res = np.empty(k, np.int64)
        for i in range(k):
            r = vals[i] % l
            new = True
            for j in range(bad):
                if res[j] == r: new = False
            if new:
                res[bad] = r; bad += 1
        f *= (l - bad) / l * (l / (l - 1.0)) ** k
    return f

@njit(cache=True)
def S4(H, ls):
    tot = 0.0; vals = np.empty(4, np.int64)
    Hi = int(H)
    for v in range(1, int(math.sqrt(4 * H)) + 2):
        for t in range(0, Hi + 1):
            M = v * (2 * t + v)
            lo = max(1, M - (Hi - t - v)); hi = min(M - 1, Hi - t)
            if hi < lo:
                if M > 2 * H: break
                continue
            if t == 0:
                vals[0] = 0; vals[1] = -v; vals[2] = v; k = 3
            else:
                vals[0] = -t - v; vals[1] = -t; vals[2] = t; vals[3] = t + v; k = 4
            tot += sg(vals, k, ls) * (hi - lo + 1)
    return tot

@njit(cache=True)
def S2(H, ls):
    tot = 0.0; vals = np.empty(2, np.int64)
    for t in range(1, int(H)):
        vals[0] = -t; vals[1] = t
        tot += sg(vals, 2, ls) * (int(H) - t)
    return tot

if __name__ == "__main__":
    P = primes_upto(2000)
    g4 = 1.0
    for l in P[1:]:
        g4 *= local4_mean(int(l))
        if l in (13, 97, 1999): print(f"Sg4bar (odd l <= {l}) = 4 * {g4:.5f} = {4*g4:.4f}")
    print("Sg2bar = 2 exactly (each odd l contributes 1)")
    print()
    print("  X    u  | theory same/ind (l<=13) | model.py (l<=13) | theory (l<=97)")
    model = {(24, .1): 1.761, (30, .1): 1.842, (38, .1): 1.760, (46, .1): 1.592, (50, .1): 1.495, (58, .1): 1.338,
             (24, .3): 0.280, (30, .3): 0.273, (38, .3): 0.243, (46, .3): 0.212, (50, .3): 0.198, (58, .3): 0.177}
    l13 = np.array([2, 3, 5, 7, 11, 13], np.int64); l97 = primes_upto(97).astype(np.int64)
    for (e, u), mv in model.items():
        X = 2.0 ** e; Y = math.sqrt(X); H = u * X ** 0.25 * math.log(X)
        ss = np.arange(math.ceil(Y), math.floor(math.sqrt(2) * Y), max(1, int(Y // 200000)))
        step = max(1, int(Y // 200000))
        I2 = (np.log(ss) ** -2.0).sum() * step; I4 = (np.log(ss) ** -4.0).sum() * step
        out = []
        for ls in (l13, l97):
            out.append(I4 * S4(H, ls) * X / (I2 * S2(H, ls)) ** 2)
        print(f"2^{e} {u:.1f} |        {out[0]:.3f}            |      {mv:.3f}       |   {out[1]:.3f}")
        sys.stdout.flush()
