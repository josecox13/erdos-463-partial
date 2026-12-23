"""Upper bound for the density of n with G(n) < T (Erdos 463), via the exact
CRT model and the second moment (Paley-Zygmund / Cauchy-Schwarz):
  events E_{p,u}: p prime in (T,P], T<=u<=p-1, n = -u mod p, n+u has no prime factor < p.
Each event gives a composite m=n+u with p(m)=p>u=m-n>=T (for n>=P^2).
All events depend only on n mod P#, and under uniform n mod P# they are computed exactly:
  P(E_{p,u}) = V(p)/p,  V(p)=prod_{l<p}(1-1/l)
  P(E_{p,u} & E_{p',u'}) (p<p') = W_p(u-u') * V(p')/(V(p)(1-1/p)) /(p p'),
  W_p(d) = [p does not divide d] prod_{l<p} (1 - nu_l(d)/l), nu=1 if l|d else 2.
density{n : G(n)<T} <= 1 - (EZ)^2 / E[Z^2].
Usage: python density.py T P"""
import sys
import numpy as np
from numba import njit

def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

@njit(cache=True)
def run(T, P, pr):
    off = P + 2
    L = 2 * off + 1
    prod = np.ones(L)          # prod_{l < current} (1 - nu_l(d)/l), index d+off
    V = 1.0
    EZ = 0.0
    cross = 0.0                # sum over p<p' of P(E&E') (counted once)
    # store, for each event prime p, the double-prefix array would be too big;
    # instead keep list of processed p with their R arrays? -> do two passes.
    # pass: for each p (ascending) build W_p, double prefix R_p; for each p'>p add term.
    # p' loop is O(1) each, so we need V(p') for all p': precompute.
    np_ = len(pr)
    Vs = np.empty(np_)
    v = 1.0
    for i in range(np_):
        Vs[i] = v
        v *= 1.0 - 1.0 / pr[i]
    S = np.empty(L); R = np.empty(L)
    for i in range(np_):
        l = pr[i]
        if l > T:
            p = l
            Vp = Vs[i]
            EZ += (p - T) * Vp / p
            # W_p(d)
            s = 0.0; r = 0.0
            for k in range(L):
                d = k - off
                w = prod[k] if d % p != 0 else 0.0
                s += w; S[k] = s
                r += s; R[k] = r
            # sum_{u=T}^{p-1} sum_{u'=T}^{p'-1} W(u-u') = Rr(p-1-T)-Rr(-1) - Rr(p-1-p') + Rr(T-1-p')
            for j in range(i + 1, np_):
                q = pr[j]
                tot = (R[p - 1 - T + off] - R[-1 + off]) - (R[p - 1 - q + off] - R[T - 1 - q + off])
                cross += tot * Vs[j] / (Vp * (1.0 - 1.0 / p)) / (p * q)
        # multiply in factor for prime l
        for k in range(L):
            d = k - off
            if d % l == 0:
                prod[k] *= 1.0 - 1.0 / l
            else:
                prod[k] *= 1.0 - 2.0 / l
    EZ2 = EZ + 2.0 * cross
    return EZ, EZ2

T = int(sys.argv[1]); P = int(sys.argv[2])
pr = primes_upto(P).astype(np.int64)
EZ, EZ2 = run(T, P, pr)
print(f"T={T} P={P}: EZ={EZ:.4f}  E[Z^2]={EZ2:.4f}  ratio={EZ2/EZ**2:.6f}  "
      f"density(G<T) <= {1-EZ**2/EZ2:.6f}   (Chebyshev: {EZ2/EZ**2-1:.6f})")
