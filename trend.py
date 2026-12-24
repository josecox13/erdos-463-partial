"""Trend in X of the marginal ratio P_A/F(u) and pair ratios, X = 2^16..2^34 (law.py stats).
Usage: python trend.py"""
import math, sys
import numpy as np
from scipy.integrate import quad
from law import small_primes, stats
us = np.array([0.1, 0.2, 0.4])
F = [1 - quad(lambda t: math.exp(-2*u*u/math.sqrt(t)), 1, 2)[0] for u in us]
F2 = [quad(lambda t: (1 - math.exp(-2*u*u/math.sqrt(t)))**2, 1, 2)[0] for u in us]
print(" e  logX  |  A/F(u) at u=.1 .2 .4  |  A&B/ind .1 .2 .4  |  B&C/ind .1 .2 .4")
for e in range(16, 35, 2):
    X = 1 << e
    S = min(1 << 17, X // 512); K = min(512, X // S)
    ps = small_primes(int(math.sqrt(2*X + 2*S)) + 100)
    starts = np.array([X + (i*X)//K for i in range(K)], np.int64)
    single, pair, triple = stats(starts, S, ps, us, float(X))
    # per-window means -> mean and standard error (windows are far apart, so nearly independent)
    sw = single / S; pw = pair / S
    def f(arr, ref):
        m = arr.mean(0) / ref; se = arr.std(0, ddof=1) / math.sqrt(K) / ref
        return " ".join(f"{m[h]:.3f}+-{se[h]:.3f}" for h in range(3))
    print(f"{e:2d} {math.log(X):5.1f} | A/F {f(sw[:,0,:], np.array(F))} | A&B {f(pw[:,0,:], np.array(F2))} | B&C {f(pw[:,2,:], np.array(F2))}")
    sys.stdout.flush()
