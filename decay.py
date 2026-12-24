"""Decay of the pair correlations with X at fixed u (H = u X^{1/4} log X).
Theorem 2 predicts  sum Z_B Z_C / independent = c_inf(u) + kappa(u) * sqrt(X) L / H^2 + ...,
and sqrt(X) L / H^2 = 1/(2 u^2 log X).  The conjecture (independence) says c_inf = 1.
Uses zcounts from moments.py on K windows of length S; errors from G groups of windows.
Usage: python decay.py [emin] [emax]"""
import math, sys, time
import numpy as np
from moments import run
from law import small_primes

S, G = 1 << 18, 16
KU = {0.1: 8192, 0.2: 2048, 0.3: 1024}
emin = int(sys.argv[1]) if len(sys.argv) > 1 else 24
emax = int(sys.argv[2]) if len(sys.argv) > 2 else 38
print("  X    u   | Zbar_B  | AB/ind        AC/ind        BC/ind        | 1/(2u^2 logX) | sec")
for e in range(emin, emax + 1, 2):
    X = 1 << e; t0 = time.time()
    ps = small_primes(int(math.sqrt(2 * X + 2 * S)) + 100)
    for u in (0.1, 0.2, 0.3):
        K = min(KU[u], X // S)   # windows must not overlap
        starts = np.array([X + (i * X) // K for i in range(K)], np.int64)
        H = u * X ** 0.25 * math.log(X)
        res = run(starts, S, ps, H)                 # K x 6
        grp = res.reshape(G, K // G, 6).sum(1); Ng = (K // G) * S
        def ratio(r, a, b, c, N): return r[..., c] * N / (r[..., a] * r[..., b])
        tot = res.sum(0); N = K * S
        line = []
        for a, b, c in ((0, 1, 3), (0, 2, 4), (1, 2, 5)):
            rg = ratio(grp, a, b, c, Ng)
            line.append(f"{ratio(tot, a, b, c, N):6.3f}±{rg.std(ddof=1)/math.sqrt(G):.3f}")
        print(f"2^{e} {u:.1f} | {tot[1]/N:.4f}  | " + "  ".join(line) +
              f"  |    {1/(2*u*u*math.log(X)):.3f}     | {time.time()-t0:.0f}")
        sys.stdout.flush()
