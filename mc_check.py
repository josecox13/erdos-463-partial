"""Monte Carlo check of density.py's exact moments (random n, huge, uniform mod P#)."""
import sys, random
from sympy import primerange, primorial
T, P, K = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
pr = list(primerange(2, P + 1)); M = primorial(len(pr))
s1 = s2 = zero = 0
random.seed(1)
for _ in range(K):
    n = random.randrange(M) + M
    Z = 0
    for p in pr:
        if p <= T: continue
        u = (-n) % p
        if T <= u <= p - 1 and all((n + u) % l for l in pr if l < p):
            Z += 1
    s1 += Z; s2 += Z * Z; zero += (Z == 0)
print(f"MC: EZ~{s1/K:.4f} EZ2~{s2/K:.4f} P(Z=0)~{zero/K:.4f}")
