"""Different-centre deficit from the Fourier transform of the witness profile.
For fixed n the B- and C-weights at centre s depend on y = (s^2 - n)/H^2 through the profile
phi(y) = (1 - sqrt y)/(2 sqrt y) on (0,1); consecutive centres are spaced delta = 2 sqrt(n)/H^2 in y.
Poisson summation gives, to leading order,
  same/ind       = 4 delta * int |phihat|^2            (all frequencies; log-divergent, cut at |xi| ~ H)
  1 - diff/ind   = 4 delta * int_{|xi|<1/(2 delta)} |phihat|^2
  total/ind - 1  = 4 delta * int_{|xi|>1/(2 delta)} |phihat|^2,
with phihat(xi) = int_0^1 (1 - x) exp(-2 pi i xi x^2) dx.
Compares 1 - diff/ind with the pure Cramer model (no local factors).
Usage: python fourier.py"""
import math
import numpy as np

x = np.linspace(0, 1, 20001); wx = np.full(x.size, 1.0); wx[0] = wx[-1] = 0.5; wx /= (x.size - 1)
def phihat2(xi):
    v = ((1 - x)[None, :] * np.exp(-2j * np.pi * xi[:, None] * x[None, :] ** 2)) @ wx
    return np.abs(v) ** 2

xi = np.linspace(0, 200, 200001); g = np.concatenate([phihat2(xi[i:i + 2000]) for i in range(0, xi.size, 2000)])
cum = np.concatenate([[0], np.cumsum((g[1:] + g[:-1]) / 2 * np.diff(xi))]) * 2   # int_{-Xi}^{Xi}
def E(Xi):
    # beyond the grid use the tail |phihat|^2 ~ 1/(8 xi) (both signs of xi)
    return np.interp(Xi, xi, cum) if Xi <= xi[-1] else cum[-1] + 0.25 * math.log(Xi / xi[-1])
print(f"check: phihat(0) = 1/2 -> |phihat(0)|^2 = {g[0]:.4f};  8 xi |phihat|^2 at xi=200: {8*200*g[-1]:.3f} (-> 1)")
C = lambda d: 4 * E(1 / (2 * d)) - math.log(1 / d)
print(f"4E(1/(2delta)) - log(1/delta) = {C(1e-2):.3f}, {C(1e-3):.3f}, {C(1e-5):.3f} at delta = 1e-2, 1e-3, 1e-5")
print()
cramer = {(30, .1): .763, (38, .1): .596, (46, .1): .475, (30, .3): .188, (38, .3): .128, (46, .3): .093}
granv = {(30, .3): .201, (38, .3): .140, (46, .3): .102, (58, .3): .069, (30, .1): .781, (38, .1): .623, (46, .1): .506, (58, .1): .381}
print("  X    u  | delta  | predicted 1-diff/ind | Cramer model | Granville l<=13")
for (e, u) in sorted(set(cramer) | set(granv)):
    X = 2.0 ** e; H = u * X ** 0.25 * math.log(X)
    ns = np.linspace(X, 2 * X, 2001); dl = 2 * np.sqrt(ns) / H ** 2
    pred = np.mean([4 * d * E(1 / (2 * d)) for d in dl])
    print(f"2^{e} {u:.1f} | {2*math.sqrt(1.5*X)/H**2:.4f} |       {pred:.3f}          |    {cramer.get((e,u), float('nan')):.3f}     |    {granv.get((e,u), float('nan')):.3f}")

# A-witnesses live below the pronic numbers s^2 - s: their lattice in y is shifted by delta/2
# against the B/C lattice, so  AB/ind = 1 + 8 sum_{k>=1} (-1)^k |phihat(k/delta)|^2.
def ab_ratio(d):
    K = int(xi[-1] * d)                      # terms inside the grid
    ks = np.arange(1, K + 1)
    s = np.sum((-1.0) ** ks * np.interp(ks / d, xi, g))
    # tail: |phihat|^2 ~ 1/(8 xi) = d/(8k); alternating tail sum_{k>K} (-1)^k/k ~ (-1)^(K+1)/(2K)
    s += d / 8 * ((-1) ** (K + 1)) / (2 * (K + 0.5))
    return 1 + 8 * s
print()
cramer_ab = {(30, .1): .694, (38, .1): .810, (46, .1): .875, (30, .3): .972, (38, .3): .988, (46, .3): .995}
granv_ab = {(30, .1): .725, (38, .1): .834, (46, .1): .887, (58, .1): .929, (30, .3): .974, (38, .3): .990, (46, .3): .996, (58, .3): 1.001}
data_ab = {(30, .1): .734, (38, .1): .835, (30, .3): .977, (38, .3): .962}
print("  X    u  | predicted AB/ind | Cramer | Granville l<=13 | primes")
for (e, u) in sorted(set(cramer_ab) | set(granv_ab)):
    X = 2.0 ** e; H = u * X ** 0.25 * math.log(X)
    ns = np.linspace(X, 2 * X, 401); dl = 2 * np.sqrt(ns) / H ** 2
    pred = np.mean([ab_ratio(d) for d in dl])
    f = lambda dct: f"{dct[(e,u)]:.3f}" if (e, u) in dct else "  -  "
    print(f"2^{e} {u:.1f} |      {pred:.3f}       | {f(cramer_ab)}  |     {f(granv_ab)}       | {f(data_ab)}")
