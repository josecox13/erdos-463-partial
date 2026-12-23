# Erdős problem 463: computations and almost-everywhere results

José Bernabeu Navarrete · Partial result · AI roles at the end

## Problem

[Erdős problem 463](https://www.erdosproblems.com/463) asks a question about
p(m), the least prime factor of m. Is there a function f(n) → ∞ such that,
for all large n, some composite m satisfies

    n + f(n) < m < n + p(m) ?

In [Er92e] Erdős also asks about F(n) = min_{m>n composite} (m − p(m)). He
asks whether n − F(n) ~ c√n for some c > 0. The sequence n − F(n) is OEIS
A401176.

Write

    G(n) = max{ m − n : m composite, n < m < n + p(m) }   (0 if there is none),
    D(n) = n − F(n).

The main question asks whether G(n) → ∞. Problem 463 is the forward mirror
of problem 385 (see 385/430 in
[erdos-430-partial](https://github.com/josecox13/erdos-430-partial)). Here
m lies above n; in 385 it lies below.

## Prior work and what is new here

*Added 23 December 2026 after the
[review of submission nee63j](https://erdosproblemaday.com/submission/nee63j).*
The almost-all results below are **not new**:

- Meng Tong, *Erdős problems #385 and #463 for almost all integers*,
  [hexagon:2611.01517v2](https://hexagonmath.org/2611.01517v2), 1 December
  2026. For almost all n, G(n) ≥ (1−o(1))√n and D(n) = (1+o(1))√n.
  This is much stronger than Theorems 2 and 3. It also implies that every
  density bounded in the table of certified densities is in fact 0.
- Yi Yu, *Erdős Problem #463: near-extremal counts near √n, positive
  proportion at scale X^{1/4} log X, and a quadratic prime-pair criterion*,
  [doi:10.5281/zenodo.25065057](https://doi.org/10.5281/zenodo.25065057),
  10 December 2026. It studies how often the deficit from √n is small.

According to the review, the bound G(n) < √n and the example
n = p² − p + 1 (Proposition 1) also appeared in an earlier report of July
2026. What remains here is the exact computation to 2^34 and elementary,
self-contained proofs of weaker density statements. We have not refereed
the preprints above.

## Witness lemma

Let m be composite with n < m < n + p(m), and put p = p(m). Then m = pQ
with Q ≥ p and every prime factor of Q at least p. Also m is the unique
multiple of p in (n, n+p), so p ∤ n and m = p(⌊n/p⌋+1). Conversely, every
prime p ∤ n whose Q = ⌊n/p⌋+1 satisfies Q ≥ p and has no prime factor below
p gives such an m, with

    m − n = p − (n mod p),        p(m) − (m − n) = n mod p.

So G(n) is the maximum of p − (n mod p) over these witnesses p, and D(n) is
the maximum of n mod p over them when that maximum is positive (D(n) ≥ 0
always).

**Proposition 1 (trivial bounds).** For every n ≥ 2,

    D(n) < √n,   G(n) < √n,   lim sup D(n)/√n = lim sup G(n)/√n = 1.

*Proof.* A witness has p² ≤ pQ = m < n + p, so p < √n + 1. Hence
G(n) ≤ p − 1 < √n and D(n) ≤ p − 1 < √n. For the lim sup values:
n = p² − 1 has the witness m = p², which gives D(n) ≥ p − 1; and
n = p² − p + 1 also has the witness m = p², which gives G(n) ≥ p − 1. □

Consequently, if n − F(n) ~ c√n as Erdős asks, then necessarily c = 1. Also
G(n) = 0 forces n+1 to be prime, since otherwise m = n+1 works.

## Computation

- `compute.py N`: a plain sieve. It computes G and D for every n ≤ N and
  checks Proposition 1 on every n. It checks G against a brute-force
  evaluation of the definition (sympy factorisation) for n ≤ 30000. D
  agrees with the OEIS b-file of A401176 at all 9999 values n = 2..10000.
- `search.py N`: a segmented exact computation of G(n) for all n < N (16
  threads, numba). It agrees with `compute.py` on overlapping ranges.

Results (`results_2e34.txt`):

- For 19380 < n < 2^34 ≈ 1.72·10^10, G(n) ≥ 1. The only n ≥ 4 with
  G(n) = 0 are 88 values: 4, 6, 10, …, 13098, 19378, 19380, with n+1 prime
  in each case.
- For every n in [2^24, 2^34), G(n) ≥ 0.4851√n. The record lows of
  G(n)/√n on dyadic ranges increase: 0.485, 0.490, 0.565, 0.620, 0.643,
  0.675, 0.705, 0.761, 0.777, 0.788 for [2^24,2^25), …, [2^33,2^34).
  On [2^33, 2^34) the minimum of G(n) is 74387, at n = 8798602272.
- Up to 10^8 (`compute.py`), the median of G(n)/√n (and of D(n)/√n) is
  0.74 near 10^6 and 0.89 near 10^8.

So the main question holds with f(n) = 0.48√n on the whole computed range
above 2^24. Runtime: 497 s on 16 threads.

## The main question holds for almost all n

Fix y and let M = ∏_{ℓ≤2y} ℓ. For a prime p ∈ (y, 2y] and an integer
u ∈ I_p = [⌈p/2⌉, p−1], let E_{p,u} be the event

    n ≡ −u (mod p),   and n + u has no prime factor ℓ < p.

If n ≥ 4y² and E_{p,u} holds, then m = n+u is a witness: p | m, m/p has no
prime factor below p, and m/p ≥ p. Its gap is m − n = u ≥ p/2 > y/2.
Every event depends only on n mod M. Let n be uniform mod M and let Z be
the number of events that occur. Then, exactly by CRT, with
V(p) = ∏_{ℓ<p}(1 − 1/ℓ):

- P(E_{p,u}) = V(p)/p.
- E_{p,u} and E_{p,u'} with u ≠ u' are disjoint.
- For p < p' and d = u − u':

      P(E_{p,u} ∩ E_{p',u'}) = (V(p)V(p')/(pp')) · 𝔖_p(d) · [p∤d] / (1 − 1/p),

      𝔖_p(d) = ∏_{ℓ<p, ℓ|d} ℓ/(ℓ−1) · ∏_{ℓ<p, ℓ∤d} (1 − 1/(ℓ−1)²).

  Modulo ℓ < p, two classes are excluded (one if ℓ | d). Modulo p, the
  class −u is imposed and −u' must be avoided. Modulo primes in (p, p'),
  one class is excluded, and modulo p' one class is imposed.

**Lemma (Gallagher-type average).** For p < p' in (y, 2y],

    Σ_{u∈I_p, u'∈I_{p'}} 𝔖_p(u − u') = |I_p||I_{p'}| + O(y log y).

*Proof.* Each local factor equals 1 + c_ℓ(d)/(ℓ−1)², where c_ℓ is
Ramanujan's sum. Hence 𝔖_p(d) = Σ_{q | P(p)} μ²(q) c_q(d)/φ(q)², a finite
sum over squarefree q with prime factors below p. Using
c_q(d) = Σ_{e|(q,d)} μ(q/e) e,

    Σ_{u,u'} c_q(u−u') = Σ_{e|q} μ(q/e) e · N_e,
    N_e = #{(u,u') ∈ I_p × I_{p'} : u ≡ u' (mod e)}.

For each u, the number of u' ∈ I_{p'} with u' ≡ u (mod e) is within 1 of
|I_{p'}|/e. Hence |N_e − |I_p||I_{p'}|/e| ≤ |I_p| ≤ y. For q > 1 the main
terms cancel, because Σ_{e|q} μ(q/e) = 0, so
|Σ_{u,u'} c_q(u−u')| ≤ y σ(q). The q = 1 term gives exactly
|I_p||I_{p'}|. Finally

    Σ_{q>1} μ²(q) σ(q)/φ(q)² ≤ ∏_{ℓ<2y} (1 + (ℓ+1)/(ℓ−1)²) ≪ log y. □

**Theorem 2.** For y ≥ 3, the proportion of residues n mod M with Z(n) = 0
is ≪ (log y)²/y. Consequently

    #{ n ≤ x : G(n) < (log x)/6 } ≪ x (log log x)² / log x,

and in particular G(n) → ∞ on a set of density 1. The same holds for D(n).

*Proof.* We have
EZ = Σ_p |I_p| V(p)/p ≥ (1/3) Σ_{y<p≤2y} V(p) ≫ y/log² y, by Mertens and
Chebyshev. Since |I_p||I_{p'}| ≥ y²/9, the lemma gives an average of 𝔖_p
over the pairs of 1 + O(log y/y). Dropping [p∤d] ≤ 1 and using
1/(1−1/p) ≤ 1 + 2/y,

    E[Z²] ≤ EZ + (1 + O(log y / y)) (EZ)².

By Chebyshev, P(Z = 0) ≤ E[Z²]/(EZ)² − 1 ≪ 1/EZ + log y/y ≪ log² y/y.

The set of n with Z(n) = 0 is periodic mod M. So the number of n ≤ x with
G(n) < y/2 is at most 4y² + x·P(Z=0) + M. Take y = (log x)/3. Then
M = e^{θ(2y)} ≤ x^{0.68} by Rosser–Schoenfeld (θ(t) < 1.01624t), which
gives the bound.

For D(n), use u ∈ [1, p/2] instead. Then D(n) ≥ n mod p = p − u ≥ p/2, and
the proof is identical. □

**Certified densities (`density.py`).** The moments above are exact finite
sums, and the program evaluates them in double precision with only positive
terms. We use a general threshold T and primes p ∈ (T, P] with
u ∈ [T, p−1]. The Cauchy–Schwarz inequality P(Z>0) ≥ (EZ)²/E[Z²] then
gives an upper bound for the (periodic, hence natural) density of n with
G(n) < T:

| T | P | EZ | upper density of {n : G(n) < T} |
|---|---|---|---|
| 2 | 50 | 2.27 | ≤ 0.2331 |
| 10 | 400 | 7.30 | ≤ 0.0910 |
| 100 | 3000 | 27.66 | ≤ 0.0283 |
| 1000 | 100000 | 477.3 | ≤ 0.00178 |
| 10000 | 100000 | 317.3 | ≤ 0.00282 |

A Monte Carlo simulation of the same model (`mc_check.py 10 100 200000`)
reproduces EZ and E[Z²] (2.098 vs 2.100 and 5.985 vs 5.993). The true
P(Z=0) there is about 0.089, against the bound 0.264.

**Theorem 3 (margins n^{1/ψ}, proof sketch).** For every ψ(n) → ∞,
G(n) ≥ n^{1/ψ(n)} and D(n) ≥ n^{1/ψ(n)} for almost all n.

*Sketch.* Take y = x^{1/(10s)} and the same events, but sieve the n ≤ x
directly instead of working mod M. This is the argument of Theorem C in the
430/385 repository. The one- and two-dimensional fundamental lemma
(Friedlander–Iwaniec, *Opera de Cribro*, Cor. 6.10) gives both moments
with relative error O(e^{−cs}), and the lemma above handles the singular
series. The result is #{n ≤ x : G(n) < x^{1/(10s)}/2} ≪ (e^{−cs} + o(1))x. □

## The deficit at its natural scale: a limit law (numerical, conjectural)

*Added 23 December 2026.* Write V(n) = √2·(√n − G(n)) / (n^{1/4} log n).
The Poisson model (Tong, hexagon:2611.01517v2, §8; Malek, hexagon:2612.00213, §6)
counts witnesses m = pq with p near √n. It predicts

    P(V(n) > v) → e^{−v²}   (n uniform in [X, 2X], X → ∞),

or equivalently, with H = u·X^{1/4} log X,

    #{n ∈ [X,2X] : G(n) ≥ √n − H} / X → F(u) = 1 − ∫_1^2 exp(−2u²/√t) dt.

As u → 0, F(u) ~ 4(√2−1)u². This is exactly the asymptotic that Yi Yu proves
(zenodo 25065057, Thm 1.1) for H = o(X^{1/4} log X). Yu also proves a
positive proportion at every fixed u (Thm 1.2), but not the limit law itself.
In Yu's words, the collision term is of order X at this scale.

`yu_check.py` computes G(n) exactly on 16 windows of 2^22 consecutive n spread
over [X, 2X] (2^26 values of n per scale, about 1 minute in total). The proportion
with deficit ≤ u·X^{1/4} log X is:

| u | F(u) | X=2^26 | X=2^29 | X=2^32 | X=2^34 |
|---|---|---|---|---|---|
| 0.05 | 0.0041 | 0.0042 | 0.0042 | 0.0040 | 0.0041 |
| 0.1 | 0.0164 | 0.0161 | 0.0163 | 0.0159 | 0.0163 |
| 0.2 | 0.0641 | 0.0622 | 0.0626 | 0.0630 | 0.0631 |
| 0.4 | 0.2326 | 0.2280 | 0.2287 | 0.2306 | 0.2284 |
| 0.8 | 0.6518 | 0.6513 | 0.6511 | 0.6521 | 0.6478 |

The proportions do not depend on the scale, and they agree with F(u) to
within 3% (relative). Yu's first-moment formula 4(√2−1)u² is accurate only for
small u: the ratio of the data to it is 0.98 at u=0.1 and 0.61 at u=0.8. This
is the difference between counting witnesses and counting n.

**Conjecture.** V(n) has the Rayleigh limit law above. The scaling (deficit
≍ n^{1/4} log n) is what Yu proves. The conjecture is the shape e^{−v²}.

To prove it with the method of moments, one needs asymptotics, not only
upper bounds, for the k-th factorial moments of the number of witnesses. At
this scale the main contribution comes from witnesses with different centres
s = (p+q)/2. These are averaged correlations of four primes
s−t, s+t, s+l−t′, s+l+t′. The equal-centre terms are smaller by a factor
log X (Yu, (9)).

The minima behave in the same way. The heuristic min G/√n ≈ 1 − C(log X)^{3/2}/X^{1/4}
with C = 1/2 (Malek's equation (1), stated for problem 385) gives, from our
dyadic records on [2^24, 2^34), empirical constants Ĉ = 0.51, 0.59, 0.57, 0.51,
0.54, 0.55, 0.57, 0.52, 0.55, 0.62. Malek reports 0.51–0.58 for F(n) − n.

## Heuristic and context

Witnesses near √n need Q = ⌊n/p⌋+1 to be prime. Counting pairs of primes
p, q ∈ [(1−ε)√n, √n] with pq ∈ (n, n + ε√n) gives an expected number
≍ ε²√n/log² n → ∞. So one expects D(n) ~ √n and G(n) ~ √n: Erdős's
question with c = 1. The medians of G(n)/√n and D(n)/√n increase slowly
(0.74 at 10⁶, 0.89 at 10⁸), consistent with this.

Proving G(n) ≥ 1 for all large n is the analogue of problem 430/385, where
Tao (blog, 19 Aug 2024) explains the parity obstruction. These results do
not resolve the main question, and the density results are superseded by
Tong's preprint (see "Prior work"). They give:

- explicit computations;
- a sharp trivial bound that forces c = 1;
- a density-one theorem with an explicit log margin and a full proof;
- certified density bounds;
- a sketched n^{1/ψ} margin.

## AI use

Claude (Claude Code, Opus) found the arguments, wrote all scripts and ran
them. No independent human verification.
