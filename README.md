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

## Near-extremal values at the natural scale: correlations and a limit law

*Added December 2026.* This section works at the scale where Tong and Yu stop.
Write r = √n and, as in Yi Yu's preprint ([zenodo 25065057](https://doi.org/10.5281/zenodo.25065057)),

    A(n) = G(n),   B(n) = D(n) = n − F*(n),   C(n) = F(n) − n   (F as in problem 385),

and d_T(n) = r − T(n) for the deficit, T ∈ {A,B,C}. Let Z_T(n) be the number of
composite m that give d_T(n) ≤ H. Fix X, put Y = √X, L = log Y, n ∈ [X,2X], and
let E_T(X,H) = {n : d_T(n) ≤ H}. The natural scale is H = u·X^{1/4} log X: there
Yu proves |E_A|,|E_B| ≫ X (his Theorem 1(2)), and his first moment shows that each
proportion is O(u²).

**Lemma 0 (geometry of witnesses).** Let H ≤ C₀X^{1/4} log X, X large, and
R = 1 + H²/Y. Every witness m for T ∈ {A,B,C} at n ∈ [X,2X] has the form
m = pq = s² − t², where p ≤ q are primes, s = (p+q)/2, t = (q−p)/2 and p(m) = p.
For some integer k ≥ 1 with t + k ≤ H + (s − r),

    A:  n = s² − s − t² + t + k,     B:  n = s² − t² − k,     C:  n = s² − t² + k.

Moreover |s − r| ≤ 1 + 3H²/Y. In particular, for H ≥ 2, 0 ≤ t ≤ 2H, 1 ≤ k ≤ 2H and
|s − r| ≪ R ≪ L².

*Proof.* In each case the score condition forces p ≥ r − H > r/2. For A, the
score is j = m − n < p, so p > r − H. For B, it is p − (m−n) ≥ r − H. For C, it is
m + p − n ≥ r − H with m < n.
- *Two prime factors.* m ≥ p³ > r³/8 > 2r² ≥ n + r would be impossible for A and B,
  where m < n + r + 1, and for C, where m < n. So m = pq with q prime.
- *Size of q.* For A and B, q ≤ (n + r + 1)/p ≤ (r² + r + 1)/(r − H) = r + H + O(1 + H²/r).
  For C, q ≤ n/p, which is no larger. So t = (q−p)/2 ≤ H + O(1 + H²/Y) ≤ 2H.
- *The forms of n.* Put k = p − j for A (score j = s − t − k), k = m − n for B
  (score p − k = s − t − k) and k = n − m for C (score m + p − n = s − t − k).
  In each case score ≥ r − H is equivalent to t + k ≤ H + s − r. Substituting
  m = s² − t² gives the three formulas.
- *Size of s − r.* We have s² − n = t² + (m − n). For A and B, 0 < m − n < p ≤ s, so
  0 < s − r = (t² + m − n)/(s + r) ≤ (4H² + s)/(2r) ≤ 1 + 2H²/Y. For C,
  −(H + 2H²/Y) ≤ m − n < 0, so s − r ≥ −(H + 2H²/Y)/(2r) > −1, while s − r ≤ 2H²/Y. □

So B-witnesses sit in bands below the squares s², C-witnesses in bands around them (n can exceed s² slightly when k > t²), and A-witnesses sit in
bands below the pronic numbers s² − s. For A and B this is Yu's factor geometry
(his (1)–(2)). The case C is not in Yu: there s − r can be slightly negative.

**Lemma 1 (first moment for C).** For fixed δ > 0 and X^{1/15+δ} ≤ H = o(X^{1/4} log X),

    Σ_{X≤n≤2X} Z_C(n) = (1 + o(1))·M,   M = (√2 − 1)·Y H²/L²,

which is the same main term as Yu's first moment for B (his (5)–(7)).

*Proof.* Write m = pq with p ≤ q primes, s = (p+q)/2, t = (q−p)/2.
- *Exact count.* By definition, m is counted in Z_C(n) iff m < n, m is composite and
  m + p(m) − n ≥ r − H. By Lemma 0 only such m = pq occur, with p(m) = p. With k = n − m ≥ 1
  the condition reads s − t − k ≥ r − H, i.e. t + k ≤ H + (s − r), where r = √(pq + k).
  Conversely every prime pair and k ≥ 1 with this inequality gives a counted m, since
  p ≤ q makes p(pq) = p. So, exactly,

      Σ_n Z_C(n) = Σ_{p≤q} #{k ≥ 1 : pq + k ∈ [X, 2X], t + k ≤ H + s − √(pq + k)}.

- *The k-count.* Here s − √(s² − t² + k) = (t² − k)/(s + r), and t, k ≤ 2H by Lemma 0, so
  |s − r| ≤ (4H² + 2H)/(2√X) ≤ R. Hence the k-count is (H − t)₊ + O(R), and it vanishes unless
  t ≤ H + R.
- *Main term.* Σ_{p≤q, pq∈[X,2X]} (H − t)₊ is the sum that Yu evaluates for B. His
  witnesses have k = m − n and s − r = (t² + k)/(s + r) ∈ [0, R], which gives the same
  k-count (H − t)₊ + O(R). He shows it is (1 + o(1))M in this range of H.
- *Errors.* The prime pairs with t ≤ H + R and pq ∈ [X − 2H, 2X] number ≪ YH/L², by the
  upper-bound sieve for s ± t summed over t (t = 0 gives ≪ Y/L). So the O(R) terms total
  O(YHR/L²), and O(YHR/L²)/M = O(R/H) = o(1), because R ≪ L² and H ≥ X^{1/15}. The pairs
  with pq within 2H of X or 2X are the only ones where the condition n ∈ [X, 2X] cuts the
  k-range. For each t there is at most one such s near each end, because s² ∈ X + t² + [−2H, 2H]
  has length 4H, less than the gap 2s + 1 between consecutive squares. So they number ≪ H, and they contribute O(H²) = o(M). □

This also gives the C-marginal (ΣZ_C)/X ~ (√2−1)H²/(YL²), the same as for B.

**Theorem 1 (A is not attracted to B or C).** For 2 ≤ H ≤ C₀X^{1/4} log X,

    Σ_{X≤n≤2X} Z_A(n) Z_B(n) ≪_{C₀} H⁴/L⁴,

and the same holds for Z_A Z_C. For X large the sum is 0 when H < X^{1/4}/3 (the constant is for convenience; see below).

*Proof.* Suppose (s,t,k) is an A-witness and (s′,t′,k′) a B-witness for the same
n. Put l = s′ − s, so |l| ≪ 1 + H²/Y ≪ L². Equating the two expressions for n gives

    (2l+1)·s = t′² − t² + t − l² + k + k′.                         (★)

The right side is t′² − t² + O(H), and |2l+1|·s ≥ s ≍ Y. So t′² − t² has the sign
of 2l+1 and |t′² − t²| ≍ |2l+1|Y. Because |t′² − t²| ≤ 4H², this forces
|2l+1| ≤ 8H²/Y. If H < X^{1/4}/3 there is no admissible l, so the sum is 0.
(A sharper version of the same bound, t ≤ H + O(1) for H ≤ X^{1/4}, gives 0 for
H ≤ X^{1/4} − O(1). For A–B that is Yu's Theorem 1(3); for A–C it is new.)

Fix l, t and t′. By (★), s lies in an interval I of length ≤ 4H/|2l+1| + 1.
Given s, n is determined by k, so there are at most 2H choices of (k,k′).
- *Distinct shifts.* Suppose the shifts −t, t, l−t′, l+t′ are distinct. Apply the
  sieve bound (Yu (3), from Tao–Teräväinen, Lemma 3.2) on an interval of
  D₀ = max(|I|, Y^{1/5}) integers containing I. The number of s ∈ I with
  s−t, s+t, s+l−t′, s+l+t′ all prime is ≪ (D₀/L⁴)·Γ, where Γ = Π_{i<j} g(h_i−h_j)
  runs over the six differences 2t, 2t′, l ± t′ ± t, and g(a) = Π_{ℓ|a}(1+16/ℓ).
- *Range of (t,t′).* Take 2l+1 > 0; the other sign is symmetric, with t and t′
  exchanged. For fixed t, t′² lies in an interval of length ≪ |2l+1|Y above
  |2l+1|Y/2. So t′ runs over an interval J_t with |J_t| ≪ √(|2l+1|Y).
- *Averaging Γ.* g(2t) does not depend on t′. The four factors g(l ± t ± t′) are
  translates or reflections of t′, and g(2t′) ≤ g(2)g(t′) handles the fifth. Extend J_t to an interval of length max(|J_t|, Y^{1/2}) ≪ √(|2l+1|Y).
  Each factor is then a sum of g(·)⁵ over an interval of consecutive integers
  with |a| ≤ Y² (Yu's convention g(0) = 0 covers degenerate t′), which is ≪ the
  length by Yu (4). Hölder with exponent 5 gives Σ_{t′∈J_t} Γ/g(2t) ≪ √(|2l+1|Y).
  Then Σ_{t≤2H} g(2t) ≪ H.
- *Summing over l.* For fixed l this gives
  ≪ (H/|2l+1| + Y^{1/5})·H√(|2l+1|Y)/L⁴. Summing over odd |2l+1| ≤ 8H²/Y gives
  ≪ H³/L⁴, and multiplying by the 2H choices of (k,k′) gives H⁴/L⁴.
- *Coincident shifts.* If t = 0 or t′ = 0 (a prime-square witness), use (3) with
  three primes. The sum over t is lost (a factor H) while only a factor L is
  gained, so the contribution is ≪ H³/L³. The coincidences t′ = t ± l and
  t + t′ = |l| give |t′² − t²| ≤ 2|l|·2H + l² ≪ L²H, which is far below Y, so
  they never occur.

For A–C the right side of (★) contains k − k′ instead of k + k′, and the proof is
the same. □

**Theorem 2 (B and C attract).** For fixed δ > 0 and X^{2/15+δ} ≤ H ≤ C₀X^{1/4} log X,

    √X·H²/L³ ≪ Σ_{X≤n≤2X} Z_B(n) Z_C(n) ≪ √X·H²/L³ + H⁴/L⁴.

By Yu's first moment for B (his (5)–(7)) and Lemma 1 for C, (ΣZ_B)(ΣZ_C)/X ~ (√2−1)² H⁴/L⁴.
So for X^{2/15+δ} ≤ H = o(X^{1/4}(log X)^{1/2})
the B–C coincidences exceed the independent prediction by a factor ≍ √X·L/H² → ∞.
By contrast, Theorem 1 says A–B and A–C coincidences never exceed it by more than a
constant factor, and vanish for H ≤ cX^{1/4}.

*Upper bound.* Equate the two expressions for n with s′ = s + l:

    2l·s + l² = t′² − t² ± (k + k′),   where the sign depends on which witness is which.

- *l ≠ 0.* This is (★) with 2l in place of 2l+1, so the bound is H⁴/L⁴ as in
  Theorem 1.
- *l = 0 (same centre).* Here t′ = t + v with v ≥ 1 and v(2t+v) = k + k′ ≤ 4H.
  For fixed (t,v), (3) bounds the number of s ≍ Y with s ± t, s ± t′ prime by
  ≪ (Y/L⁴)·g(v)² g(2t+v)² g(2t) g(2t+2v). Given s, at most 2H values of n remain.
  - *The region.* Ω = {(t,v) : v(2t+v) ≤ 4H} has ≪ H log H points.
  - *Moments over Ω.* Each b-th moment over Ω of the four g-factors is ≪ H log H.
    For v ≤ √H, sum over t ∈ [0, 2H/v] at fixed v; this is a progression, bounded by
    the whole interval, of length ≥ √H ≥ Y^{2/15} (Yu (4)). For v > √H, swap the
    order: t < 2√H and v runs over a range we may extend to length √H. Also
    Σ_v g(v)^b/v ≪ log H by partial summation, using Σ_{a≤x} g(a)^b ≪ x for all
    x ≥ 1. This initial-segment form of Yu (4) holds without the restriction
    D ≥ Y^γ: Σ_{a≤x} g(a)^b = Σ_d w(d)⌊x/d⌋ ≤ x·Σ_d w(d)/d ≪ x, with w the
    multiplicative weight in Yu's proof of (4).
  - *Conclusion.* Hölder over Ω with six factors gives Σ_Ω (product) ≪ H log H. So
    this case contributes ≪ (Y/L⁴)·H log H·2H ≍ YH²/L³. Prime-square witnesses
    (t = 0, three primes) give ≪ Y·√H·H/L³, which is smaller.

*Lower bound (equal centres).* Take a dyadic scale T and put V = H/(16T), rounded so that V/4 is an integer.
Only even gaps v occur (odd v give N_v = 0), and then s = (a+c+v)/2 is an integer.
Partition [Y + L³, √2·Y − 1] into intervals J of length 4T, and each J into blocks
of length V/4. Since 4T² ≤ H²/1024 ≪ YL², every n used below lies in
[s² − 4T², s²] ⊂ [X, 2X].
- *Prime pairs with a given gap.* If a, a+v, c, c+v are primes in J with a < c
  and V/2 < v ≤ V, then the four primes are symmetric about s = (a+c+v)/2. Their
  half-widths satisfy t < t′ ≤ 2T and t′² − t² = (t′−t)(t′+t) ≤ 4TV = H/4, since one
  factor equals v and the other is ≤ 4T. The inner pair
  gives a B-witness m = s² − t² and the outer pair a C-witness m′ = s² − t′². Both
  deficit conditions hold for every n ∈ (m′, m), because √n < s, t, t′ ≤ H/8 and
  m − m′ ≤ H/4. That interval contains v(c − a) − 1 integers.
- *Discarding close pairs.* Fix a small ε > 0. Quadruples with c − a ≤ εT number
  ≪ Σ_{v≤V} Σ_{d≤εT} #{a : a, a+v, a+d, a+d+v prime} ≪ (Y/L⁴)·V·εT, by (3) and
  Hölder with (4) as in Theorem 1. For ε small in terms of the implied constants
  this is at most half the main term below. Each remaining quadruple gives
  ≥ (V/2)(εT) − 1 ≫_ε H values of n.
- *Many such pairs.* Let N_v(J) count the a ∈ J with a, a+v ∈ J prime. Cauchy–Schwarz
  over v gives Σ_v N_v(J)² ≥ (Σ_v N_v(J))²/(V/2). Pairs taken from blocks three
  apart have a gap in (V/2, V].
- *Short intervals.* Suppose V/4 ≥ Y^{2/15+ε}. By Guth–Maynard (Cor. 1.4, used
  exactly as in Yu), almost all blocks contain (1+o(1))V/(4L) primes; shift the
  partition so that most blocks are good. Then Σ_J Σ_v N_v(J) ≫ YV/L², and
  Cauchy–Schwarz over J gives ≫ YTV/L⁴ = YH/(16L⁴) at scale T. Subtract the
  diagonal terms a = c, which number Σ_v N_v ≪ YV/L² (sieve); this is smaller
  because T ≫ L². After discarding close pairs, ≫ YH/L⁴ quadruples remain at
  scale T, each worth ≫ H values of n.
- *Summing over scales.* The scales with √H/4 ≤ T ≤ H Y^{−2/15−ε}/64 number
  ≫_δ L when H ≥ X^{2/15+δ}. A configuration (s, t, t′) arises from at most two
  quadruples over all scales (v = t′ − t or v = t′ + t), so the total is ≫ YH²/L³. □

The only deep input is Guth–Maynard for almost all short intervals. The sieve
inputs are the elementary lemmas (3) and (4) of Yu, which rest on
Tao–Teräväinen. The proofs have had one AI referee pass (whose corrections are
included), but no human check.

**Numerical check of the orders** (`moments.py`; 256 windows of 2^18, exact counts):

| X | u | ΣZ_AZ_B ÷ (H⁴/L⁴) | ΣZ_BZ_C ÷ (√X H²/L³) | ΣZ_BZ_C ÷ independent |
|---|---|---|---|---|
| 2^24 | 0.05 | 0 | 0.083 | 5.7 |
| 2^28 | 0.10 | 0.096 | 0.120 | 1.84 |
| 2^32 | 0.10 | 0.100 | 0.106 | 1.59 |
| 2^32 | 0.40 | 0.154 | 1.137 | 1.01 |

At u = 0.05 and X = 2^24, H = 0.83·X^{1/4}, and the A–B sum is exactly 0, as
Theorem 1 and Yu's Theorem 1(3) require. The normalised sums stay bounded across
scales.

**Where the coincidences sit.** For n where both B and C are near-extremal
with u = 0.1, the best B- and C-witnesses share the centre s in 82–91% of cases
(`centers.py`, X = 2^28 and 2^34). These are four primes s ± t, s ± t′ placed just
below a square.

**Conjecture (limit law).** For n uniform in [X,2X] and
V_T(n) = √2·d_T(n)/(n^{1/4} log n), the triple (V_A, V_B, V_C) converges in law to
three independent variables, each with P(V > v) = e^{−v²}. Equivalently,

    |E_T(X, uX^{1/4}log X)|/X → F(u) = 1 − ∫_1^2 exp(−2u²/√t) dt   for each T,

and the joint proportions factorise. As u → 0, F(u) ~ 4(√2−1)u², which is Yu's
Theorem 1(1). The law is the Poisson model of Tong (§8) and Malek (§6) taken at the
natural scale.

Evidence (`law.py`, `trend.py`, `decay.py`, `yu_check.py`):
- *Marginals.* The proportions for A, B and C agree with each other to about 0.5%,
  and with F(u) to within 1–3%, for X = 2^22 … 2^34 (512 windows; standard errors
  0.6–3%). For example, at X = 2^34: u = 0.1 gives 0.0163 against F = 0.0164, and
  u = 0.8 gives 0.648 against F = 0.652. Yu's first-moment formula is accurate only
  for small u: the data are 0.98 of it at u = 0.1 and 0.61 at u = 0.8.
- *Joint proportions.* For u ≥ 0.4 the pair proportions agree with independence
  to within 2–6%; part of the remaining gap is the ~2% shortfall of each marginal
  relative to F(u). For u ≤ 0.2 there are deviations. B–C pairs are enriched
  (≈ 1.5–2.1 at u = 0.1), as Theorem 2 explains. A–B and A–C pairs are depleted
  (≈ 0.6–0.85 at u = 0.1), which is consistent with Theorem 1 and its vanishing
  range but not proved by it for H ≥ X^{1/4}/3.
- *Why the deviations persist in our range, and why they should vanish.* See the
  next paragraph: a random model reproduces them quantitatively and predicts when
  they decay.

**The deviations are explained by a random model.** In Granville's model each
integer x is "prime" independently with probability
(1/log x)·∏_{ℓ≤13} 1[ℓ∤x]·ℓ/(ℓ−1). For one n, a B-witness and a C-witness never
share a prime (m − m′ ≤ H < √m), and the same holds for A against B or C. So in the
model E[Z_B Z_C](n) = e_B(n)e_C(n) exactly, where e_T(n) is the weighted count of
the witness geometry of Lemma 0. That is a deterministic sum, which we evaluate at
5·10⁵–10⁶ random n up to X = 2^58 (`model.py`). We split Σ Z_B Z_C into same-centre pairs
(the witnesses share s, which is the main term of Theorem 2) and different-centre
pairs (`split.py`). Each entry is the ratio to the independent value.

| X | source | u=0.1: same | different | A–B | u=0.3: same | different |
|---|---|---|---|---|---|---|
| 2^24 | primes | 1.70 | 0.06 | 0.59 | 0.28 | 0.70 |
| 2^24 | model | 1.76 | 0.07 | 0.59 | 0.28 | 0.73 |
| 2^30 | primes | 1.71 | 0.23 | 0.73 | 0.26 | 0.80 |
| 2^30 | model | 1.84 | 0.22 | 0.73 | 0.27 | 0.80 |
| 2^38 | primes | 1.66 | 0.43 | 0.84 | 0.25 | 0.88 |
| 2^38 | model | 1.76 | 0.38 | 0.83 | 0.24 | 0.86 |
| 2^44 | model | 1.69 | 0.47 | 0.88 | 0.22 | 0.89 |
| 2^50 | model | 1.50 | 0.55 | 0.90 | 0.20 | 0.91 |
| 2^58 | model | 1.34 | 0.62 | 0.93 | 0.18 | 0.93 |

With no fitted parameter the model matches the primes to within a few
percent. The one systematic gap is "same" at u = 0.1, where the model is 4–8%
high (1–2 standard errors of ±0.07), plausibly because it keeps only the local
factors ℓ ≤ 13. So the correlations come from the geometry of the witnesses and
from local factors, not from any finer arithmetic.
- *Different-centre pairs* are strongly depleted at small u, by the mechanism of
  Theorem 1: a change of centre forces |2l| ≲ 8H²/Y, and at small u few l fit.
  They rise towards independence as H²/Y = u² log² X grows.
- *Same-centre pairs.* In the model their sum is
  ≈ 0.40·Y H² (log H − 2.65)/L⁴ to within 3% for X = 2^24 … 2^46 at u = 0.1 (`model_diag.py`).
  This is the order in Theorem 2; each dyadic range of v = t′ − t up to √(4H)
  contributes ≍ YH²/L⁴. Relative to independence this is
  ≈ 2.4 (log H − 2.65)/(u² log² X), which tends to 0 but, at u = 0.1, peaks near
  X = 2^32 and falls below 0.5 only near log X ≈ 120. Beyond the fitted range the
  formula predicts 1.46 and 0.19 at X = 2^50 (u = 0.1 and 0.3), where the model
  gives 1.50 and 0.20, and 1.32 and 0.165 at X = 2^58, where it gives 1.34 and 0.18.
- So the B–C excess approaches independence from above and very slowly: at
  u = 0.3 the total ratio even rises, from 1.01 to 1.11 between 2^24 and 2^50,
  because the different-centre deficit closes faster than the same-centre excess.
  None of this contradicts the conjecture, and the data up to 2^38 could not have
  shown the decay.

**Derivation of the same-centre constant** (added after submission b328cq; `theory.py`).
Assume the Hardy–Littlewood asymptotic for the four primes s ± t, s ± t′, t′ = t + v, on
average over (t, v). Then the same-centre sum is I₄·S(H), with I_j = Σ_{s∈[Y,√2Y]} (log s)^{−j},
S(H) = Σ_{t,v} 𝔖(t,v)·N(t,v) and N(t,v) = #{k,k′ ≥ 1 : k + k′ = v(2t+v), k ≤ H − t, k′ ≤ H − t − v}.
Likewise Σ e_B ~ I₂·Σ_t 𝔖(t)(H − t).
- *Local factors.* The tuples are symmetric, so they are not Gallagher-generic. At ℓ = 2 the
  4-tuple {±t, ±t′} has mean local factor 4 and the pair {±t} has mean 2. For odd ℓ the
  mean over (t, v) mod ℓ is exactly ℓ(ℓ² − 3ℓ + 3)/(ℓ − 1)³ = 1 + (ℓ − 1)^{−3} for the
  4-tuple (count residues of {±a, ±b}), and exactly 1 for the pair. Hence
  𝔖̄₄/𝔖̄₂² = ∏_{ℓ>2} (1 + (ℓ − 1)^{−3}) = 1.15048.
- *Geometry.* Summing N over t at fixed v gives H²v/((2v+1)(v+1)) + O(H), and v runs up to
  about √(2H). So S(H) = (𝔖̄₄/4)·H²(log H − κ) + o(H²). Numerically κ = 3.488 at H = 3·10⁴,
  converging slowly (3.446, 3.471, 3.484 at H = 10³, 3·10³, 10⁴).
- *Prediction.* With I₄X/I₂² ~ Y/(√2 − 1),

      same-centre / independent ~ 1.15048·(log H − κ)/((√2 − 1)u² log² X) ≈ 2.778·(log H − 3.49)/(u² log² X).

  This tends to 0, but only like 1/log X.
- *Checks.* The exact sums with the local factors of `model.py` (ℓ ≤ 13) agree with
  `model.py` to within its sampling noise (1.72/1.76 at 2^24, 1.72/1.76 at 2^38,
  1.53/1.50 at 2^50 for u = 0.1; 0.239/0.243 at 2^38, 0.198/0.198 at 2^50 for u = 0.3).
  With ℓ ≤ 97 they give 1.67 and 1.64 at 2^30 and 2^38 (u = 0.1), against
  1.71 ± 0.07 and 1.66 ± 0.08 for the primes. That accounts for the 4–8% excess of the
  ℓ ≤ 13 model noted above. Running `model.py` itself with ℓ ≤ 97 gives the same
  (1.64 same-centre and 0.42 different-centre at 2^38, against 1.66 and 0.43 for the primes).

**All pair correlations from one profile** (added after b328cq was verified; `fourier.py`).
Fix n and put y = (s² − n)/H². To leading order the expected B-weight at centre s is a
function of y alone, and so is the C-weight. By Lemma 0 both are proportional to the same
profile φ(y) = (1 − √y)/(2√y) on (0, 1): the B-witnesses at s have t² + k = s² − n,
and #{t : t² ∈ [D − H + t, D]} ≈ (H − √D)/(2√D). Consecutive centres are spaced
δ = 2√n/H² ≈ 2/(u² log² X) apart in y. For A we use D′ = s² − s − n, which has the same
profile, but the A-lattice is shifted by δ/2 against the B/C lattice, since s² − s lies halfway
between (s−1)² and s². Averaging over the phase of n and applying Poisson summation, with
φ̂(ξ) = ∫₀¹(1 − x)e^{−2πiξx²}dx and g = |φ̂|² (so g(0) = 1/4 and g(ξ) ~ 1/(8|ξ|)), gives:
- *B–C, same centre.* The diagonal term is 4δ∫g. This integral diverges logarithmically; the
  profile is valid only down to D ≍ H, which cuts it at |ξ| ≍ H and gives the log H of the
  same-centre term computed above, with its arithmetic factor 1.15048.
- *B–C, different centres.* 1 − diff/ind = 4δ∫_{|ξ|<1/(2δ)} g = δ(log(1/δ) + 0.15) + o(δ),
  the low-frequency energy of the profile.
- *A–B and A–C.* AB/ind = 1 + 8Σ_{k≥1}(−1)^k g(k/δ) = 1 − δ log 2 + O(δ^{3/2}). The
  shifted lattice turns the harmonic sum into an alternating one.

Checks, with no fitted parameter. "Cramér" is `model.py` without local factors, which
isolates the geometry. The primes column is from `decay.py`/`split.py`.

| X | u | 1 − diff/ind: formula | Cramér | Granville ℓ≤13 | AB/ind: formula | Cramér | Granville | primes |
|---|---|---|---|---|---|---|---|---|
| 2^30 | 0.1 | 0.734 | 0.763 | 0.781 | 0.696 | 0.694 | 0.725 | 0.734 |
| 2^38 | 0.1 | 0.579 | 0.596 | 0.623 | 0.801 | 0.810 | 0.834 | 0.835 |
| 2^46 | 0.1 | 0.468 | 0.475 | 0.506 | 0.860 | 0.875 | 0.887 | – |
| 2^30 | 0.3 | 0.194 | 0.188 | 0.201 | 0.960 | 0.972 | 0.974 | 0.977 |
| 2^46 | 0.3 | 0.103 | 0.093 | 0.102 | 0.983 | 0.995 | 0.996 | – |
| 2^58 | 0.3 | 0.072 | – | 0.069 | 0.989 | – | 1.001 | – |

So, heuristically, with log H ≈ ¼ log X, log(1/δ) ≈ 2 log log X and δ ≈ 2/(u² log² X):
- *A–B and A–C* approach independence at rate 2 log 2/(u² log² X).
- *B–C, different centres* approach it at rate ≈ 4 log log X/(u² log² X).
- *B–C, same centre* is the slowest, at ≈ 1.15048·(log H − 3.49)/((√2 − 1)u² log² X) ≍ 1/(u² log X).
  So the total B–C excess is dominated by shared centres.

All three tend to 0, which is the independence in the conjecture. Only the same-centre
term carries an arithmetic constant at leading order; the rest is geometry of the bands
below squares and pronic numbers.

**What would be needed for a proof.** The method of moments needs asymptotics,
not only upper bounds, for the joint factorial moments of (Z_A, Z_B, Z_C). At this
scale the main terms come from different centres. They are averaged correlations
of four primes s ± t, s + l ± t′, averaged over t, t′ and l ≪ log² X. This is
the gap Yu points to in his last section.

**Code** (in this repository): `law.py`, `trend.py`, `centers.py`, `moments.py`, `decay.py`, `split.py`, `model.py`, `model_diag.py`, `yu_check.py` and `check_lemma0.py`. The last one checks Lemma 0 on about 2.3·10^7 witnesses, with no violations.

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
