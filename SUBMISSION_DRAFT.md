**Erdős #463 (and #385): near-extremal values at the scale n^{1/4} log n. Two theorems on correlations, and a conjectured limit law.** This follows up nee63j.

**Prior work and what is new.** Tong (hexagon:2611.01517v2) proves A(n) = (1−o(1))√n and B(n) = (1+o(1))√n for almost all n, and Tong (Thm 1.1(1)) and Malek prove C(n) = (1−o(1))√n for almost all n. Yi Yu (zenodo 25065057) works at the finer scale H ≍ X^{1/4} log X: he proves the asymptotic for |E_T(X,H)| when X^{1/15+δ} ≤ H = o(X^{1/4} log X) and a positive proportion at that scale, for A and B separately. He says explicitly that he makes no assertion about the intersection. This submission is about that intersection, including C(n) = F(n) − n from #385.

- **New theorems.** Theorems 1 and 2 below: A is never positively correlated with B or C beyond a constant factor (and A–C coincidences vanish for H ≤ cX^{1/4}, any c < 1), while B and C are strongly positively correlated for X^{2/15+δ} ≤ H = o(X^{1/4}√log X). In that range Theorem 2 gives the exact order of the mixed moment Σ Z_B Z_C.
- **New numerics.** Exact computations to X = 2^38 support a limit law: (V_A, V_B, V_C) tend to i.i.d. variables with P(V > v) = e^{−v²}. The pair correlations still visible at small u are reproduced, with no fitted parameter, by Granville's random model, which we evaluate to X = 2^58. It predicts that they decay, but only beyond the computable range.
- **Not claimed.** The limit law itself, and anything for all large n.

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

By Yu's first moment (his (5)–(7), stated for A and B), (ΣZ_B)(ΣZ_C)/X ~ (√2−1)² H⁴/L⁴.
For C the same computation applies: its constraint t + k ≤ H + s − r is the same as B's.
Per prime pair, #{k ≥ 1 : t + k ≤ H + s − r} differs from (H − t)₊ by O(1 + |s − r|) = O(R),
and the same O(R) covers the C-specific converse (a model k ≤ H − t is a genuine witness
only if s − t − k ≥ r − H, where s < r is possible when k > t²). Summed over the ≪ YH/L²
pairs this is O(YHR), and O(YHR)/M = O(RL²/H) = o(1), exactly as in Yu's (5). So for X^{2/15+δ} ≤ H = o(X^{1/4}(log X)^{1/2})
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

**What would be needed for a proof.** The method of moments needs asymptotics,
not only upper bounds, for the joint factorial moments of (Z_A, Z_B, Z_C). At this
scale the main terms come from different centres. They are averaged correlations
of four primes s ± t, s + l ± t′, averaged over t, t′ and l ≪ log² X. This is
the gap Yu points to in his last section.

**Code** (all at the link): `law.py`, `trend.py`, `centers.py`, `moments.py`, `decay.py`, `split.py`, `model.py`, `model_diag.py`, `yu_check.py` and `check_lemma0.py`. The last one checks Lemma 0 on about 2.3·10^7 witnesses, with no violations.
