**Erdős #463 (and #385): first moment for C as a lemma, and a heuristic theory of all pair correlations at the scale n^{1/4} log n.** This follows up b328cq (verified), whose notation and Lemma 0 we keep: Z_T(n) counts the witnesses with deficit ≤ H, H = u·X^{1/4} log X, Y = √X, L = log Y, R = 1 + H²/Y.

- **Lemma 1.** The referee suggested stating the first moment for C as a lemma with its own proof. Here it is.
- **Heuristic theory.** Assuming averaged Hardy–Littlewood, we derive closed-form predictions for every pair correlation. They match the primes, and two random models, with no fitted parameter. That explains quantitatively the deviations from independence reported in b328cq, and why they decay only like 1/log X.
- **Not claimed.** The heuristic statements are not theorems. Lemma 1 is a theorem.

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

**Derivation of the same-centre constant** (`theory.py`).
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
  ℓ ≤ 13 model reported in b328cq. Running `model.py` itself with ℓ ≤ 97 gives the same
  (1.64 same-centre and 0.42 different-centre at 2^38, against 1.66 and 0.43 for the primes).

**All pair correlations from one profile** (`fourier.py`).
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

**Code** (all at the link): `theory.py` (singular series and exact sums), `fourier.py` (profile transform, both formulas), `model.py`, `split.py` and `decay.py` (data, as in b328cq).
