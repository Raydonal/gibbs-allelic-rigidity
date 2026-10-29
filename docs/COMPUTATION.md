# The computations, in full

This document describes every computation behind the paper. Section 1 gives the object
being computed, Section 2 the exact pipeline, Section 3 the certificates, Section 4 the
simulation, Section 5 what keeps the checks from being circular, and Section 6 the
material that the paper (v14) summarises and this repository keeps. Theorem, table and
equation numbers are those of the v14 manuscript.

## 1. What is computed

A finite measure Λ on [0,1] enters only through its moments
h_j = ∫(1−x)^j Λ(dx), j ≥ 0 (Lemma 2.1). The rate at which n lineages jump to k
blocks is

    g_{n,k} = C(n, k−1) Σ_{a=0}^{n−k−1} (−1)^a C(n−k−1, a) h_{k−1+a},
    g_n     = Σ_{j=0}^{n−2} (j+1) h_j.

With mutation at rate r = θ/2 per lineage, the EPPF p^n_k(n_1,…,n_k) of the allelic
partition solves (Theorem 3.2, eq. (17))

    ρ_n p^n_k(λ) = r·a_1(λ)·p^{n−1}(λ minus a singleton)
                 + Σ_{i=1}^{n−1} g_{n,n−i} Σ_j [n_j > i] ((n_j−i)/(n−i)) (C(n_j,i)/C(n,i)) p^{n−i}(λ with n_j → n_j−i),

with ρ_n = g_n + n r. A law is of Gibbs type with index σ if the normalised weights
u(λ) = p^n_k(λ) / Π_j (1−σ)_{n_j−1} depend on λ only through (n, k). The
paper's "sectors" are the sets of λ with a fixed d = n − k.

## 2. The exact pipeline (`verify/verify_paper.py`)

* `Rates` holds Λ as its moment sequence. Constructors: `kingman`, `beta_coal(α)` for
  Beta(2−α, α), and `product_beta` for products of independent betas through their
  Mellin moments (Lemma 6.2).
* `EPPF.p(λ)` is a memoised transcription of eq. (17) in `fractions.Fraction`.
* `forward(σ, θ, h₁, J)` is the sector-d=2 shooting recursion (37): given (σ, θ, h₀=1, h₁),
  it produces h₂, h₃, … from 𝒪ₙ = 0.
* `H_J` locates the set of h₁ for which the shooting solution passes all alternating
  differences of order ≤ J. This is the only bisection on decimals (60 digits), because
  J-th differences are ill-conditioned. ε₆ is then recomputed exactly at the endpoints.
* Table 5 (roots of 𝒪ₙ = 0) uses the same 60-digit bisection, and Table 6 (relative
  entropy) a golden-section minimisation in 50-digit decimals.

No floating-point comparison is used anywhere to decide whether a quantity vanishes.

The run is 19 numbered steps. Each prints what it checks and asserts it, and the final
line is `All checks passed.` A missing certificate file is an error (exit 1), not a
skipped step. Use `--allow-missing-certificates` to skip steps 15 and 18 on purpose.

## 3. The certificates (`certificate/`)

### 3.1 The statement

With h₀ = 1 (a time change), the sector d = 2 at n = 4, 5, 6 fixes h₂, h₃, h₄ as
rational functions of (σ, θ, h₁) (Theorem 5.1). The Gibbs defect

    𝒟₆(σ, θ, h₁) = u(3,2,1) − u(2,2,2)      (eq. (44))

must vanish for a Gibbs law. Theorems 5.10 and 5.11 say that 𝒟₆ > 0 for all
σ∈(0,1) and all σ<0, all θ>0 and all h₁∈[0,1].

### 3.2 The proof, as data

After σ = a/(1+a) (resp. σ = −a), θ = b, h₁ = c/(1+c), which is a bijection of (0,∞)³
onto the open box, 𝒟₆ = N/D with N, D ∈ ℤ[a,b,c] and **every coefficient positive**.
For the faces:

* **h₁ = 0** is c = 0. The monomials of N and D free of c (95 and 155; 99 and 238 for
  σ<0) are still positive.
* **h₁ = 1** is c → ∞. N and D both have degree 15 in c, with leading coefficients that
  are positive-coefficient polynomials in (a, b). So N/D has a finite positive limit,
  equal to 𝒟₆ at h₁ = 1 by continuity. Continuity holds because h₂, h₃, h₄ are also
  quotients of positive-coefficient polynomials of equal degree in c, so every
  denominator of the recursion stays positive up to the face.

### 3.3 Checking the signs: `check_certificate.py`, `check_certificate.R`

Both programs read the JSON and assert positivity, counts, degrees and the two face
conditions. The Python checker also compares N/D with 𝒟₆ computed from eq. (17) at six
rational points per branch, exactly. The R checker uses arbitrary-precision integers
(`gmp`) and shares no code with the Python. Both evaluate N/D at (a,b,c) = (1,1,1),
i.e. σ = 1/2, θ = 1, h₁ = 1/2, and get the same rational as the EPPF recursion:
**112605632/1310683390625**.

JSON numbers above 2⁵³ must not pass through a double. Most JSON readers (R's `jsonlite`
included) do that silently; the R checker quotes every integer before parsing.

### 3.4 Deriving the certificates: `derive_certificate.py`

The script never reads the data file until its last step.

**Route 1** transcribes the paper: eq. (17) with the rate dictionary of Lemma 2.1, the
forward recursion (37) for h₂, h₃, h₄, then the defect (44) and the substitution (45).

**Route 2** shares no code with route 1 and uses none of those equations. It is a
first-step analysis of the coalescent with mutation on **labelled** partitions. From n
lineages, a singleton lineage mutates at rate r, and a given m-subset merges at rate
φ_{n,m} = ∫x^{m−2}(1−x)^{n−m}Λ(dx) = Σ_i (−1)^i C(m−2,i) h_{n−m+i}. The probability of
a labelled partition with block sizes λ is then

    p(λ) = [ r·Σ_{singletons} p(λ minus it) + Σ_m Σ_j C(n_j, m) φ_{n,m} p(λ with n_j → n_j−m+1) ] / (n r + Σ_m C(n,m) φ_{n,m}).

h₂, h₃, h₄ are found by solving the sector-d=2 Gibbs equalities
u(3,1^{N−3}) = u(2,2,1^{N−4}), N = 4, 5, 6, each affine in the newest moment. Neither the
forward recursion nor the addition rule is used.

**Comparison.** The two routes give the same h₂, h₃, h₄ (their differences cancel to 0
in ℚ(σ,θ,h₁)) and the same reduced k·N/D after the substitution. Because the
substitution is a bijection, this is the identity route 1 = route 2 as rational
functions, not an agreement at sample points. The result is then compared with the data
file coefficient by coefficient. Reference outputs:

| branch | N | D | constant | log |
|---|---|---|---|---|
| σ∈(0,1) | 1520 terms, deg 32, min coefficient 96 | 2480 terms, deg 32, min 768 | 1 | `results/derive_positive.log` |
| σ<0 | 1584 terms, deg 37, min 26264 | 3808 terms, deg 44, min 5607168 | 1 | `results/derive_negative.log` |
| σ=−∞ | 176 terms | 272 terms | positive | same |

The regenerated certificates are written to `results/*.regenerated.json` and never
overwrite `data/`.

## 4. The simulation (`simulation/simulate_allelic.py`)

The paper is exact, so why simulate? Exact arithmetic can only confirm that a program
solves the recursion it was given; the normalisation check (step 12) can tell when that
recursion is not a probability recursion. Neither can tell whether eq. (17) describes
*this* process. The simulation does.

**Algorithm (Gillespie).** Start with n lineages, each carrying one sampled leaf. With b
lineages, a mutation happens at rate b r and freezes a uniformly chosen lineage, which
becomes one allelic class. A merger of a uniformly chosen m-subset happens at rate
C(b, m) λ_{b,m}. The last lineage is recorded when it mutates.

**Merger rates in closed form, not from Lemma 2.1:**

| Λ | λ_{b,m} |
|---|---|
| Kingman δ₀ | 1 if m = 2 |
| Bolthausen–Sznitman, Beta(1,1) | B(m−1, b−m+1) |
| Beta(1/2, 3/2) | B(m−3/2, b−m+3/2)/B(1/2, 3/2) |
| δ_{1/2} | 2^{−(b−2)} |
| δ₀ + δ₁ | [m = 2] + [m = b] |

**Result** (n = 6, θ = 1, 10⁶ replicates per model, seed 20261029, `results/simulation_n6.log`):

| Λ | χ² (10 d.f.) | p-value | χ² against the corrupted recursion |
|---|---|---|---|
| Kingman | 10.81 | 0.372 | 6.6·10⁵ |
| Bolthausen–Sznitman | 4.98 | 0.892 | 4.0·10⁵ |
| Beta(1/2, 3/2) | 12.51 | 0.253 | 5.5·10⁵ |
| δ_{1/2} | 4.52 | 0.921 | 3.2·10⁵ |
| δ₀ + δ₁ | 16.99 | 0.075 | 6.6·10⁵ |

The "corrupted recursion" is eq. (17) with the conversion factor C(n_j,i)/C(n,i)
deleted, then renormalised. Rejecting it shows the test has power against exactly the
kind of error the conversion factor could hide.

**What simulation cannot do.** The Gibbs defects are as small as 8.9·10⁻⁵ relative
(Table 4). Separating them from zero by Monte Carlo would take on the order of 10¹⁰
replicates, which is why the paper computes them exactly.

## 5. Why the checks are not circular

* **Normalisation has teeth** (verify step 12). Each of five corruptions of eq. (17) breaks
  Σ_λ N(λ)p(λ) = 1 at n ≤ 6 for Kingman:
  1. the conversion factor C(n_j,i)/C(n,i) removed;
  2. the merger weight (n_j−i)/(n−i) replaced by (n_j−i)/(n−i+1);
  3. the multiplicity a₁(λ) dropped from the mutation term;
  4. the index convention g_{n,k} ↔ g_{n,n−k+1} swapped, which survives any check on
     total rates alone;
  5. the rate dictionary scaled by 7/5.
* **The closed form of 𝒪ₙ is validated, not assumed** (step 13). `obstruction()` is a
  transcription of eq. (30), so it is only used to *generate* rate sequences. The sector
  d=2 is then measured by the EPPF recursion, which never sees eq. (30). 2400 exact
  comparisons (10 σ × 6 θ × 8 h₁ × n = 4…8) give spread 0, including two h₁ values
  outside every moment window. So the identity is algebraic, not a property of the
  moment problem.
* **The elimination is done twice** (Section 3.4), along routes sharing no code.
* **The process is simulated** (Section 4).

## 6. Material summarised in the paper

### 6.1 Growth of the residual with n (verify step 14)

ε_n is the worst relative spread of u over the sectors of n carrying more than one
configuration, on the shooting solution at the left endpoint of 𝓗₁₂(σ, θ):

| σ | ε₆ (θ=1) | ε₇ (θ=1) | ε₈ (θ=1) | ε₈/ε₆, θ=1/2 | θ=1 | θ=3 |
|---|---|---|---|---|---|---|
| 0 | 0 | 0 | 0 | — | — | — |
| 0.05 | 1.03e−4 | 1.67e−4 | 2.65e−4 | 2.50 | 2.58 | 2.82 |
| 0.10 | 4.42e−4 | 7.10e−4 | 1.13e−3 | 2.46 | 2.55 | 2.81 |
| 0.20 | 2.05e−3 | 3.23e−3 | 5.10e−3 | 2.38 | 2.49 | 2.81 |
| 0.40 | 1.11e−2 | 1.70e−2 | 2.66e−2 | 2.22 | 2.40 | 2.84 |
| 0.60 | 3.34e−2 | 5.17e−2 | 7.93e−2 | 2.09 | 2.37 | 3.01 |
| 0.80 | 7.27e−2 | 1.26e−1 | 1.86e−1 | 2.14 | 2.56 | 2.65 |

The growth is measured, not bounded below. Theorem 5.10 proves only the n = 6 entry
non-zero.

### 6.2 The d=3 / d=4 crossing (verify step 16)

At n = 6 the residual sits in both non-trivial sectors at once (d=3, k=3; d=4, k=2), and
neither is "the first". At θ = 1 the larger one is d=4 at small σ and d=3 at large σ. The
crossing σ depends on h₁: it lies in (0.778, 0.779) at the lower end of 𝓗₁₂(σ,1) and in
(0.782, 0.783) at the upper end, so it moves over [0.7785, 0.7828]. Over the window, ε₆
varies by at most 0.533% (< 0.6%, as stated in Appendix E.2).

### 6.3 σ = 0 (verify steps 6 and 7)

At σ = 0 the shooting solution (1, h₁, c, c, …), c = (1+2h₁)/3, satisfies **every**
sector up to n = 8 for every h₁. Kingman is selected not by the recursion but by the
positivity of Λ: g₃ − 3h₂ = ∫x(4−3x)Λ(dx) vanishes only for Λ = cδ₀. For
Λ = δ₀ + mδ₁ the relative spread over (4,2) is 41/1281, 9/65, 5/21 at
m = 1/10, 1/2, 1.
