# gibbs-allelic-rigidity

Code, data and figures for *Gibbs-type allelic partitions of Λ-coalescents: a rigidity theorem*,
by R. R. Albuquerque, A. M. S. Macêdo and R. Ospina (2026, manuscript prepared for submission).

> **Revised version.** The paper has been rewritten and shortened as *Allelic partitions of
> Λ-coalescents given the number of alleles: sufficiency and Gibbs rigidity* (to be posted as
> version 2 of arXiv:2611.30994). Its programs and its certificate are in [`arxiv-v2/`](arxiv-v2/).
> Everything else in this repository belongs to the first version and is kept unchanged; it is also
> frozen at the tag [`arxiv-v1`](https://github.com/Raydonal/gibbs-allelic-rigidity/tree/arxiv-v1).
> The [project page](https://raydonal.github.io/gibbs-allelic-rigidity/) now describes the revised
> version; the page of the first version is at
> [raydonal.github.io/gibbs-allelic-rigidity/v1/](https://raydonal.github.io/gibbs-allelic-rigidity/v1/).

[Project page](https://raydonal.github.io/gibbs-allelic-rigidity/) · [Paper status](#how-to-cite) · [Licence](#licence)

## The result

Run a Λ-coalescent with mutation at rate θ/2 per lineage, under the infinitely-many-alleles model.
The allelic partition of a sample is of Gibbs type (a Chinese-restaurant seating rule that sees
each class only through its size) **only** when the genealogy is Kingman's coalescent, Λ = cδ₀.
In that case the law is the Ewens sampling formula. For σ∈(0,1) the proof uses a positivity certificate: the Gibbs defect 𝒟₆ at sample size six is written as N/D with N and D
polynomials whose coefficients are **all positive integers**. A second certificate confirms σ<0, which the paper also settles by an elementary argument at sample size four. This repository holds those
certificates, the programs that derive them along two routes sharing no code, and the programs
that reproduce every number in the paper.

## Quick start

```bash
pip install -r requirements.txt   # optional: sympy, numpy, matplotlib
make check                        # ~20 s, Python standard library only
```

`make check` verifies every number in the paper plus the signs, faces and spot checks of both
certificates. It should end with the line `All checks passed.`

Other targets:

```bash
make certificates          # ~14 + 20 min, needs sympy: derive both certificates from scratch
make simulation            # ~1 min: Monte Carlo of the coalescent against the EPPF recursion
make figures               # ~30 s, needs numpy + matplotlib
make certificate-check-R   # the certificate check again, in R (jsonlite + gmp)
```

Every run writes a log to `results/`, and the logs committed there are the reference outputs.

## Repository layout

```
certificate/   check_certificate.py/.R (signs, faces), derive_certificate.py (two symbolic routes)
data/          certificate-d3.json, certificate-d3-negative.json, SHA256SUMS
verify/        verify_paper.py: every table and exact rational in the paper (19 steps)
simulation/    simulate_allelic.py: Monte Carlo against the EPPF recursion
figures/       make_figures.py and the figures it produces
results/       reference logs and regenerated certificates
docs/          COMPUTATION.md (the computations in full) and the project page
Makefile  requirements.txt  CITATION.cff  LICENSE
```

## What to run, for what

| If you want to check… | run | needs | time |
|---|---|---|---|
| the signs of the 4000 + 5392 coefficients (the positivity half of Thms 5.10, 5.11) | `certificate/check_certificate.py` or `.R` | stdlib / R | 1 s |
| that `N/D` **is** 𝒟₆ (the elimination), as an identity of rational functions | `certificate/derive_certificate.py --branch positive` (and `negative`) | sympy | see [Tested environment](#tested-environment) |
| every table and exact rational in the paper | `verify/verify_paper.py` | stdlib | 15 s |
| that the EPPF recursion (Thm 3.2) describes the process | `simulation/simulate_allelic.py` | stdlib | 1 min |

## The certificates

`data/certificate-d3.json` (σ∈(0,1)) and `data/certificate-d3-negative.json` (σ<0, plus σ=−∞)
store `N` and `D` as `{"terms": [[[i, j, k], coefficient], ...]}`. Here `i, j, k` are the
exponents of `a, b, c`, with

| file | substitution | N | D |
|---|---|---|---|
| `certificate-d3.json` | σ = a/(1+a), θ = b, h₁ = c/(1+c) | 1520 terms, degree 32 | 2480 terms, degree 32 |
| `certificate-d3-negative.json` | σ = −a, θ = b, h₁ = c/(1+c) | 1584 terms, degree 37 | 3808 terms, degree 44 |

and 𝒟₆ = N/D exactly (constant 1). Each substitution is a bijection from (0,∞)³ onto the open
parameter box. Positive coefficients therefore give 𝒟₆ > 0 there, and the faces h₁ = 0 (c = 0)
and h₁ = 1 (c → ∞) are handled as in the proof of Theorem 5.10. SHA-256 sums are in
`data/SHA256SUMS`.

### How the identity 𝒟₆ = N/D is verified

It is not checked by sampling. `derive_certificate.py` computes 𝒟₆ symbolically twice:

* **Route 1** uses the paper's displayed equations: the EPPF recursion (eq. (17)), the rate
  dictionary (Lemma 2.1) and the sector-d=2 forward recursion (eq. (37)) for h₂, h₃, h₄, then
  the substitution (45) in the defect (44).
* **Route 2** uses none of them. It is a first-step analysis of the coalescent on *labelled*
  partitions (a given m-set of the n lineages merges at rate ∫x^{m−2}(1−x)^{n−m}Λ(dx)), with
  h₂, h₃, h₄ obtained by solving the sector-d=2 Gibbs equalities at n = 4, 5, 6 directly.

The script then asserts four things. The two routes give the same h₂, h₃, h₄ as rational
functions, and the same reduced N/D after the substitution. Every coefficient is positive and
the face conditions hold. The result equals the published data file coefficient by coefficient.
Reference runs: [`results/derive_positive.log`](results/derive_positive.log),
[`results/derive_negative.log`](results/derive_negative.log).

## Independence of the checks

Which programs share code with which:

| program | shares code with |
|---|---|
| `verify/verify_paper.py` | none (exact EPPF; reads the data files only in steps 15 and 18) |
| `certificate/check_certificate.py` | `verify_paper` (for the spot checks only) |
| `certificate/check_certificate.R` | none (R; reads the data files) |
| `certificate/derive_certificate.py` | none (sympy; route 1 and route 2 share no code with each other) |
| `simulation/simulate_allelic.py` | `verify_paper` (exact side only; the simulation itself uses closed-form merger rates, not Lemma 2.1) |
| `figures/make_figures.py` | `verify_paper`, `data/` |

A check whose output is circular in its input proves nothing. Three anchors keep the checks from
being circular (details in [`docs/COMPUTATION.md`](docs/COMPUTATION.md)):

1. **Normalisation.** Σ_λ N(λ) p(λ) = 1 holds only for a probability recursion. Five deliberate
   corruptions of the recursion are each caught (verify step 12).
2. **Two symbolic routes** for the elimination, sharing no code.
3. **Simulation against the process.** The Monte Carlo agrees with the recursion (p-values 0.07
   to 0.92) and rejects the recursion with the conversion factor deleted (χ² > 3·10⁵).

## Map from the paper to the code

Numbering is that of the current manuscript (v14).

| Paper | Produced by |
|---|---|
| Thm 3.2 (EPPF recursion, eq. (17)): normalisation, Ewens for Kingman | verify steps 1, 2, 12; `simulation/` |
| Lemma 2.1, Thm 4.3 (rate dictionary, diagonal identity) | step 11 |
| Thm 4.6 closed form of the obstruction 𝒪ₙ | step 13 (2400 exact comparisons) |
| Table 2 (two-step certificate σ₃, 𝒪₄), Cor 4.7 | steps 3, 17 |
| Table 3 (deformation C₅,₃ − 1) | steps 4, 5, 17 |
| Section 5.2 (σ = 0 mechanism) | steps 6, 7 |
| Prop 5.3, Table 4 (windows 𝓗₁₂, ε₆) | steps 8, 16 |
| Table 5 (σ solving 𝒪ₙ = 0) and Figure 5 | step 10 |
| Appendix E.2: ε₆, ε₇, ε₈ growth | step 14 (full table in `docs/COMPUTATION.md`) |
| Appendix E.2: shooting diagnostic | steps 9, 16 |
| **Thm 5.10** (σ∈(0,1)) | step 15; `certificate/` |
| **Thm 5.11** (σ<0), σ = −∞ | step 18; `certificate/` |
| Lemma 5.9, eq. (46), Cor 5.14, Cor 6.6, Appendix F, Table 6 | step 19 |
| Appendix E.1: Monte Carlo | `simulation/simulate_allelic.py` |

## What the checks establish

Four programs back the claims. They differ in what they compute and in what a pass means. The theorem rests on two things: the signs of the certificate coefficients, and the identity 𝒟₆ = N/D that the elimination produces. The other checks confirm the paper's numbers and its recursion.

### 1. `make check`: every number in the paper

* **What is computed.** `verify/verify_paper.py` runs 19 numbered steps in exact rational arithmetic (`fractions.Fraction`). It rebuilds the EPPF from the recursion of Theorem 3.2 and recomputes the paper's tables and exact rationals from it: the two-step certificate (Table 2), the deformation coefficient C₅,₃ − 1 (Table 3), the windows and residuals (Table 4), the roots of 𝒪ₙ = 0 (Table 5), the σ = 0 mechanism, and the closed forms of Lemma 5.9, Corollaries 5.14 and 6.6 and Appendix F. Step 1 checks the normalisation Σ N(λ)p(λ) = 1 for Kingman and for Beta(2−α, α) with α = 1 and 3/2, for n = 1 to 7. Step 2 checks the Ewens formula for every partition up to n = 8. Step 13 makes 2400 exact comparisons of the closed form of 𝒪ₙ with the EPPF recursion.
* **What a pass means.** The run ends with `All checks passed.` Steps 15 and 18 must also print their `N:` and `D:` lines. A missing certificate file is an error, not a skipped step.
* **What it supports.** Every number in the paper is what the stated recursion gives. Step 12 shows the normalisation check has power: five deliberate corruptions of the recursion (for example, deleting the conversion factor C(nj,i)/C(n,i), or swapping the index convention gn,k ↔ gn,n−k+1) each break it. The script cannot show that the recursion describes the process (item 4) or that 𝒟₆ = N/D (item 3).

### 2. Certificate check: signs, degrees, faces

* **What is computed.** `certificate/check_certificate.py` and the independent `check_certificate.R` (arbitrary-precision integers through `gmp`) read the two JSON files. They count the monomials, read off the degrees, assert that all 4000 + 5392 coefficients are positive, and test the faces h₁ = 0 (95 and 155 monomials free of c, all positive) and h₁ = 1 (degree 15 in c for N and D, positive leading coefficients). The Python checker also compares N/D with 𝒟₆ from the recursion at six rational points per branch. At σ = 1/2, θ = 1, h₁ = 1/2 both checkers give 112605632/1310683390625.
* **What a pass means.** Both end with `All checks passed.` and print `OK` on every line.
* **What it supports.** The positivity half of Theorems 5.10 and 5.11. It does not show that N/D is 𝒟₆ everywhere: six points do not determine a rational function of degree 32.

### 3. Two-route derivation of the certificates

* **What is computed.** `certificate/derive_certificate.py` (sympy) derives 𝒟₆ symbolically along two routes that share no code. Route 1 uses the paper's displayed equations. Route 2 is a first-step analysis of the coalescent on labelled partitions. It reads the data file only in its last step.
* **What a pass means.** The reference logs show that h₂, h₃, h₄ from the two routes differ by exactly 0, that the two reduced N/D agree coefficient by coefficient, and that all 1520 + 2480 (and 1584 + 3808) coefficients equal those of the data files. Runs take 838 s (σ∈(0,1)) and 1217 s (σ<0).
* **What it supports.** 𝒟₆ = N/D as an identity of rational functions, not an agreement at sample points. With the signs from item 2, this is the proof of Theorems 5.10 and 5.11 from the sector equations.

### 4. Monte Carlo against the process

* **What is computed.** `simulation/simulate_allelic.py` simulates the coalescent with mutation (Gillespie algorithm, closed-form merger rates, not Lemma 2.1) for n = 6, θ = 1, 10⁶ replicates and seed 20261029, for five measures Λ. It compares the frequency of each of the 11 size profiles with N(λ)p(λ) from the recursion, through a χ² test on 10 degrees of freedom.
* **What a pass means.** All p-values exceed 0.001. The reference run gives 0.075, 0.253, 0.372, 0.892 and 0.921. Against the recursion with the conversion factor deleted, χ² is between 3.2·10⁵ and 6.6·10⁵.
* **What it supports.** Theorem 3.2 describes the process, and the test would detect the error it was designed against. It does not bear on the theorem: the Gibbs defects are as small as 8.9·10⁻⁵ in relative terms (Table 4), which Monte Carlo could not separate from zero with fewer than about 10¹⁰ replicates.

## Figures

None of these is in the paper. They are produced by `figures/make_figures.py` from the data files
and the exact code (`make figures` draws all of them).

### Fig. 1. Simulation against the exact recursion

![Fig. 1. Simulation against the exact recursion](figures/fig1_simulation.png)

* **What is plotted.** Sample size n = 6, θ = 1, five measures Λ (Kingman, Bolthausen–Sznitman, Beta(1/2,3/2), δ1/2, δ₀ + δ₁). Left: the exact probability N(λ)p(λ) of each of the 11 size profiles (bars, log scale) and the frequency in 10⁶ simulated coalescents (points, ±3 s.e.). Right: z-scores (Monte Carlo − exact)/s.e.; the legend gives the χ² p-value.
* **How to read it.** Points on the bar tops, and z-scores scattered around 0 inside the grey band |z| < 2, mean agreement. A few of the 55 z-scores lie slightly outside the band.
* **What it means for the result.** The recursion of Theorem 3.2 (Appendix E.1), on which every exact computation rests, describes the coalescent with mutation.
* **Reproduce.** `make simulation`, then `make figures`; data in `results/simulation_n6.json`.

### Fig. 2. The Gibbs defect on the whole parameter box

![Fig. 2. The Gibbs defect on the whole parameter box](figures/fig2_defect.png)

* **What is plotted.** log₁₀ 𝒟₆(σ, θ, h₁) for σ and h₁ in (0,1), in three panels θ = 0.5, 1, 3, evaluated from N/D of `certificate-d3.json` on a 200 × 200 grid (colour scale clipped to [−9, 0], white contours at −8 to −1). Positive coefficients keep the floating-point evaluation free of cancellation.
* **How to read it.** Every cell has a finite colour: no sign change, no zero. The value falls with σ, from order 10⁻¹ near σ = 1 to below 10⁻⁸ at the left edge.
* **What it means for the result.** Theorem 5.10 states 𝒟₆ > 0 on this box. The picture shows its size. The proof is the sign of the coefficients, not the grid.
* **Reproduce.** `python3 figures/make_figures.py 2`; data in `data/certificate-d3.json`.

### Fig. 2b. The small-σ law

![Fig. 2b. The small-σ law](figures/fig2b_small_sigma.png)

* **What is plotted.** The ratio 𝒟₆/(σ²A₂) against σ (log–log, σ from 10⁻⁴ to 0.95) for (θ, h₁) = (0.5, 0.5), (1, 0.1), (1, 0.9), (3, 0.5). 𝒟₆ comes from the certificate, A₂(θ, h₁) from eq. (46).
* **How to read it.** A curve at height 1 means 𝒟₆ = σ²A₂. The curves are flat at 1 for small σ and rise steeply as σ approaches 1, where the σ² law no longer describes 𝒟₆.
* **What it means for the result.** 𝒟₆ vanishes at σ = 0, the Kingman stratum, to exact order σ². Verify step 19 gives 𝒟₆/(σ²A₂) − 1 = +3.4·10⁻⁴ at σ = 10⁻⁴ and +3.4·10⁻⁸ at σ = 10⁻⁸ for θ = 1, h₁ = 1/2.
* **Reproduce.** `python3 figures/make_figures.py 2`; `make check` (step 19).

### Fig. 3. The certificate coefficients

![Fig. 3. The certificate coefficients](figures/fig3_coefficients.png)

* **What is plotted.** Histograms of log₁₀ of the coefficients of N (blue) and D (orange), for `certificate-d3.json` (left, σ∈(0,1)) and `certificate-d3-negative.json` (right, σ<0). The legends give the monomial counts and the smallest coefficient.
* **How to read it.** Nothing lies at or below zero: the smallest coefficients are 96 and 768 (left) and 26264 and 5607168 (right). The shape of the histograms is incidental, and the largest coefficients reach about 10²⁰ to 10²¹.
* **What it means for the result.** All 9392 coefficients are positive, so N/D > 0 for a, b, c > 0, the positivity half of Theorems 5.10 and 5.11. The substitutions map (0,∞)³ onto the parameter box.
* **Reproduce.** `python3 figures/make_figures.py 3`; data in `data/`; signs by `certificate/check_certificate.py`.

### Fig. 4. Two exponents that must agree

![Fig. 4. Two exponents that must agree](figures/fig4_exponents.png)

* **What is plotted.** For the measures Beta(2−α, α), α from 1.02 to 1.98: the dashed line 2 − α, the index σ forced by the σ-diversity, and the solid curve σ⋆(α), the index forced by 𝒪ₙ = 0 as n → ∞. Markers are the roots σ of 𝒪ₙ = 0 at θ = 1, for n = 4, 50 and 1000.
* **How to read it.** The markers approach the solid curve as n grows. The curves separate everywhere except at α = 2, the Kingman limit.
* **What it means for the result.** A Gibbs law with σ∈(0,1) needs both exponents to hold at once, so a regularly varying Λ of index α∈(1,2) is excluded. This is the mechanism of part (A) of the classification theorem. The certificate removes the hypothesis.
* **Reproduce.** `python3 figures/make_figures.py 4`; `make check` (step 10).

### Fig. 5. What sector d = 2 alone leaves open

![Fig. 5. What sector d = 2 alone leaves open](figures/fig5_windows.png)

* **What is plotted.** Left: for θ = 1/2, 1, 3 and σ from 0.05 to 0.8, the window 𝓗₁₂(σ, θ) of h₁ for which the sector-d=2 solution is a moment sequence to order 12; at σ = 0 it is the point {1}. Right: the residual εn (worst relative spread of u over the sectors of size n) at the left endpoint: ε₆ for the three θ, ε₇ and ε₈ for θ = 1.
* **How to read it.** Left: the bands are narrow but not points. Right: every εn is positive, grows with σ and with n.
* **What it means for the result.** Sector d = 2 alone cannot exclude σ > 0: each window is non-empty (Prop. 5.3, Table 4). Sectors d ≥ 3 leave a positive residual, proved at n = 6 (Theorem 5.10); growth at n = 7, 8 is measured.
* **Reproduce.** `python3 figures/make_figures.py 5`; `make check` (steps 8, 14).

## Tested environment

Python 3.10.12, sympy 1.14.0, numpy 2.2.6, matplotlib 3.10.9, scipy 1.15.3; R 4.6.1 with jsonlite
and gmp; Linux x86-64, 4 cores, 16 GB. The symbolic derivations are single-threaded and peak at
0.6 GB of memory (14 min for σ∈(0,1), 20 min for σ<0).

## How to cite

The paper is a manuscript prepared for submission (2026); it has no DOI yet.
`CITATION.cff` carries the metadata (GitHub's "Cite this repository" reads it).

```bibtex
@unpublished{AlbuquerqueMacedoOspina2026,
  author = {Albuquerque, Roberta R. and Mac{\^e}do, Ant{\^o}nio M. S. and Ospina, Raydonal},
  title  = {Gibbs-type allelic partitions of {$\Lambda$}-coalescents: a rigidity theorem},
  year   = {2026},
  note   = {Manuscript}
}
```

## Licence

Code: MIT. Data (`data/`): CC BY 4.0. See `LICENSE` and `CITATION.cff`.
