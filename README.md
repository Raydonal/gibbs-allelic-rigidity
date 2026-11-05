# gibbs-allelic-rigidity

Code, data and figures for *Gibbs-type allelic partitions of Λ-coalescents: a rigidity theorem*,
by R. R. Albuquerque, A. M. S. Macêdo and R. Ospina (2026, manuscript submitted to The Annals of Applied Probability).

[Project page](https://raydonal.github.io/gibbs-allelic-rigidity/) · [Paper status](#how-to-cite) · [Licence](#licence)

## The result

Run a Λ-coalescent with mutation at rate θ/2 per lineage, under the infinitely-many-alleles model.
The allelic partition of a sample is of Gibbs type (a Chinese-restaurant seating rule that sees
each class only through its size) **only** when the genealogy is Kingman's coalescent, Λ = cδ₀.
In that case the law is the Ewens sampling formula. For indices σ∈(0,1) and σ<0 the proof uses a
positivity certificate: the Gibbs defect 𝒟₆ at sample size six is written as N/D with N and D
polynomials whose coefficients are **all positive integers**. This repository holds those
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

## Figures

None of these is in the paper. They are produced by `figures/make_figures.py` from the data files
and the exact code.

| | |
|---|---|
| ![Fig. 1](figures/fig1_simulation.png) | **Fig. 1.** Monte Carlo (10⁶ replicates per model) against the exact law N(λ)p(λ) of the allelic partition of six individuals, for five measures Λ. |
| ![Fig. 2](figures/fig2_defect.png) | **Fig. 2.** log₁₀ 𝒟₆ over the whole box, evaluated from the certificate (stable in floating point because every coefficient is positive). The defect vanishes only as σ → 0. |
| ![Fig. 2b](figures/fig2b_small_sigma.png) | **Fig. 2b.** 𝒟₆/(σ²A₂) → 1 as σ → 0: the σ² law of eq. (46). |
| ![Fig. 3](figures/fig3_coefficients.png) | **Fig. 3.** The coefficients of N and D, all positive integers. |
| ![Fig. 4](figures/fig4_exponents.png) | **Fig. 4.** σ⋆(α) from the obstruction against 2 − α from the σ-diversity, with the finite-n roots of 𝒪ₙ = 0. |
| ![Fig. 5](figures/fig5_windows.png) | **Fig. 5.** Sector d=2 alone leaves a window of h₁ at every σ > 0 (left). The sectors d ≥ 3 do not: the residual is positive and grows with n (right). |

## Tested environment

Python 3.10.12, sympy 1.14.0, numpy 2.2.6, matplotlib 3.10.9, scipy 1.15.3; R 4.6.1 with jsonlite
and gmp; Linux x86-64, 4 cores, 16 GB. The symbolic derivations are single-threaded and peak at
0.6 GB of memory (14 min for σ∈(0,1), 20 min for σ<0).

## How to cite

The paper is a manuscript submitted to The Annals of Applied Probability (2026); it has no DOI yet.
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
