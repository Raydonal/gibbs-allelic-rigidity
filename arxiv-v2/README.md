# arxiv-v2: programs and data for the revised paper

This folder holds the programs and the certificate data for the second version of the preprint,
*Allelic partitions of Λ-coalescents given the number of alleles: sufficiency and Gibbs rigidity*,
by R. R. Albuquerque, A. M. S. Macêdo and R. Ospina, the revised version of arXiv:2611.30994
(to be posted as its version 2).

The material of the first version (v1, *Gibbs-type allelic partitions of Λ-coalescents: a rigidity
theorem*) is kept unchanged in the rest of this repository and is frozen at the git tag
[`arxiv-v1`](https://github.com/Raydonal/gibbs-allelic-rigidity/tree/arxiv-v1).

## Contents

| Path | What it is |
|---|---|
| `supplementary/certificate-n6.json` | The polynomials of the sample-size-six lemma (Lemma 6.6 and Appendix A): Q (530 monomials, total degree 18), F4, F8, F16 (15, 70, 396 monomials) and ℓ4, ℓ5, ℓ6 (keys `k4`, `k5`, `k6`; 6, 18, 75 monomials), as lists `[[i, j, k], coefficient]` meaning `coefficient · a^i b^j c^k`. Every coefficient is a positive integer. |
| `scripts/eppf_exata.py` | Shared module: the EPPF recursion of the allelic partition in exact rational arithmetic. |
| `scripts/v1_recursao_e_borda.py` | Recursion (2.4) against a brute-force first-step analysis on labelled lineages; closed forms of Theorem 4.1; R_n ≥ 2; the Bolthausen–Sznitman formula (4.7); the counterexample 3633/2554 of Section 8. |
| `scripts/v2_suficiencia.py` | Theorem 5.1 (sufficiency of K_n) and Corollary 4.3. |
| `scripts/v3_n5_minimalidade.py` | Lemma 6.3 and Proposition 6.4 (sample size five does not suffice). |
| `scripts/v4_certificado_d6.py` | Derives the Gibbs defect at sample size six, the factorisation of Lemma 6.6 and Appendix A, and checks `supplementary/certificate-n6.json` byte for byte. |
| `scripts/v5_limites_borda.py` | Lemma 7.1, Proposition 7.2 and Table 1. |
| `scripts/v6_identidade_independente.py` | A second, code-disjoint check of identity (6.3): its own recursion, 200 rational points and a full symbolic check in Q(a, b, c), reading only the supplementary file. |
| `scripts/x_pares_alternativos.py` | Optional (~12 min): the other Gibbs identities at sample size six. Supports no statement of the paper. |
| `scripts/verifica_tudo.sh` | Runs v1–v6 in order and stops at the first failure. |

The comments and messages inside the scripts are in Portuguese. All arithmetic is exact
(rational numbers and polynomials with integer coefficients); every claim is an `assert`, so a
truncated run counts as a failure.

## Running the checks

Requirements: Python 3 with sympy (tested with Python 3.10.12 and sympy 1.14.0).

```bash
cd arxiv-v2/scripts
bash verifica_tudo.sh            # about 9 minutes; ends with "Todas as verificacoes do manuscrito passaram."
bash verifica_tudo.sh --com-d3   # also compares the defect with ../../data/certificate-d3.json (version 1)
bash verifica_tudo.sh --x-pares  # also runs the optional x_pares_alternativos.py
```
