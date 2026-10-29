# Reproduce the computations of
#   Albuquerque, Macedo & Ospina, Gibbs-type allelic partitions of Lambda-coalescents:
#   a rigidity theorem.
PY ?= python3

.PHONY: check verify certificate-check certificate-check-R certificates simulation figures all

check: verify certificate-check            ## standard library only, ~20 s

verify:                                    ## every number in the paper (19 steps)
	$(PY) verify/verify_paper.py | tee results/verify_paper.log

certificate-check:                         ## signs, faces, spot checks of the two data files
	$(PY) certificate/check_certificate.py | tee results/check_certificate.log

certificate-check-R:                       ## the same in R (jsonlite, gmp)
	Rscript certificate/check_certificate.R

certificates:                              ## sympy; derive both certificates along two routes
	$(PY) certificate/derive_certificate.py --branch positive | tee results/derive_positive.log
	$(PY) certificate/derive_certificate.py --branch negative | tee results/derive_negative.log

simulation:                                ## Monte Carlo vs the EPPF recursion, ~1 min
	$(PY) simulation/simulate_allelic.py --reps 1000000 | tee results/simulation_n6.log

figures:                                   ## numpy + matplotlib, ~30 s
	$(PY) figures/make_figures.py

all: check certificate-check-R certificates simulation figures
