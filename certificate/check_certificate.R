#!/usr/bin/env Rscript
# Check the positivity certificates of Theorems 5.10 and 5.11 in R, exactly (package gmp).
#
#     Rscript certificate/check_certificate.R          # a few seconds
#
# Shares no code with the Python programs: it reads the two data files, checks that every
# coefficient is a positive integer (as an arbitrary-precision integer, not a double),
# that the counts and degrees are those stated in the paper, and the two face conditions.
# It also evaluates N/D exactly at the point (a, b, c) = (1, 1, 1), i.e.
# sigma = 1/2, theta = 1, h1 = 1/2, and prints the rational value, which can be compared
# with Def_6 at that point from any implementation of the EPPF recursion
# (verify/verify_paper.py gives the same value: see results/check_certificate_R.log).
suppressPackageStartupMessages({ library(jsonlite); library(gmp) })

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
root <- dirname(here)

check <- function(fname, expect) {
  # quote every JSON integer first: jsonlite would pass coefficients above 2^53 through a
  # double and lose digits, so they must reach gmp as strings
  txt <- paste(readLines(file.path(root, "data", fname), warn = FALSE), collapse = "")
  txt <- gsub("(?<=[\\[,])\\s*(-?[0-9]+)\\s*(?=[\\],])", "\"\\1\"", txt, perl = TRUE)
  cert <- fromJSON(txt, simplifyVector = FALSE)
  cat("\n", fname, "\n", sep = "")
  out <- list()
  for (nm in c("N", "D")) {
    terms <- cert[[nm]]$terms
    e <- t(sapply(terms, function(t) as.integer(unlist(t[[1]]))))
    co <- as.bigz(sapply(terms, function(t) as.character(t[[2]])))
    stopifnot(all(co > 0))
    deg <- max(rowSums(e))
    stopifnot(nrow(e) == expect[[nm]][1], deg == expect[[nm]][2])
    cat(sprintf("   %s: %d monomials, total degree %d, smallest coefficient %s, all positive   OK\n",
                nm, nrow(e), deg, as.character(min(co))))
    out[[nm]] <- list(e = e, co = co)
  }
  n0 <- sum(out$N$e[, 3] == 0); d0 <- sum(out$D$e[, 3] == 0)
  cN <- max(out$N$e[, 3]); cD <- max(out$D$e[, 3])
  stopifnot(n0 > 0, d0 > 0, cN == cD)
  cat(sprintf("   face h1=0: %d and %d monomials free of c; face h1=1: degree %d in c for both   OK\n",
              n0, d0, cN))
  ev <- function(P) sum(P$co)          # value at a = b = c = 1
  k <- as.bigq(if (is.null(cert$constant)) "1" else cert$constant)
  val <- k * as.bigq(ev(out$N)) / as.bigq(ev(out$D))
  cat("   k*N/D at (a,b,c) = (1,1,1):", as.character(val), "\n")
  invisible(val)
}

check("certificate-d3.json", list(N = c(1520, 32), D = c(2480, 32)))
check("certificate-d3-negative.json", list(N = c(1584, 37), D = c(3808, 44)))
cat("\nAll checks passed.\n")
