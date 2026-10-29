#!/usr/bin/env python3
"""
Check the two positivity certificates as data, with the standard library only (~1 s).

    python3 certificate/check_certificate.py

This is the referee's entry point to Theorems 5.10 and 5.11.  It does three things.

  1. SIGNS.  Every coefficient of N and D in data/certificate-d3.json and
     data/certificate-d3-negative.json is a positive integer; the counts and degrees are
     those stated in the paper.  This is the whole of the positivity argument on the open
     box (a, b, c > 0).
  2. FACES.  At h1 = 0 (c = 0) N and D keep positive monomials; at h1 = 1 (c -> oo) N and
     D have equal degree in c, so N/D tends to the ratio of their leading coefficients,
     which are polynomials in (a, b) with positive coefficients.
  3. SPOT CHECKS.  N/D is compared, in exact rational arithmetic, with Def_6 computed from
     the EPPF recursion (verify/verify_paper.py) at rational points, and at the faces.

Step 3 is a consistency check, not the proof of the identity Def_6 = N/D: that identity
is established symbolically, along two routes sharing no code, by
certificate/derive_certificate.py (sympy, 14 and 20 min).
"""
import json, os, sys, random
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "verify"))
import verify_paper as V

def load(fname):
    return json.load(open(os.path.join(ROOT, "data", fname)))

def ev(terms, A, B, C):
    return sum(F(co) * A**i * B**j * C**k for (i, j, k), co in terms)

def check(fname, expect, to_abc, label, sig_of):
    cert = load(fname)
    print(f"\n{fname}  ({label})")
    for nm in ("N", "D"):
        terms = cert[nm]["terms"]
        assert all(isinstance(co, int) and co > 0 for _, co in terms), (nm, "non-positive coefficient")
        deg = max(sum(e) for e, _ in terms)
        assert (len(terms), deg) == expect[nm], (nm, len(terms), deg)
        print(f"   {nm}: {len(terms)} monomials, total degree {deg}, "
              f"smallest coefficient {min(co for _, co in terms)}, all positive   OK")
    N, D = cert["N"]["terms"], cert["D"]["terms"]
    n0 = sum(1 for e, _ in N if e[2] == 0); d0 = sum(1 for e, _ in D if e[2] == 0)
    assert n0 and d0
    cN = max(e[2] for e, _ in N); cD = max(e[2] for e, _ in D)
    assert cN == cD
    print(f"   face h1=0: {n0} and {d0} monomials free of c, all positive   OK")
    print(f"   face h1=1: degree {cN} in c for both N and D, positive leading coefficients   OK")
    k = F(cert.get("constant", "1"))
    rng = random.Random(1)
    pts = [(F(1, 2), F(1), F(1, 3)), (F(1, 10), F(1, 2), F(9, 10)), (F(9, 10), F(3), F(1, 2))]
    pts += [(F(rng.randint(1, 19), 20), F(rng.randint(1, 30), 10), F(rng.randint(1, 19), 20))
            for _ in range(3)]
    pts = [(sig_of(s), th, z) for s, th, z in pts]
    for s, th, z in pts:
        a, b, c = to_abc(s, th, z)
        d6 = V.def6_any(s, th, z)
        assert d6 == k * ev(N, a, b, c) / ev(D, a, b, c), (s, th, z)
        assert d6 > 0
    print(f"   N/D = Def_6 from the EPPF recursion at {len(pts)} rational points (exact)   OK")
    for z in (F(0), F(1)):
        for s, th in ((pts[0][0], F(1)), (pts[2][0], F(1, 2))):
            assert V.def6_any(s, th, z) > 0
    print("   Def_6 > 0 on both faces at the sample points   OK")

def main():
    check("certificate-d3.json", {"N": (1520, 32), "D": (2480, 32)},
          lambda s, th, z: (s / (1 - s), th, z / (1 - z)), "0 < sigma < 1, Theorem 5.10",
          lambda u: u)
    check("certificate-d3-negative.json", {"N": (1584, 37), "D": (3808, 44)},
          lambda s, th, z: (-s, th, z / (1 - z)), "sigma < 0, Theorem 5.11",
          lambda u: -4 * u)                       # sample sigma in (-4, 0)
    print("\nAll checks passed.")

if __name__ == "__main__":
    main()
