#!/usr/bin/env python3
"""
Derive the positivity certificates of Theorems 5.10 and 5.11 (sector d = 3 at n = 6)
from scratch, along two routes that share no code, and compare them EXACTLY.

    python3 certificate/derive_certificate.py --branch positive   # sigma in (0,1), ~10 min
    python3 certificate/derive_certificate.py --branch negative   # sigma < 0 and -inf, ~20 min

The quantity is the Gibbs defect of eq. (def6),

    Def_6(sigma, theta, h1) = u(3,2,1) - u(2,2,2),   u(lam) = p^6_3(lam) / prod_j (1-sigma)_{lam_j - 1},

with h0 = 1 and h2, h3, h4 fixed by the sector d = 2 at n = 4, 5, 6.

ROUTE 1  uses the paper's displayed equations only: the EPPF recursion (eq:eppf-rec),
         the rate dictionary (lem:dictionary) and the sector-d=2 forward recursion
         (eq:forward) for h2, h3, h4.
ROUTE 2  uses none of them.  It is a first-step analysis of the coalescent with
         mutation on LABELLED partitions: a singleton lineage mutates at rate r = theta/2;
         a given set of m of the n lineages merges at rate
         phi_{n,m} = int x^{m-2} (1-x)^{n-m} Lambda(dx), expanded in the moments h_j.
         h2, h3, h4 are found by solving the sector-d=2 equalities
         u(3,1^{N-3}) = u(2,2,1^{N-4}), N = 4, 5, 6, for the newest moment.

What is checked, all in exact arithmetic over Q(sigma, theta, h1):
  (1) the two routes give the same h2, h3, h4 and the same Def_6, as rational functions
      (their difference cancels to 0: an identity, not an agreement at sample points);
  (2) after the substitution of eq. (cert-sub) the reduced numerator N and denominator D
      have only positive integer coefficients, and the overall constant is positive;
  (3) the faces h1 = 0 (c = 0) and h1 = 1 (c -> oo) as in the proof of the theorem;
  (4) h2, h3, h4 are positive-coefficient quotients of equal degree in c, which is what
      makes Def_6 well defined and continuous up to both faces;
  (5) N and D coincide, coefficient by coefficient, with the published data file
      data/certificate-d3.json (or data/certificate-d3-negative.json).
The regenerated certificate is written to results/ and never overwrites data/.

Requires sympy (tested with 1.14).
"""
import argparse, json, os, sys, time
import sympy as sp
from sympy import Rational as Q, binomial as C
from functools import lru_cache

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
t0 = time.time()
def say(*x):
    print(*x, "  [%.0fs]" % (time.time() - t0)); sys.stdout.flush()

sig, th, h1 = sp.symbols('sigma theta h1')
H2, H3, H4 = sp.symbols('h2 h3 h4')
a, b, c = sp.symbols('a b c', positive=True)
r = th / 2

def rf(x, m):
    out = sp.Integer(1)
    for t in range(m): out *= (x + t)
    return out

# ----------------------------------------------------------------- ROUTE 1
def route1():
    h = {0: sp.Integer(1), 1: h1, 2: H2, 3: H3, 4: H4}
    def g(n):      return sum((j + 1) * h[j] for j in range(0, n - 1))          # eq:gn-h
    def gnk(n, k): return C(n, k - 1) * sum((-1)**i * C(n - k - 1, i) * h[k - 1 + i]
                                            for i in range(0, n - k))          # eq:gnk-h
    def rho(n):    return g(n) + n * r
    @lru_cache(maxsize=None)
    def p(lam):                                                                # eq:eppf-rec
        lam = tuple(sorted(lam, reverse=True)); n = sum(lam); k = len(lam)
        if n == 1: return sp.Integer(1)
        tot = 0
        for j in range(k):
            if lam[j] == 1: tot += (r / rho(n)) * p(tuple(lam[:j] + lam[j+1:]))
        for i in range(1, n):
            gi = gnk(n, n - i)
            inner = 0
            for j in range(k):
                if lam[j] > i:
                    new = list(lam); new[j] -= i
                    inner += Q(lam[j] - i, n - i) * Q(int(C(lam[j], i)), int(C(n, i))) \
                             * p(tuple(new))
            tot += (gi / rho(n)) * inner
        return sp.together(tot)
    def u(lam):
        d = sp.Integer(1)
        for x in lam: d *= rf(1 - sig, x - 1)
        return p(tuple(lam)) / d
    hh = {0: sp.Integer(1), 1: h1}                                             # eq:forward
    for n in (3, 4, 5):
        gn  = sum((j + 1) * hh[j] for j in range(0, n - 1))
        gn1 = sum((j + 1) * hh[j] for j in range(0, n - 2))
        rh = gn + n * r; P = (n - 1) - sig * (n - 2)
        A = (1 - sig) * (2 - sig) * (gn1 * rh / sp.Integer(n - 2) - r * gn)
        B = P * (1 - sig) * (n - 1) * rh
        Cc = P * ((1 + sig) * gn + (1 - sig) * (n - 1) * rh)
        hh[n - 1] = sp.together((A + B * hh[n - 2]) / Cc)
    D6 = sp.together((u((3, 2, 1)) - u((2, 2, 2))).subs({H2: hh[2], H3: hh[3], H4: hh[4]}))
    return D6, {H2: hh[2], H3: hh[3], H4: hh[4]}

# ----------------------------------------------------------------- ROUTE 2
def route2(weight):
    """weight(m) = per-class factor of a class of size m; Gibbs <=> p / prod weight
    depends on (n, k) only."""
    hs = {0: sp.Integer(1), 1: h1, 2: H2, 3: H3, 4: H4}
    def phi(n, m):        # int x^{m-2} (1-x)^{n-m} Lambda(dx), via x = 1 - (1-x)
        return sum((-1)**i * C(m - 2, i) * hs[n - m + i] for i in range(m - 1))
    def tot_rate(n):      # sum_{m>=2} C(n,m) phi(n,m)
        return sum(C(n, m) * phi(n, m) for m in range(2, n + 1))
    @lru_cache(maxsize=None)
    def p(lam):           # first-step analysis on a labelled partition with block sizes lam
        lam = tuple(sorted(lam, reverse=True)); n = sum(lam); k = len(lam)
        if n == 1: return sp.Integer(1)
        out = 0
        for j in range(k):
            if lam[j] == 1: out += r * p(lam[:j] + lam[j+1:])
        for m in range(2, n + 1):
            for j in range(k):
                if lam[j] >= m:
                    new = list(lam); new[j] -= m - 1
                    out += C(lam[j], m) * phi(n, m) * p(tuple(new))
        return sp.together(out / (n * r + tot_rate(n)))
    def u(lam):
        d = sp.Integer(1)
        for x in lam: d *= weight(x)
        return p(tuple(lam)) / d
    sol = {}
    for N, H in ((4, H2), (5, H3), (6, H4)):
        k = N - 2
        eq = sp.together((u((3,) + (1,) * (k - 1)) - u((2, 2) + (1,) * (k - 2))).subs(sol))
        num = sp.numer(eq)
        assert sp.Poly(num, H).degree() == 1, ("d=2 equality not affine in", H)
        sol[H] = sp.together(sp.solve(num, H)[0])
        sol = {k_: sp.together(v.subs(sol)) for k_, v in sol.items()}
    D6 = sp.together((u((3, 2, 1)) - u((2, 2, 2))).subs(sol))
    return D6, sol

# ----------------------------------------------------------------- helpers
def to_polys(expr, gens):
    """expr = k * N / D with N, D primitive integer polynomials, positive leading terms."""
    num, den = sp.fraction(sp.cancel(sp.together(expr)))
    pn = sp.Poly(sp.expand(num), *gens); pd = sp.Poly(sp.expand(den), *gens)
    cn, pn = pn.primitive(); cd, pd = pd.primitive()
    if pn.LC() < 0: pn = -pn; cn = -cn
    if pd.LC() < 0: pd = -pd; cd = -cd
    return pn, pd, sp.Rational(cn, cd)

def signs(P): return (sum(1 for x in P.coeffs() if x > 0), sum(1 for x in P.coeffs() if x < 0))

def dump(P): return [[list(m), int(co)] for m, co in zip(P.monoms(), P.coeffs())]

def compare_with_data(pn, pd, fname):
    path = os.path.join(ROOT, "data", fname)
    cert = json.load(open(path))
    for nm, P in (("N", pn), ("D", pd)):
        mine = {tuple(int(x) for x in m): int(co) for m, co in zip(P.monoms(), P.coeffs())}
        theirs = {tuple(e): int(co) for e, co in cert[nm]["terms"]}
        assert mine == theirs, (nm, "differs from", fname)
        say("   %s: all %d coefficients identical to data/%s   OK" % (nm, len(theirs), fname))

def certify(D6_1, D6_2, sols, sub, gens, label):
    say("comparing the two routes as rational functions ...")
    sol1, sol2 = sols
    for H in (H2, H3, H4):
        assert sp.cancel(sp.together(sol1[H] - sol2[H])) == 0, ("%s differs between routes" % H)
    say("   h2, h3, h4: route 1 - route 2 cancels to 0   OK")
    # Def_6 is compared after the substitution, which is a bijection onto the box, so
    # equal reduced forms k*N/D are the same identity as route 1 = route 2 in Q(sigma,
    # theta, h1); cancelling the difference before substituting is ~10x slower.
    pn, pd, k = to_polys(D6_1.subs(sub), gens)
    pn2, pd2, k2 = to_polys(D6_2.subs(sub), gens)
    assert pn2 == pn and pd2 == pd and k2 == k, "Def_6 differs between routes"
    say("   Def_6:      both routes give the same reduced k*N/D, coefficient by coefficient   OK")
    assert k > 0, "overall constant not positive"
    say("N: %d monomials, total degree %d, smallest coefficient %d, signs (+,-) = %s"
        % (len(pn.terms()), pn.total_degree(), min(pn.coeffs()), signs(pn)))
    say("D: %d monomials, total degree %d, smallest coefficient %d, signs (+,-) = %s"
        % (len(pd.terms()), pd.total_degree(), min(pd.coeffs()), signs(pd)))
    say("   Def_6 = %s * N/D" % k)
    assert signs(pn)[1] == 0 and signs(pd)[1] == 0, "a coefficient is not positive"
    say("   all coefficients positive  =>  Def_6 > 0 on the open box (%s)   OK" % label)
    # faces
    n0 = sp.Poly(pn.as_expr().subs(c, 0), *gens[:2]); d0 = sp.Poly(pd.as_expr().subs(c, 0), *gens[:2])
    assert n0.terms() and d0.terms() and signs(n0)[1] == 0 and signs(d0)[1] == 0
    say("   face h1=0: c=0 leaves %d and %d monomials, all positive   OK"
        % (len(n0.terms()), len(d0.terms())))
    pnc = sp.Poly(pn.as_expr(), c); pdc = sp.Poly(pd.as_expr(), c)
    assert pnc.degree() == pdc.degree()
    lcn = sp.Poly(pnc.LC(), *gens[:2]); lcd = sp.Poly(pdc.LC(), *gens[:2])
    assert signs(lcn)[1] == 0 and signs(lcd)[1] == 0
    say("   face h1=1: N, D of equal degree %d in c, leading coefficients positive   OK"
        % pnc.degree())
    for H in (H2, H3, H4):
        qn, qd, kq = to_polys(sol1[H].subs(sub), gens)
        assert kq > 0 and signs(qn)[1] == 0 and signs(qd)[1] == 0
        assert sp.Poly(qn.as_expr(), c).degree() == sp.Poly(qd.as_expr(), c).degree()
    say("   h2, h3, h4: positive-coefficient quotients, equal degree in c   OK")
    return pn, pd, k

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--branch", choices=["positive", "negative"], required=True)
    args = ap.parse_args()
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)

    say("route 1 (eq:eppf-rec + lem:dictionary + eq:forward) ...")
    D6_1, sol1 = route1()
    say("route 2 (labelled first-step analysis, sector d=2 solved directly) ...")
    D6_2, sol2 = route2(lambda m: rf(1 - sig, m - 1))

    if args.branch == "positive":
        sub = {sig: a / (1 + a), th: b, h1: c / (1 + c)}
        pn, pd, k = certify(D6_1, D6_2, (sol1, sol2), sub, (a, b, c), "0 < sigma < 1")
        compare_with_data(pn, pd, "certificate-d3.json")
        out = {"variables": "sigma=a/(1+a), theta=b, h1=c/(1+c); Def_6 = constant * N/D",
               "constant": str(k)}
        fname = "certificate-d3.regenerated.json"
    else:
        sub = {sig: -a, th: b, h1: c / (1 + c)}
        pn, pd, k = certify(D6_1, D6_2, (sol1, sol2), sub, (a, b, c), "sigma < 0")
        compare_with_data(pn, pd, "certificate-d3-negative.json")
        out = {"variables": "sigma=-a, theta=b, h1=c/(1+c); Def_6 = constant * N/D",
               "constant": str(k)}
        say("sigma = -infinity: route 2 with per-class factor 1 ...")
        D6i, soli = route2(lambda m: sp.Integer(1))
        qn, qd, ki = to_polys(D6i.subs({th: b, h1: c / (1 + c)}), (b, c))
        inf_ok = signs(qn)[1] == 0 and signs(qd)[1] == 0 and ki > 0
        say("   N_inf: %d monomials, D_inf: %d monomials, all positive: %s"
            % (len(qn.terms()), len(qd.terms()), inf_ok))
        assert inf_ok
        out["sigma_minus_infinity"] = {"variables": "theta=b, h1=c/(1+c)", "constant": str(ki),
                                       "N": dump(qn), "D": dump(qd), "all_positive": True}
        fname = "certificate-d3-negative.regenerated.json"
    for nm, P in (("N", pn), ("D", pd)):
        out[nm] = {"terms": dump(P), "nterms": len(P.terms()), "total_degree": P.total_degree(),
                   "min_coeff": int(min(P.coeffs())), "all_positive": True}
    path = os.path.join(ROOT, "results", fname)
    json.dump(out, open(path, "w"))
    say("wrote results/%s" % fname)
    print("\nAll checks passed.")

if __name__ == "__main__":
    main()
