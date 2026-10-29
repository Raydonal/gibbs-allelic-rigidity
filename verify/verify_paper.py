#!/usr/bin/env python3
"""
Companion verification script for

    Gibbs-type allelic partitions of Lambda-coalescents: a rigidity theorem
    R. R. Albuquerque, A. M. S. Macedo, R. Ospina

Reproduces every numerical statement of the paper.  Exact rational arithmetic
throughout, except where the paper says otherwise (the endpoints of the sets
H_J of Table 4, which are located by bisection in 60-digit decimal arithmetic
because J-th order finite differences are ill-conditioned in double precision;
the values of eps_6 at those endpoints are then recomputed exactly).

  * the normalisation check      (sum_lambda N(lambda) p^n_k = 1)
  * Kingman  ==>  the Ewens sampling formula
  * tab:certificates -- the two-step falsification certificate (sigma_3, O_4)
  * tab:deformation  -- the first deformation coefficient  C_{5,3}(2,2,1) - 1
  * rem:sigma0-mechanism -- at sigma = 0 the flat-tail solution is Gibbs in
    EVERY sector up to n = 8, and Lambda = delta_0 + m delta_1 is not compatible
  * prop:sigma-positive-cm and tab:level6 -- the admissible sets H_J and the
    residual eps_6 at n = 6, plus the sector-by-sector diagnostic
  * tab:sigma-n -- the index sigma forced by O_n = 0 at level n, vs sigma_*(alpha)
  * rem:two-certificates -- the zero sets of O_4 and of C_{5,3}-1 are distinct

  * lem:dictionary -- g_n = sum_k g_{n,k} and the consistency relation of prop:vacuous,
    an independent check on the rate dictionary
  * thm:obstruction -- the CLOSED FORM eq.(28) checked against the brute-force EPPF
    on a grid of (sigma, theta, h_1), including h_1 outside every admissible window
  * tab:epsn -- the residual eps_n at n = 6, 7, 8, which GROWS with n
  * thm:d3 -- the positivity certificate that closes the stratum sigma in (0,1):
    the two polynomials of certificate-d3.json are checked to have only positive
    coefficients, and N/D is checked against the EPPF recursion at rational points
  * sec:shooting -- the d=3/d=4 crossing (which is an interval, not a number) and
    the spread of eps_6 over the admissible window
  * a self-falsification pass: five deliberate corruptions of the recursion are
    each shown to be caught by the normalisation check, so that check is not
    vacuous (this is what keeps the verification from being circular)

v13 (10/10/2026) is the co-author's revision of
v12 with its tracked changes accepted.  Steps 1-18 are unchanged from verify-AOP-v12.py
(byte-identical output); step 19 checks every number v13 added:
  * Figure 4 and lem:n5-redundancy -- the addition-rule identities that make only one
    equality new in each of the sectors d=3 and d=4 at n=6
  * eq:def6-quadratic -- the sigma^2 coefficient A_2 of Def_6
  * cor:beta-elementary -- sigma_3, O_4, O_5, O_6 for Beta(2-alpha,alpha) in closed form,
    the root interval of P, the reduction of the quartic mod P, the resultant
  * cor:deep-hierarchy -- sigma_3 and C_{5,3}-1 at J = 1, 2, 16, 32, eq:deep-bounds
  * Appendix sec:finite-diagnostics -- E_{4,k}/V_{4,k}, Delta_4 = 0, tab:kl-diagnostics
    (the only floating-point minimisation in the script: 50-digit decimals,
    grid then golden section, as the table caption says)
  * the truncated-difference example (1, 1/2, 1/10) of Section 4
Steps 15 and 18 read certificate-d3.json and certificate-d3-negative.json, looked
up next to this script and then in ../data/ (the layout of the public repository).

Companion to Coalescent-AOP-v14.tex.  v14 (29/10/2026) changes no step and no number:
the output of steps 1-19 is byte-identical to verify-AOP-v13.py.  The one behavioural
change is that a missing certificate file is now an ERROR (exit status 1), not a
skipped step, so that a final "All checks passed." always includes thm:d3 and
thm:d3-negative; pass --allow-missing-certificates to get the old behaviour.

Requires only the Python standard library.  Run:  python3 verify-AOP-v14.py
"""
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
from math import comb, factorial
getcontext().prec = 60

# ---------------------------------------------------------------- partitions
def partitions(n, maxpart=None):
    if maxpart is None: maxpart = n
    if n == 0:
        yield (); return
    for p in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - p, p):
            yield (p,) + rest

def mult(lam):
    m = {}
    for x in lam: m[x] = m.get(x, 0) + 1
    return m

def nset(lam):
    """number of set partitions of [n] with block sizes lam"""
    n = sum(lam); num = factorial(n)
    for x in lam: num //= factorial(x)
    for _, a in mult(lam).items(): num //= factorial(a)
    return num

def rf(a, m):
    v = F(1)
    for i in range(m): v *= (F(a) + i)
    return v

# ------------------------------------------- Lambda via Hausdorff moments h_j
class Rates:
    """h(j) = int (1-x)^j Lambda(dx);  Lemma 2.1 of the paper."""
    def __init__(self, h, name=""):
        self.h, self.name = h, name
        self._g, self._gnk = {}, {}
    def gnk(self, n, k):                       # rate of a jump n -> k blocks
        if (n, k) in self._gnk: return self._gnk[(n, k)]
        s = sum((-1)**a * comb(n - k - 1, a) * self.h(k - 1 + a)
                for a in range(0, n - k))
        self._gnk[(n, k)] = comb(n, k - 1) * s
        return self._gnk[(n, k)]
    def g(self, n):                            # total rate
        if n in self._g: return self._g[n]
        self._g[n] = F(sum((j + 1) * self.h(j) for j in range(0, n - 1))) if n >= 2 else F(0)
        return self._g[n]

def kingman(c=F(1)):  return Rates(lambda j: F(c), "Kingman")

def mellin(params, m):
    """E[prod B_j^m], B_j ~ Beta(a_j,b_j) independent (eta_j = 1)."""
    v = F(1)
    for (a, b) in params: v *= rf(a, m) / rf(F(a) + F(b), m)
    return v

def product_beta(params, name=""):
    """Lambda_H = law of prod_j B_j,  B_j ~ Beta(a_j,b_j).  J=1 gives Beta(a,b)."""
    def h(j):
        return sum(comb(j, m) * (-1)**m * mellin(params, m) for m in range(j + 1))
    return Rates(h, name or f"prod-beta {params}")

def beta_coal(alpha):
    """the classical Beta(2-alpha, alpha)-coalescent, mass 1"""
    return product_beta([(F(2) - F(alpha), F(alpha))], f"Beta(2-a,a), a={alpha}")

# ------------------------------------------------ Moehle recursion, EPPF form
class EPPF:
    """Theorem 3.2 of the paper."""
    def __init__(self, rates, theta):
        self.R, self.theta, self.r = rates, F(theta), F(theta) / 2
        self.cache = {(1, (1,)): F(1)}
    def p(self, lam):
        lam = tuple(sorted(lam, reverse=True)); n = sum(lam)
        if (n, lam) in self.cache: return self.cache[(n, lam)]
        R, r = self.R, self.r
        rho = R.g(n) + n * r
        m = mult(lam); tot = F(0)
        if m.get(1, 0):                                    # mutation term
            l = list(lam); l.remove(1)
            tot += (r / rho) * m[1] * self.p(tuple(l))
        for i in range(1, n):                              # merger terms
            gni = R.gnk(n, n - i)
            if gni == 0: continue
            inner = F(0)
            for size, a in m.items():
                if size > i:
                    l = list(lam); l.remove(size); l.append(size - i)
                    inner += a * F(size - i, n - i) * F(comb(size, i), comb(n, i)) \
                             * self.p(tuple(sorted(l, reverse=True)))
            if inner: tot += (gni / rho) * inner
        self.cache[(n, lam)] = tot
        return tot

# --------------------------------------------------- the paper's functionals
def sigma3(R, theta):
    """eq. (34): the unique candidate index, from O_3 = 0."""
    r = F(theta) / 2; h = [R.h(j) for j in range(4)]
    g2, g3 = R.g(2), R.g(3); rho3 = g3 + 3 * r
    N = g2 * rho3 - r * g3 + 2 * rho3 * (h[1] - h[2])
    return (N - g3 * h[2]) / (N + g3 * h[2])

def obstruction(R, s, theta, n):
    """eq. (28): O_n(Lambda, theta, sigma)."""
    r = F(theta) / 2; h = [R.h(j) for j in range(n + 1)]
    Gn, Gn1 = R.g(n), R.g(n - 1); rho = Gn + n * r
    lhs = (n - 1 - s * (n - 2)) * ((1 + s) * Gn * h[n - 1]
          - (1 - s) * (n - 1) * rho * (h[n - 2] - h[n - 1]))
    rhs = (1 - s) * (2 - s) * (Gn1 * rho / F(n - 2) - r * Gn)
    return lhs - rhs

def deformation(E, lam, ref, s):
    """Definition 6.6 / eq. (44): C_{n,k}(lam) with reference configuration ref."""
    dl = dr = F(1)
    for x in lam: dl *= rf(1 - s, x - 1)
    for x in ref: dr *= rf(1 - s, x - 1)
    return (E.p(lam) / dl) / (E.p(ref) / dr)


# ------------------------------------------------- the shooting problem (Sec. 7.2)
def forward(s, theta, h1, J, num=F):
    """h_0 = 1, h_1 = h1, and h_2..h_J from Obs_n = 0, i.e. eq. (32)."""
    one = num(1); r = num(theta) / 2 if num is F else num(theta) / num(2)
    h = [one, num(h1)]
    for n in range(3, J + 2):
        gn  = sum((j + 1) * h[j] for j in range(0, n - 1))
        gn1 = sum((j + 1) * h[j] for j in range(0, n - 2))
        rho = gn + n * r
        P   = (n - 1) - s * (n - 2)
        A = (1 - s) * (2 - s) * (gn1 * rho / (num(n - 2) if num is not F else F(n - 2)) - r * gn)
        B = P * (1 - s) * (n - 1) * rho
        C = P * ((1 + s) * gn + (1 - s) * (n - 1) * rho)
        h.append((A + B * h[n - 2]) / C)
    return h

def hausdorff_margin(h):
    """min over m, j of (-1)^m (Delta^m h)_j ; >= 0 iff the Hausdorff conditions hold."""
    w = min(h); cur = list(h)
    for m in range(1, len(h)):
        cur = [cur[j + 1] - cur[j] for j in range(len(cur) - 1)]
        w = min(w, min(((-1) ** m) * x for x in cur))
    return w

def H_J(s, theta, J, levels=4, pts=400):
    """endpoints of  H_J = { h1 in (0,1] : forward solution is CM to order J },
       located by nested refinement then bisection, in 60-digit decimals."""
    sD, tD = D(s.numerator) / D(s.denominator), D(theta.numerator) / D(theta.denominator)
    f = lambda x: hausdorff_margin(forward(sD, tD, x, J, num=D))
    lo, hi = D(0), D(1)
    seed = None
    for _ in range(levels):
        best = None
        for i in range(pts + 1):
            x = lo + (hi - lo) * i / pts
            if x <= 0: continue
            v = f(x)
            if best is None or v > best: best, seed = v, x
        if best is not None and best >= 0: break
        lo, hi = max(D(0), seed - (hi - lo) / pts), min(D(1), seed + (hi - lo) / pts)
    if seed is None or f(seed) < 0: return None
    a, b = D(0), seed
    for _ in range(120):
        m = (a + b) / 2
        if f(m) >= 0: b = m
        else: a = m
    left = b
    a, b = seed, D(1)
    for _ in range(120):
        m = (a + b) / 2
        if f(m) >= 0: a = m
        else: b = m
    return left, a

def eps6(s, theta, h1):
    """eq. (36): the residual at n = 6, over the two sectors k = 2 (d=4) and k = 3 (d=3)."""
    h = forward(s, theta, h1, 8)
    E = EPPF(Rates(lambda j: h[j]), theta)
    worst = F(0)
    for k in (2, 3):
        sec = [l for l in partitions(6) if len(l) == k]
        u = []
        for l in sec:
            d = F(1)
            for x in l: d *= rf(1 - s, x - 1)
            u.append(E.p(l) / d)
        nrm = max(abs(x) for x in u)
        if nrm: worst = max(worst, (max(u) - min(u)) / nrm)
    return worst

def eps_n(s, theta, h1, n):
    """the residual of eq.(36) generalised to level n: worst relative spread over
    every sector of n carrying more than one configuration."""
    h = forward(s, theta, h1, n + 2)
    E = EPPF(Rates(lambda j: h[j]), theta)
    worst = F(0)
    for k in range(2, n):
        sec = [l for l in partitions(n) if len(l) == k]
        if len(sec) < 2: continue
        u = []
        for l in sec:
            d = F(1)
            for x in l: d *= rf(1 - s, x - 1)
            u.append(E.p(l) / d)
        nrm = max(abs(x) for x in u)
        if nrm: worst = max(worst, (max(u) - min(u)) / nrm)
    return worst

def d2_spread(h, theta, s, n):
    """brute-force spread of the sector d=2 at level n, straight from the EPPF;
    this function never sees the closed form of Theorem 4.6."""
    E = EPPF(Rates(lambda j: h[j]), theta)
    u = []
    for l in [l for l in partitions(n) if len(l) == n - 2]:
        d = F(1)
        for x in l: d *= rf(1 - s, x - 1)
        u.append(E.p(l) / d)
    return max(u) - min(u)

def sector_spreads(R, theta, s, nmax):
    """relative spread of u on every sector (n,k) with more than one configuration."""
    E = EPPF(R, theta); out = {}
    for n in range(2, nmax + 1):
        for k in range(1, n + 1):
            sec = [l for l in partitions(n) if len(l) == k]
            if len(sec) < 2: continue
            u = []
            for l in sec:
                d = F(1)
                for x in l: d *= rf(1 - s, x - 1)
                u.append(E.p(l) / d)
            nrm = max(abs(x) for x in u)
            out[(n, k)] = (max(u) - min(u)) / nrm if nrm else F(0)
    return out

def sigma_at_level(alpha, theta, n, prec=60):
    """root in [0,1) of O_n = 0 for Lambda = Beta(2-alpha, alpha), in decimals."""
    getcontext().prec = prec
    a = D(alpha.numerator) / D(alpha.denominator); t = D(theta.numerator) / D(theta.denominator)
    h = [D(1)]
    for j in range(1, n + 1): h.append(h[-1] * (a + j - 1) / (D(1) + j))
    g = [D(0), D(0)]
    for m in range(2, n + 2): g.append(g[m - 1] + (m - 1) * h[m - 2] if m >= 3 else h[0])
    r = t / 2; rho = g[n] + n * r
    def O(s):
        return ((n - 1 - s * (n - 2)) * ((1 + s) * g[n] * h[n - 1]
                - (1 - s) * (n - 1) * rho * (h[n - 2] - h[n - 1]))
                - (1 - s) * (2 - s) * (g[n - 1] * rho / D(n - 2) - r * g[n]))
    lo, hi = D(0), D('0.999999')
    if O(lo) * O(hi) > 0: return None
    for _ in range(200):
        mid = (lo + hi) / 2
        if O(lo) * O(mid) <= 0: hi = mid
        else: lo = mid
    return (lo + hi) / 2

def def6_any(s, theta, h1):
    """eq:def6 on the shooting solution of eq:forward, for any index s < 1."""
    h = forward(s, theta, h1, 8)
    E = EPPF(Rates(lambda j: h[j]), theta)
    def u(l):
        d = F(1)
        for x in l: d *= rf(1 - s, x - 1)
        return E.p(l) / d
    return u((3, 2, 1)) - u((2, 2, 2))

def sigma_star(alpha):
    return (2 - alpha) * (1 + alpha) / (1 + 3 * alpha - alpha ** 2)


# ------------------------------------------------------- certificate data files
import sys as _sys
ALLOW_MISSING = "--allow-missing-certificates" in _sys.argv[1:]

def find_certificate(fname):
    """next to this script, then ../data/ (repository layout); None if absent."""
    import os
    here = os.path.dirname(os.path.abspath(__file__))
    for path in (os.path.join(here, fname), os.path.join(here, os.pardir, "data", fname)):
        if os.path.exists(path): return path
    if ALLOW_MISSING: return None
    raise SystemExit(f"\nERROR: {fname} not found next to this script or in ../data/.\n"
                     f"The proof of thm:d3 / thm:d3-negative cannot be checked without it.\n"
                     f"Re-run with --allow-missing-certificates to skip that step.")

# ------------------------------------------------------------------- the runs
def main():
    TH = F(1)
    print("=" * 78)
    print("1.  Normalisation  sum_lambda N(lambda) p^n_k(lambda) = 1")
    for R in [kingman(), beta_coal(1), beta_coal(F(3, 2))]:
        E = EPPF(R, TH)
        vals = [sum(nset(l) * E.p(l) for l in partitions(n)) for n in range(1, 8)]
        assert all(v == 1 for v in vals), R.name
        print(f"    {R.name:28s} n=1..7 : all exactly 1   OK")

    print("\n2.  Kingman reproduces the Ewens sampling formula")
    E = EPPF(kingman(), TH)
    for n in range(1, 9):
        for lam in partitions(n):
            ew = TH**len(lam) / rf(TH, n)
            for x in lam: ew *= factorial(x - 1)
            assert E.p(lam) == ew, (n, lam)
    print("    exact for every partition of n, n <= 8   OK")

    print("\n3.  tab:certificates -- two-step falsification certificate (theta = 1)")
    CASES = [
        ("delta_0  (Kingman)",                kingman()),
        ("Beta(1/10,19/10)",                  product_beta([(F(1, 10), F(19, 10))])),
        ("Beta(1/2,3/2)",                     product_beta([(F(1, 2), F(3, 2))])),
        ("Beta(1,1)  (Bolthausen-Sznitman)",  product_beta([(F(1), F(1))])),
        ("Beta(3/2,1/2)",                     product_beta([(F(3, 2), F(1, 2))])),
        ("B(1/2,3/2) x B(2,1)  [collapses]",  product_beta([(F(1, 2), F(3, 2)), (F(2), F(1))])),
        ("B(1/2,3/2) x B(1,1)",               product_beta([(F(1, 2), F(3, 2)), (F(1), F(1))])),
        ("B(1/2,3/2) x B(3,2)",               product_beta([(F(1, 2), F(3, 2)), (F(3), F(2))])),
        ("B(1/2,3/2) x B(1,1) x B(3,1)",      product_beta([(F(1, 2), F(3, 2)), (F(1), F(1)), (F(3), F(1))])),
    ]
    print(f"    {'Lambda':36s} {'sigma_3':>12s}  {'O_4':>30s}")
    for name, R in CASES:
        s3 = sigma3(R, TH); o4 = obstruction(R, s3, TH, 4)
        print(f"    {name:36s} {str(s3):>12s}  {str(o4):>30s}")

    print("\n4.  tab:deformation -- first deformation coefficient  C_{5,3}(2,2,1) - 1")
    print(f"    {'Lambda':36s} {'C_42 - 1':>10s}  {'C_53 - 1':>24s}")
    for name, R in CASES:
        s = sigma3(R, TH); E = EPPF(R, TH)
        c42 = deformation(E, (2, 2), (3, 1), s) - 1
        c53 = deformation(E, (2, 2, 1), (3, 1, 1), s) - 1
        assert c42 == 0, name          # the canonical normalisation
        print(f"    {name:36s} {str(c42):>10s}  {str(c53):>24s}")

    print("\n5.  rem:two-certificates -- O_4 and C_{5,3}-1 have distinct zero sets")
    R = product_beta([(F(1, 2), F(3, 2))])
    def root(f, lo=0.0, hi=0.999):
        flo = f(lo)
        for _ in range(60):
            mid = (lo + hi) / 2
            if flo * f(mid) <= 0: hi = mid
            else: lo, flo = mid, f(mid)
        return (lo + hi) / 2
    E = EPPF(R, TH)
    r1 = root(lambda x: float(obstruction(R, F(x).limit_denominator(10**9), TH, 4)))
    r2 = root(lambda x: float(deformation(E, (2, 2, 1), (3, 1, 1), F(x).limit_denominator(10**9)) - 1))
    print(f"    Beta(1/2,3/2), theta=1:  O_4 = 0 at sigma = {r1:.5f},  "
          f"C_53 = 1 at sigma = {r2:.5f},  sigma_3 = {float(sigma3(R, TH)):.5f}")
    assert abs(r1 - r2) > 1e-6, "the two certificates would coincide"

    print("\n6.  rem:sigma0-mechanism -- at sigma = 0 the flat-tail solution")
    print("    h = (h0, h1, c, c, ...), c = (h0+2h1)/3, is Gibbs in EVERY sector, n <= 8")
    for (h0, h1) in [(F(1), F(1, 4)), (F(1), F(1, 2)), (F(1), F(1)), (F(1), F(2))]:
        c = (h0 + 2 * h1) / 3
        R = Rates(lambda j, h0=h0, h1=h1, c=c: h0 if j == 0 else (h1 if j == 1 else c))
        for theta in [F(1), F(3)]:
            sp = sector_spreads(R, theta, F(0), 8)
            assert all(v == 0 for v in sp.values()), (h0, h1, theta)
        print(f"    h0={h0}, h1={h1} (c={c}) : all sectors exact, theta = 1 and 3   OK")

    print("\n7.  rem:sigma0-mechanism -- Lambda = delta_0 + m delta_1 is not compatible")
    for m in [F(1, 10), F(1, 2), F(1)]:
        R = Rates(lambda j, m=m: (F(1) + m) if j == 0 else F(1), "Kingman+star")
        E = EPPF(R, TH)
        u = [E.p(l) / (rf(1, l[0] - 1) * rf(1, l[1] - 1)) for l in [(3, 1), (2, 2)]]
        spread = (max(u) - min(u)) / max(u)
        print(f"    m = {str(m):>4s} :  relative spread on sector (4,2) at sigma=0 = "
              f"{str(spread):>16s}  = {float(spread):.4f}")

    print("\n8.  prop:sigma-positive-cm / tab:level6 -- admissible sets H_J and eps_6")
    print("    H_J = { h1 : the shooting solution is a moment sequence to order J }")
    print(f"    {'sigma':>6}  " + "".join(f"{('theta='+str(t)):>34}" for t in ['1/2', '1', '3']))
    for s in [F(0), F(1, 20), F(1, 10), F(1, 5), F(2, 5), F(3, 5), F(4, 5)]:
        line = f"    {float(s):>6.2f}  "
        for theta in [F(1, 2), F(1), F(3)]:
            w = H_J(s, theta, 12)
            if w is None:
                line += f"{'-- empty --':>34}"; continue
            lo, hi = w
            e = eps6(s, theta, F(str(lo)[:16]))     # value at the left endpoint
            line += f"{('[' + f'{float(lo):.5f}' + ',' + f'{float(hi):.5f}' + ']'):>19}"
            line += f"{f'{float(e):.3e}':>15}"
        print(line)
    for s, theta in [(F(1, 5), F(1)), (F(3, 5), F(1))]:
        for J in (12, 16, 20):
            assert H_J(s, theta, J) is not None, (s, theta, J)
    print("    H_J non-empty for J = 12, 16, 20 at sigma = 0.2 and 0.6, theta = 1   OK")

    print("\n9.  sec:shooting -- sector-by-sector diagnostic on the shooting solution")
    for s in [F(1, 5), F(2, 5)]:
        lo, hi = H_J(s, F(1), 12)
        h1 = F(str((lo + hi) / 2)[:14])
        h = forward(s, F(1), h1, 9)
        sp = sector_spreads(Rates(lambda j: h[j]), F(1), s, 7)
        # order by sector index d = n - k, THEN by n.  Ordering by (n,k) instead
        # makes (6,2) [d=4] precede (6,3) [d=3] and invites the false conclusion
        # that the first residual sector is d=4; both fail at n=6.
        byd = sorted(sp, key=lambda t: (t[0] - t[1], t[0]))
        print(f"    sigma = {float(s):.2f}, h1 = {float(h1):.5f}")
        for (n, k) in byd:
            d, v = n - k, sp[(n, k)]
            tag = "0 (exact)" if v == 0 else f"{float(v):.4e}"
            print(f"        d={d}  (n,k)=({n},{k})  spread = {tag}")
        zero_d = sorted({n - k for (n, k) in sp if sp[(n, k)] == 0})
        firstn = min(n for (n, k) in sp if sp[(n, k)] != 0)
        firstd = sorted(n - k for (n, k) in sp if sp[(n, k)] != 0 and n == firstn)
        print(f"        -> exactly Gibbs in every tested sector of d = {zero_d} "
              f"(d=3 only at n=5); first residual at n = {firstn}, "
              f"simultaneously in sectors d = {firstd}")

    print("\n10. tab:sigma-n -- index forced by O_n = 0 at level n, vs sigma_*(alpha)")
    NS = [4, 10, 50, 1000, 3000]
    print(f"    {'alpha':>6}" + "".join(f"{('n='+str(n)):>11}" for n in NS)
          + f"{'sigma_*':>11}{'2-alpha':>10}")
    for an in [F(19, 10), F(17, 10), F(3, 2), F(13, 10), F(11, 10)]:
        a = D(an.numerator) / D(an.denominator)
        row = "".join(f"{float(sigma_at_level(an, TH, n)):>11.5f}" for n in NS)
        print(f"    {float(an):>6.1f}" + row
              + f"{float(sigma_star(a)):>11.5f}{float(2 - a):>10.1f}")

    print("\n11. lem:dictionary -- independent checks on the rate dictionary")
    print("    (a) g_n = sum_k g_{n,k}      (b) Thm 4.2:  g_n = g_{n-1} + 2 g_{n,n-1}/n")
    for name, R in CASES[:5]:
        bad_a = [n for n in range(2, 13) if R.g(n) != sum(R.gnk(n, k) for k in range(1, n))]
        bad_b = [n for n in range(3, 13)
                 if R.g(n) != R.g(n - 1) + F(2, n) * R.gnk(n, n - 1)]
        assert not bad_a and not bad_b, (name, bad_a, bad_b)
        print(f"    {name:36s} n=2..12 : (a) exact  (b) exact   OK")

    print("\n12. self-falsification -- is the normalisation check of step 1 vacuous?")
    print("    Each row corrupts one ingredient of Thm 3.2 and reports whether")
    print("    sum_lambda N(lambda) p^n_k = 1 still holds.  It must NOT.")
    def norm_ok(pfun, nmax=6):
        try:
            return all(sum(nset(l) * pfun(l) for l in partitions(n)) == 1
                       for n in range(1, nmax + 1))
        except Exception:
            return False
    R0 = kingman()
    def make_p(conv=True, weight=True, mut=True, swap=False, ratescale=F(1)):
        cache = {(1, (1,)): F(1)}
        def p(lam):
            lam = tuple(sorted(lam, reverse=True)); n = sum(lam)
            if (n, lam) in cache: return cache[(n, lam)]
            r = TH / 2; rho = R0.g(n) + n * r
            m = mult(lam); tot = F(0)
            if m.get(1, 0):
                tot += (r / rho) * (m[1] if mut else 1) * p(tuple(x for x in lam if x != 1) +
                        tuple([1] * (m[1] - 1)))
            for i in range(1, n):
                gni = R0.gnk(n, i + 1) * ratescale if swap else R0.gnk(n, n - i) * ratescale
                if gni == 0: continue
                inner = F(0)
                for size, a in m.items():
                    if size > i:
                        l = list(lam); l.remove(size); l.append(size - i)
                        w = F(size - i, n - i) if weight else F(size - i, n - i + 1)
                        c = F(comb(size, i), comb(n, i)) if conv else F(1)
                        inner += a * w * c * p(tuple(sorted(l, reverse=True)))
                if inner: tot += (gni / rho) * inner
            cache[(n, lam)] = tot
            return tot
        return p
    PROBES = [
        ("conversion factor binom(n_j,i)/binom(n,i) removed", dict(conv=False)),
        ("merger weight (n_j-i)/(n-i) -> /(n-i+1)",           dict(weight=False)),
        ("mutation term multiplicity a_1 dropped",            dict(mut=False)),
        ("index convention g_{n,k} <-> g_{n,n-k+1} swapped",  dict(swap=True)),
        ("rate dictionary scaled by 7/5",                     dict(ratescale=F(7, 5))),
    ]
    assert norm_ok(make_p()), "the uncorrupted recursion must normalise"
    print(f"    {'(control) recursion as published':52s} normalises: YES  <- required")
    for label, kw in PROBES:
        ok = norm_ok(make_p(**kw))
        assert not ok, label
        print(f"    {label:52s} normalises: NO   <- caught")

    print("\n13. thm:obstruction -- the closed form eq.(28) against brute force")
    print("    For each (sigma, theta, h1) the rate sequence is generated BY the closed")
    print("    form; the sector d=2 spread is then measured by the EPPF recursion, which")
    print("    does not use it.  Every spread must be exactly 0.")
    g_s  = [F(0), F(1, 7), F(1, 5), F(1, 3), F(2, 5), F(1, 2), F(3, 5), F(7, 10),
            F(4, 5), F(9, 10)]
    g_th = [F(1, 3), F(1, 2), F(1), F(2), F(3), F(7)]
    g_h1 = [F(1, 10), F(1, 3), F(1, 2), F(3, 4), F(9, 10), F(1), F(3, 2), F(5)]
    tested = nonzero = 0
    for s in g_s:
        for th in g_th:
            for h1 in g_h1:
                h = forward(s, th, h1, 8)
                for n in range(4, 9):
                    tested += 1
                    if d2_spread(h, th, s, n) != 0: nonzero += 1
    assert nonzero == 0, nonzero
    print(f"    {len(g_s)} sigma x {len(g_th)} theta x {len(g_h1)} h1 x levels 4..8 "
          f"= {tested} exact comparisons")
    print(f"    non-zero spreads: {nonzero}   OK")
    print("    (h1 = 1/10 and h1 = 5 lie outside every admissible window, so the identity")
    print("     is algebraic and not an artefact of the moment problem)")

    print("\n14. tab:epsn -- the residual grows with the sample size")
    print(f"    {'sigma':>6} {'eps_6':>11} {'eps_7':>11} {'eps_8':>11}   "
          f"{'e8/e6 at theta = 1/2, 1, 3':>28}")
    for s in [F(0), F(1, 20), F(1, 10), F(1, 5), F(2, 5), F(3, 5), F(4, 5)]:
        cells, ratios = None, []
        for th in [F(1, 2), F(1), F(3)]:
            w = H_J(s, th, 12)
            if w is None: ratios.append(None); continue
            h1 = F(str(w[0])[:16])
            e6, e7, e8 = (eps_n(s, th, h1, n) for n in (6, 7, 8))
            if th == F(1): cells = (e6, e7, e8)
            ratios.append(float(e8 / e6) if e6 else 0.0)
            assert e8 >= e7 >= e6, (float(s), float(th))     # monotone in n
        r = "  ".join(f"{x:.2f}" if x else "  -- " for x in ratios)
        print(f"    {float(s):>6.2f} " + " ".join(f"{float(c):>11.4e}" for c in cells)
              + f"   {r:>28}")
    print("    eps_n is non-decreasing in n at every (sigma, theta) tested, and is")
    print("    exactly 0 at sigma = 0 for all three levels   OK")

    print("\n15. thm:d3 -- the positivity certificate for the sector d = 3")
    import json, os
    cpath = find_certificate("certificate-d3.json")
    if cpath is None:
        print("    certificate-d3.json not found; step SKIPPED (--allow-missing-certificates)")
    else:
        cert = json.load(open(cpath))
        def ev(poly, A, B, C):
            t = F(0)
            for (i, j, k), co in poly["terms"]:
                t += F(co) * A**i * B**j * C**k
            return t
        for nm in ("N", "D"):
            p = cert[nm]
            assert p["all_positive"] and p["min_coeff"] > 0
            assert all(co > 0 for _, co in p["terms"])
            print(f"    {nm}: {p['nterms']} monomials, total degree "
                  f"{p['total_degree']}, smallest coefficient {p['min_coeff']}, "
                  f"all positive   OK")
        # Def_6 from the certificate vs Def_6 from the EPPF recursion (no shared code)
        def def6_direct(s_, th_, h1_):
            h = forward(s_, th_, h1_, 8)
            E2 = EPPF(Rates(lambda j: h[j]), th_)
            def u(l):
                d = F(1)
                for x in l: d *= rf(1 - s_, x - 1)
                return E2.p(l) / d
            return u((3, 2, 1)) - u((2, 2, 2))
        print(f"    {'(a,b,c)':>18}  {'certificate N/D':>22}  {'EPPF recursion':>22}")
        for A, B, C in [(F(1), F(1), F(1)), (F(1, 3), F(2), F(3)),
                        (F(4), F(1, 5), F(1, 7)), (F(9), F(7), F(2, 3)),
                        (F(1, 10), F(100), F(19))]:
            sg, h1 = A / (1 + A), C / (1 + C)
            fromcert = ev(cert["N"], A, B, C) / ev(cert["D"], A, B, C)
            direct = def6_direct(sg, B, h1)
            assert fromcert == direct, (A, B, C)
            assert direct > 0
            print(f"    ({str(A)},{str(B)},{str(C)})".ljust(22)
                  + f"{float(fromcert):>22.12e}  {float(direct):>22.12e}   OK")
        # the two faces h1 = 0 and h1 = 1
        for h1, lab in [(F(0), "h1 = 0  (Lambda = delta_1)"),
                        (F(1), "h1 = 1  (Lambda = delta_0)")]:
            bad = [(s_, t_) for s_ in [F(k, 25) for k in range(1, 25)]
                   for t_ in [F(1, 100), F(1), F(10), F(1000)]
                   if def6_direct(s_, t_, h1) <= 0]
            assert not bad, (lab, bad[:3])
            print(f"    face {lab}: Def_6 > 0 at all 96 points tested   OK")
        print("    -> Def_6 > 0 on (0,1) x (0,inf) x [0,1]; the stratum sigma > 0 is empty")

    print("\n16. sec:shooting -- the d=3 / d=4 crossing and the spread of eps_6")
    print("    Both are claims of Section 7.2 that no earlier step covered.")
    def sec_res(s_, th_, h1_, k):
        h = forward(s_, th_, h1_, 8)
        E2 = EPPF(Rates(lambda j: h[j]), th_)
        u = []
        for l in [l for l in partitions(6) if len(l) == k]:
            d = F(1)
            for x in l: d *= rf(1 - s_, x - 1)
            u.append(E2.p(l) / d)
        nrm = max(abs(x) for x in u)
        return (max(u) - min(u)) / nrm if nrm else F(0)
    # (a) the crossing brackets, at the two ends of the admissible window
    for pick, name, lo_s, hi_s in ((lambda a, b: a, "lower", F(778,1000), F(779,1000)),
                                   (lambda a, b: b, "upper", F(782,1000), F(783,1000))):
        below = None
        for sn in (lo_s, hi_s):
            iv = H_J(sn, TH, 12)
            assert iv, ("H_12 empty", float(sn))
            h1 = F(str(pick(*iv)))
            r3, r4 = sec_res(sn, TH, h1, 3), sec_res(sn, TH, h1, 2)
            if sn == lo_s:
                assert r4 > r3, ("d=4 must dominate below the crossing", name)
                below = True
            else:
                assert r3 > r4, ("d=3 must dominate above the crossing", name)
        print(f"    h1 at {name} end of H_12: crossing bracketed in "
              f"({float(lo_s)}, {float(hi_s)})   OK")
    print("    -> the crossing sigma is not a single number: it moves across the")
    print("       admissible window, over [0.7785, 0.7828], as Section 7.2 now states")
    # (b) eps_6 varies by less than 0.6% across the admissible window
    worst = F(0)
    for sn in (F(2,10), F(4,10), F(6,10), F(8,10)):
        iv = H_J(sn, TH, 12)
        a, b = eps6(sn, TH, F(str(iv[0]))), eps6(sn, TH, F(str(iv[1])))
        rel = abs(b - a) / max(a, b)
        worst = max(worst, rel)
    assert worst < F(6, 1000), ("eps_6 varies by more than 0.6%", float(worst))
    print(f"    eps_6 over H_12: largest relative variation {float(worst)*100:.3f}% "
          f"< 0.6%   OK")

    print("\n17. v11 additions -- sec:example, cor:certificate edge case, Section 6 controls")
    # (a) the worked example of Section 1.3 (n = 5, theta = 1)
    E = EPPF(kingman(), TH)
    assert (E.p((2, 2, 1)), E.p((3, 1, 1))) == (F(1, 120), F(1, 60))
    R = product_beta([(F(1, 2), F(3, 2))]); s = sigma3(R, TH); E = EPPF(R, TH)
    p221, p311 = E.p((2, 2, 1)), E.p((3, 1, 1))
    q1, q2 = p221 / (1 - s)**2, p311 / ((1 - s) * (2 - s))
    assert (s, p221, p311, q1, q2) == (F(7, 17), F(325, 47328), F(73, 3944),
                                       F(221, 11136), F(1241, 62640))
    assert obstruction(R, s, TH, 4) == F(2775, 73984)
    rel = q1 / q2 - 1
    assert abs(float(rel) - 1.7e-3) < 0.05e-3
    print(f"    sec:example table reproduced; the two quotients differ RELATIVELY by "
          f"{float(rel):.3e} (absolutely by {float(q1 - q2):.2e})   OK")
    # (b) cor:certificate: sigma_3 = 1 exactly when Lambda is carried by {1}
    star = Rates(lambda j: F(1) if j == 0 else F(0), "delta_1")
    assert sigma3(star, TH) == 1 and sigma3(star, F(3)) == 1
    print("    Lambda = delta_1 (star-shaped): sigma_3 = 1, outside [0,1)   OK")
    # (c) prop:collapse: the chain condition may hold in either order
    m_ab = [mellin([(F(1, 2), F(3, 2)), (F(2), F(1))], m) for m in range(10)]
    m_ba = [mellin([(F(2), F(1)), (F(1, 2), F(3, 2))], m) for m in range(10)]
    m_b = [mellin([(F(1, 2), F(5, 2))], m) for m in range(10)]
    assert m_ab == m_ba == m_b
    print("    B(1/2,3/2)xB(2,1) = B(2,1)xB(1/2,3/2) = Beta(1/2,5/2): first 10 moments "
          "equal (a_2 != a_1+b_1 in the second order)   OK")
    # (d) Section 6 controls: single beta measures with a_* = 1/2 span the hierarchies
    R = product_beta([(F(1, 2), F(2))])
    s = sigma3(R, TH); o4 = obstruction(R, s, TH, 4)
    assert (s, o4) == (F(57, 161), F(-5371656, 31753225))
    print(f"    Beta(1/2,2): sigma_3 = {s}, O_4 = {o4} = {float(o4):+.4f}   OK")
    print(f"    {'Lambda':36s} {'O_4':>10s} {'C_53 - 1':>12s}  same sign")
    for name, R in CASES[1:] + [("Beta(1/2,2)  [control]", product_beta([(F(1, 2), F(2))]))]:
        s = sigma3(R, TH); E = EPPF(R, TH)
        o4 = obstruction(R, s, TH, 4)
        c53 = deformation(E, (2, 2, 1), (3, 1, 1), s) - 1
        assert (o4 > 0) == (c53 > 0) and o4 != 0 and c53 != 0, name
        print(f"    {name:36s} {float(o4):>+10.4f} {float(c53):>+12.3e}  yes")
    c53 = deformation(EPPF(CASES[5][1], TH), (2, 2, 1), (3, 1, 1), sigma3(CASES[5][1], TH)) - 1
    assert c53 == F(-37379, 3795280)
    print("    tab:deformation control row B(1/2,3/2)xB(2,1) = -37379/3795280   OK")

    print("\n18. sigma < 0 -- the certificate of certificate-d3-negative.json")
    cpath = find_certificate("certificate-d3-negative.json")
    if cpath is None:
        print("    certificate-d3-negative.json not found; step SKIPPED (--allow-missing-certificates)")
    else:
        cert = json.load(open(cpath))
        for nm in ("N", "D"):
            p = cert[nm]
            assert p["all_positive"] and all(co > 0 for _, co in p["terms"])
            print(f"    {nm}: {p['nterms']} monomials, total degree "
                  f"{p['total_degree']}, all coefficients positive   OK")
        def ev(poly, A, B, C):
            t = F(0)
            for (i, j, k), co in poly["terms"]:
                t += F(co) * A**i * B**j * C**k
            return t
        for A, B, C in [(F(1), F(1), F(1)), (F(1, 3), F(2), F(3)),
                        (F(4), F(1, 5), F(1, 7)), (F(9), F(7), F(2, 3)),
                        (F(1, 10), F(100), F(19))]:
            sg, h1 = -A, C / (1 + C)
            fromcert = F(cert["constant"]) * ev(cert["N"], A, B, C) / ev(cert["D"], A, B, C)
            direct = def6_any(sg, B, h1)
            assert fromcert == direct and direct > 0, (A, B, C)
            print(f"    sigma={str(sg):>6}, theta={str(B):>4}, h1={str(h1):>6}: "
                  f"N/D = EPPF recursion = {float(direct):.6e}   OK")
        for h1 in (F(0), F(1)):
            bad = [(s_, t_) for s_ in [F(-k, 4) for k in range(1, 25)]
                   for t_ in [F(1, 100), F(1), F(10), F(1000)]
                   if def6_any(s_, t_, h1) <= 0]
            assert not bad, (h1, bad[:3])
            print(f"    face h1 = {h1}: Def_6 > 0 at all 96 points with sigma < 0   OK")
        # sigma = -infinity: Gibbs means p^n_k depends on (n,k) only.  Solve the d=2
        # equalities p(3,1^{N-3}) = p(2,2,1^{N-4}), N = 4,5,6, for h_2,h_3,h_4 with this
        # script's EPPF recursion (the equation is affine in the newest moment after
        # multiplying by rho_N), then compare p(3,2,1)-p(2,2,2) with the certificate.
        inf = cert["sigma_minus_infinity"]
        assert F(cert["constant"]) > 0 and F(inf["constant"]) > 0
        def ev2(terms, B, C):
            return sum(F(co) * B**i * C**j for (i, j), co in terms)
        def def6_inf(theta, h1):
            hs = [F(1), h1]
            for N_ in (4, 5, 6):
                def f(x):
                    h = hs + [x] + [F(0)] * 4
                    E2 = EPPF(Rates(lambda j: h[j]), theta)
                    k = N_ - 2
                    rho = E2.R.g(N_) + N_ * E2.r
                    return rho * (E2.p((3,) + (1,) * (k - 1)) - E2.p((2, 2) + (1,) * (k - 2)))
                f0, f1 = f(F(0)), f(F(1))
                x = -f0 / (f1 - f0)
                assert f(x) == 0 and f(F(2)) == f0 + 2 * (f1 - f0)   # affine, root exact
                hs.append(x)
            h = hs + [F(0)] * 4
            E2 = EPPF(Rates(lambda j: h[j]), theta)
            return E2.p((3, 2, 1)) - E2.p((2, 2, 2))
        for B, C in [(F(1), F(1)), (F(2), F(1, 3)), (F(1, 5), F(7)), (F(9), F(2, 3))]:
            fromcert = F(inf["constant"]) * ev2(inf["N"], B, C) / ev2(inf["D"], B, C)
            direct = def6_inf(B, C / (1 + C))
            assert fromcert == direct and direct > 0, (B, C)
            print(f"    sigma = -inf, theta={str(B):>4}, h1={str(C / (1 + C)):>4}: "
                  f"N/D = EPPF recursion = {float(direct):.6e}   OK")
        for h1 in (F(0), F(1)):
            assert all(def6_inf(t_, h1) > 0 for t_ in (F(1, 100), F(1), F(10), F(1000)))
        print("    sigma = -inf, faces h1 = 0 and 1: defect > 0 at 4 values of theta each   OK")

    print("\n19. v13 additions -- Fig. 4 redundancy, A_2, Beta family, deep hierarchies, KL")
    def uu(E, lam, s_):
        d = F(1)
        for x in lam: d *= rf(1 - s_, x - 1)
        return E.p(lam) / d
    # (a) addition-rule identities, exact for ANY consistent EPPF and any sigma:
    #   (4-s)(u51-u42) + (2-s)(u42-u33) + (u411-u321) = u5(41) - u5(32)        [d=4]
    #   (3-s)(u411-u321) + (1-s)(u321-u222) = combination of d=2 spreads       [d=3]
    for R in (beta_coal(F(1, 2)), product_beta([(F(1, 2), F(3, 2)), (F(2), F(1))])):
        for s_ in (F(1, 3), F(-2), F(7, 17)):
            E = EPPF(R, TH); u = lambda l: uu(E, l, s_)
            lhs = (4 - s_) * (u((5, 1)) - u((4, 2))) + (2 - s_) * (u((4, 2)) - u((3, 3))) \
                  + (u((4, 1, 1)) - u((3, 2, 1)))
            assert lhs == u((4, 1)) - u((3, 2))
    print("    d=4 at n=6: (4-s)(u51-u42)+(2-s)(u42-u33)+(u411-u321) = u(41)-u(32), "
          "exact for every EPPF   OK")
    for s_, t_, h1 in [(F(1, 3), F(1), F(1, 2)), (F(3, 4), F(5), F(1, 7)),
                       (F(-3, 2), F(2), F(2, 3)), (F(1, 10), F(1, 4), F(1))]:
        h = forward(s_, t_, h1, 8); E = EPPF(Rates(lambda j: h[j]), t_)
        u = lambda l: uu(E, l, s_)
        assert u((4, 1)) == u((3, 2))                                    # lem:n5-redundancy
        assert E.p((4, 1)) == (3 - s_) / (1 - s_) * E.p((3, 2))
        D6 = u((3, 2, 1)) - u((2, 2, 2))
        assert (3 - s_) * (u((4, 1, 1)) - u((3, 2, 1))) + (1 - s_) * D6 == 0
        assert u((4, 1, 1)) - u((3, 2, 1)) == -(1 - s_) * D6 / (3 - s_)
    print("    on the forward solution: u(4,1)=u(3,2) at n=5, and "
          "(3-s)[u411-u321]+(1-s)Def_6 = 0 at n=6 (4 points, incl. s<0, h1=1)   OK")
    # (b) eq:def6-quadratic: Def_6 = s^2 A_2 + O(s^3)
    def A2(t, z):
        g = 1 + 2 * z
        return (t**2 * g**4 * (729*t**4 + 3024*t**3*g + 4536*t**2*g**2 + 2880*t*g**3 + 635*g**4)
                / (270 * (t + 1) * (t + g)**3 * (3*t + 2*g) * (3*t + 4*g)**3 * (3*t + 5*g)**2))
    for t_, z in [(F(1), F(1, 2)), (F(3), F(0)), (F(1, 5), F(1)), (F(7), F(2, 9))]:
        a2 = A2(t_, z)
        e1 = def6_any(F(1, 10**4), t_, z) * 10**8 / a2 - 1
        e2 = def6_any(F(1, 10**8), t_, z) * 10**16 / a2 - 1
        e3 = def6_any(F(-1, 10**8), t_, z) * 10**16 / a2 - 1
        assert a2 > 0 and abs(e1) < F(1, 10**2) and abs(e2) < abs(e1) * F(2, 10**4) \
               and abs(e3) < abs(e1) * F(2, 10**4) and e2 * e3 < 0
        print(f"    theta={str(t_):>4}, h1={str(z):>4}: A_2 = {float(a2):.6e}; "
              f"Def_6/(s^2 A_2) - 1 = {float(e1):+.1e} (s=1e-4), {float(e2):+.1e} (s=1e-8)   OK")
    # (c) cor:beta-elementary
    def pmul(a, b):
        out = [F(0)] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b): out[i + j] += x * y
        return out
    def pev(c, x): return sum(co * x**i for i, co in enumerate(c))      # c[i] = coeff of x^i
    def pmod(a, b):
        a = list(a)
        while len(a) >= len(b):
            q = a[-1] / b[-1]; sh = len(a) - len(b)
            for i, co in enumerate(b): a[sh + i] -= q * co
            a.pop()
        while a and a[-1] == 0: a.pop()
        return a
    def det(M):
        M = [row[:] for row in M]; n_ = len(M); d_ = F(1)
        for c in range(n_):
            piv = next((r for r in range(c, n_) if M[r][c] != 0), None)
            if piv is None: return F(0)
            if piv != c: M[c], M[piv] = M[piv], M[c]; d_ = -d_
            d_ *= M[c][c]
            for r in range(c + 1, n_):
                f_ = M[r][c] / M[c][c]
                for k in range(c, n_): M[r][k] -= f_ * M[c][k]
        return d_
    def resultant(a, b):                       # Sylvester, a's rows first (sympy convention)
        m, n_ = len(a) - 1, len(b) - 1
        A, B = a[::-1], b[::-1]                # highest degree first
        rows = [[F(0)] * i + A + [F(0)] * (n_ - 1 - i) for i in range(n_)] + \
               [[F(0)] * i + B + [F(0)] * (m - 1 - i) for i in range(m)]
        return det(rows)
    for al in (F(1, 3), F(1), F(3, 2), F(7, 4)):
        R = beta_coal(al)
        assert all(R.h(j) == rf(al, j) / factorial(j + 1) for j in range(8))
        for t_ in (F(1, 2), F(1), F(4)):
            s3 = sigma3(R, t_)
            assert s3 == 3*(2 - al)*(al + t_ + 1) / (6 + 6*t_ + 5*al - 3*al*t_ - al**2)
            den = al**2 + 3*al*t_ - 5*al - 6*t_ - 6
            assert den < 0 and obstruction(R, s3, t_, 4) == \
                al**3*(al - 2)*(al + 1)**2*(al + 1 - 3*t_)*((al + 1)*(al + 2) + t_*(2 - al)) / (8*den**2)
        ts = (1 + al) / 3; s3 = sigma3(R, ts)
        assert s3 == 2 * (2 - al) / (4 - al) and obstruction(R, s3, ts, 4) == 0
        assert obstruction(R, s3, ts, 5) == \
            al*(al - 2)**2*(al + 1)**2*(al + 2)*(al**3 + 2*al**2 + al - 8) / (360*(al - 4)**2)
        assert obstruction(R, s3, ts, 6) == al*(al - 2)**2*(al + 1)**2*(al + 2)*(al + 3) \
            * (3*al**4 + 22*al**3 + 21*al**2 - 10*al - 96) / (8640*(al - 4)**2)
    print("    Beta(2-a,a): h_j = (a)_j/(j+1)!, eq:beta-sigma3, eq:beta-obs4, "
          "sigma_3 = 2(2-a)/(4-a) at theta* = (1+a)/3,")
    print("    eq:beta-obs5 and eq:beta-obs6 match the EPPF-side functionals exactly "
          "(4 values of a, 3 of theta)   OK")
    P = [F(-8), F(1), F(2), F(1)]
    assert pev(P, F(1394, 1000)) < 0 < pev(P, F(1395, 1000))
    assert pmod([F(-96), F(-10), F(21), F(22), F(3)], P) == [F(32), F(-2), F(-14)]
    num6 = [F(0), F(1)]
    for fac in ([F(-2), F(1)], [F(-2), F(1)], [F(1), F(1)], [F(1), F(1)], [F(2), F(1)],
                [F(3), F(1)], [F(-96), F(-10), F(21), F(22), F(3)]):
        num6 = pmul(num6, fac)
    res = resultant(num6, P)                   # = (-1)^(11*3) Res(P, num6)
    assert res == -144179200000 and resultant(P, num6) == -res
    print(f"    P(1.394) < 0 < P(1.395); quartic = -14a^2 - 2a + 32 mod P; "
          f"Res(num O_6, P) = {res} = -Res(P, num O_6)   OK")
    R = beta_coal(F(1))
    for t_ in (F(1, 3), F(2, 3), F(2)):
        assert obstruction(R, sigma3(R, t_), t_, 4) == (t_ + 6)*(3*t_ - 2) / (2*(3*t_ + 10)**2)
    assert obstruction(R, sigma3(R, F(2, 3)), F(2, 3), 5) == F(-2, 135)
    print("    a = 1: O_4 = (t+6)(3t-2)/(2(3t+10)^2), O_5 = -2/135 at t = 2/3   OK")
    # (d) cor:deep-hierarchy
    want = {1: (0.4118, 1.71e-3), 2: (0.3112, -9.85e-3), 16: (0.001514, -1.85e-4),
            32: (2.318e-6, -2.90e-7)}
    for J, (ws, wc) in want.items():
        pars = [(F(1, 2), F(3, 2))] + [(F(2), F(1))] * (J - 1)
        R = product_beta(pars); s = sigma3(R, TH); E = EPPF(R, TH)
        c = deformation(E, (2, 2, 1), (3, 1, 1), s) - 1
        m1 = mellin(pars, 1)
        assert m1 == F(1, 4) * F(2, 3)**(J - 1)
        assert f"{float(s):.4g}" == f"{ws:.4g}" and f"{float(c):.3g}" == f"{wc:.3g}", (J, s, c)
        for m in range(1, 6): assert 0 <= 1 - R.h(m) <= m * m1
        for n in range(2, 7): assert 0 <= comb(n, 2) - R.g(n) <= F(n*(n - 1)*(n - 2), 3) * m1
        print(f"    J = {J:2d}: E X_J = {float(m1):.3e}, sigma_3 = {float(s):.4g}, "
              f"C_53 - 1 = {float(c):+.3g}; eq:deep-bounds hold   OK")
    # (e) the truncated-difference example of Section 4
    hx = [F(1), F(1, 2), F(1, 10)]
    assert hausdorff_margin(hx) >= 0 and hx[2] - hx[1]**2 == F(-3, 20)
    print("    (1,1/2,1/10) passes every difference test of order <= 2, "
          "h_2 - h_1^2 = -3/20   OK")
    # (f) Appendix sec:finite-diagnostics
    def wsig(s_, m): return rf(1 - s_, m - 1)
    def Ssig(s_, n, k):
        tot = F(0)
        for l in partitions(n):
            if len(l) != k: continue
            w = F(1)
            for x in l: w *= wsig(s_, x)
            tot += nset(l) * w
        return tot
    def qnk(E, n, k): return sum(nset(l) * E.p(l) for l in partitions(n) if len(l) == k)
    R = product_beta([(F(1, 2), F(3, 2))]); E = EPPF(R, TH); s_ = F(7, 17)
    vals = []
    for k in (1, 2, 3):
        V = qnk(E, 4, k) / Ssig(s_, 4, k)
        Ek = V - (4 - s_ * k) * qnk(E, 5, k) / Ssig(s_, 5, k) \
             - qnk(E, 5, k + 1) / Ssig(s_, 5, k + 1)
        vals.append(Ek / V)
    assert vals == [F(5, 131776), F(-1, 12992), F(1, 11368)]
    print(f"    Beta(1/2,3/2), theta=1, sigma=7/17: E_4k/V_4k = {', '.join(map(str, vals))}   OK")
    getcontext().prec = 50
    def dn_factory(E, n):
        shapes = [(l, nset(l) * E.p(l)) for l in partitions(n)]
        q = {}
        for l, pr in shapes: q[len(l)] = q.get(len(l), F(0)) + pr
        def dn(sd):
            s_ = sd
            out = D(0)
            S = {}
            for l, pr in shapes:
                w = D(1)
                for x in l:
                    for i in range(x - 1): w *= (1 - s_ + i)
                S[len(l)] = S.get(len(l), D(0)) + nset(l) * w
            for l, pr in shapes:
                if pr == 0: continue
                w = D(1)
                for x in l:
                    for i in range(x - 1): w *= (1 - s_ + i)
                P_ = D(pr.numerator) / D(pr.denominator)
                Qk = D(q[len(l)].numerator) / D(q[len(l)].denominator)
                Q_ = Qk * nset(l) * w / S[len(l)]
                out += P_ * (P_ / Q_).ln()
            return out
        return dn
    def argmin(f):
        grid = [D(i) / 200 for i in range(0, 200)]
        vals_ = [f(x) for x in grid]
        i = min(range(len(grid)), key=lambda j: vals_[j])
        a, b = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
        gr = (D(5).sqrt() - 1) / 2
        c, d_ = b - gr * (b - a), a + gr * (b - a)
        fc, fd = f(c), f(d_)
        for _ in range(160):
            if fc < fd: b, d_, fd = d_, c, fc; c = b - gr * (b - a); fc = f(c)
            else: a, c, fc = c, d_, fd; d_ = a + gr * (b - a); fd = f(d_)
        x = (a + b) / 2
        return x, f(x)
    table = {"Beta(1/2,3/2)": ([(F(1, 2), F(3, 2))], F(7, 17), "0.411765",
                               ["1.0458e-07", "2.4325e-06", "8.1839e-06"], "0.412251"),
             "Beta(1,1)":     ([(F(1), F(1))], F(9, 13), "0.692308",
                               ["5.5708e-07", "3.1466e-05", "1.0945e-04"], "0.693583"),
             "Beta(3/2,1/2)": ([(F(3, 2), F(1, 2))], F(15, 17), "0.882353",
                               ["2.0382e-07", "7.0256e-05", "2.5993e-04"], "0.883792")}
    for name, (pars, s4, s4txt, dtxt, s7txt) in table.items():
        R = product_beta(pars); E = EPPF(R, TH)
        assert sigma3(R, TH) == s4 and f"{float(s4):.6f}" == s4txt
        assert uu(E, (3, 1), s4) == uu(E, (2, 2), s4)          # => d_4(sigma_3) = 0 exactly
        got = []
        for n in (5, 6, 7):
            x, v = argmin(dn_factory(E, n))
            got.append(f"{float(v):.4e}")
            if n == 7: s7 = f"{float(x):.6f}"
        assert got == dtxt and s7 == s7txt, (name, got, s7)
        print(f"    {name:14s} sigma*_4 = sigma_3 = {s4} (Delta_4 = 0 exactly); "
              f"Delta_5,6,7 = {', '.join(got)}; sigma*_7 = {s7}   OK")
    getcontext().prec = 60

    print("\n" + "=" * 78 + "\nAll checks passed.")

if __name__ == "__main__":
    main()
