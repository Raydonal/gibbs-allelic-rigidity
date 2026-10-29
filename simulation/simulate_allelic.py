#!/usr/bin/env python3
"""
Monte Carlo check of the EPPF recursion (Theorem 3.2) against the process itself.

    python3 simulation/simulate_allelic.py [--reps 1000000] [--n 6] [--seed 20261029]

The paper never simulates: every number in it is exact.  This script supplies the one
check that exact arithmetic cannot, namely that the recursion describes the stochastic
process it claims to describe.  It simulates the Lambda-coalescent with mutation
backwards in time directly from its definition, and compares the empirical law of the
allelic partition of [n] with N(lambda) p^n_k(lambda) computed by the EPPF recursion.

The simulation shares nothing with the recursion beyond the model:
  * merger rates are the classical lambda_{b,m} = int x^{m-2}(1-x)^{b-m} Lambda(dx) of a
    specific m-subset of b lineages, written in closed form for each measure (Beta
    integrals, point masses), NOT the moment dictionary of Lemma 2.1;
  * events are drawn one at a time (Gillespie); a mutation freezes the mutated lineage
    and records its descendants as one allelic class (infinitely-many-alleles), and the
    last lineage is recorded when it mutates.
The exact side is the EPPF recursion of verify/verify_paper.py, in rational arithmetic.

It cannot resolve the Gibbs defects themselves, which are as small as 1e-4 relative:
separating them from zero would need of the order of 1e10 replicates.  That is why the
paper uses exact arithmetic, and why this script tests probabilities, not defects.

Output: a table per model, a chi-square goodness-of-fit test, and results/simulation_n<n>.json.
Standard library only (scipy is used for the chi-square p-value if available).
"""
import argparse, json, math, os, random, sys, time
from fractions import Fraction as F
from math import comb, lgamma, exp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "verify"))
import verify_paper as V                                     # exact EPPF (Theorem 3.2)

# ------------------------------------------------------------ the measures
def beta_fn(x, y): return exp(lgamma(x) + lgamma(y) - lgamma(x + y))

MODELS = {
    # name: (merger rate lambda_{b,m}, exact Rates object for the recursion)
    "Kingman": (lambda b, m: 1.0 if m == 2 else 0.0,
                V.kingman()),
    "Bolthausen-Sznitman": (lambda b, m: beta_fn(m - 1, b - m + 1),
                            V.beta_coal(F(1))),
    "Beta(1/2,3/2)": (lambda b, m: beta_fn(m - 1.5, b - m + 1.5) / beta_fn(0.5, 1.5),
                      V.beta_coal(F(3, 2))),
    "delta_{1/2}": (lambda b, m: 0.5 ** (b - 2),
                    V.Rates(lambda j: F(1, 2) ** j, "delta_1/2")),
    "delta_0 + delta_1": (lambda b, m: (1.0 if m == 2 else 0.0) + (1.0 if m == b else 0.0),
                          V.Rates(lambda j: F(2) if j == 0 else F(1), "delta_0+delta_1")),
}

# ------------------------------------------------------------ the simulation
def simulate_once(n, rate, theta, rng, tables):
    """one allelic partition of [n], as a sorted tuple of class sizes."""
    r = theta / 2
    lineages = [1] * n                 # number of sampled leaves below each lineage
    classes = []
    while lineages:
        b = len(lineages)
        cum, total = tables[b]
        total += b * r
        u = rng.random() * total
        if u < b * r:                  # mutation on a uniformly chosen lineage
            classes.append(lineages.pop(rng.randrange(b)))
            continue
        u -= b * r
        m = 2
        while cum[m] < u: m += 1       # merger size m, chosen with prob C(b,m) lambda_{b,m}
        idx = rng.sample(range(b), m)  # a uniformly chosen m-subset merges
        merged = sum(lineages[i] for i in idx)
        for i in sorted(idx, reverse=True): lineages.pop(i)
        lineages.append(merged)
    return tuple(sorted(classes, reverse=True))

def rate_tables(n, rate):
    tables = {1: ([0.0, 0.0], 0.0)}
    for b in range(2, n + 1):
        cum, acc = [0.0, 0.0], 0.0
        for m in range(2, b + 1):
            acc += comb(b, m) * rate(b, m); cum.append(acc)
        tables[b] = (cum, acc)
    return tables

class CorruptedEPPF(V.EPPF):
    """the recursion with the conversion factor C(n_j,i)/C(n,i) deleted and the result
    renormalised: the power check.  The same Monte Carlo counts must reject it."""
    def p(self, lam):
        lam = tuple(sorted(lam, reverse=True)); n = sum(lam)
        if (n, lam) in self.cache: return self.cache[(n, lam)]
        R, r = self.R, self.r
        rho = R.g(n) + n * r
        m = V.mult(lam); tot = F(0)
        if m.get(1, 0):
            l = list(lam); l.remove(1)
            tot += (r / rho) * m[1] * self.p(tuple(l))
        for i in range(1, n):
            gni = R.gnk(n, n - i)
            for size, a in m.items():
                if size > i:
                    l = list(lam); l.remove(size); l.append(size - i)
                    tot += (gni / rho) * a * F(size - i, n - i) * self.p(tuple(sorted(l, reverse=True)))
        self.cache[(n, lam)] = tot
        return tot

def chi2_stat(counts, probs, reps):
    return sum((counts[l] - reps * float(probs[l])) ** 2 / (reps * float(probs[l]))
               for l in probs if probs[l] > 0)

def chi2_sf(x, k):
    try:
        from scipy.stats import chi2
        return float(chi2.sf(x, k))
    except ImportError:                # Wilson-Hilferty approximation
        z = ((x / k) ** (1 / 3) - (1 - 2 / (9 * k))) / math.sqrt(2 / (9 * k))
        return 0.5 * math.erfc(z / math.sqrt(2))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=1_000_000)
    ap.add_argument("--n", type=int, default=6)
    ap.add_argument("--theta", type=float, default=1.0)
    ap.add_argument("--seed", type=int, default=20261029)
    args = ap.parse_args()
    n, theta = args.n, args.theta
    parts = list(V.partitions(n))
    out = {"n": n, "theta": theta, "reps": args.reps, "seed": args.seed, "models": {}}
    worst_p = 1.0
    for mi, (name, (rate, R)) in enumerate(MODELS.items()):
        t0 = time.time()
        rng = random.Random(args.seed + mi)
        tables = rate_tables(n, rate)
        counts = {lam: 0 for lam in parts}
        for _ in range(args.reps):
            counts[simulate_once(n, rate, theta, rng, tables)] += 1
        E = V.EPPF(R, F(theta).limit_denominator())
        exact = {lam: V.nset(lam) * E.p(lam) for lam in parts}
        assert sum(exact.values()) == 1
        chi2 = sum((counts[l] - args.reps * float(exact[l])) ** 2 / (args.reps * float(exact[l]))
                   for l in parts if exact[l] > 0)
        dof = sum(1 for l in parts if exact[l] > 0) - 1
        pval = chi2_sf(chi2, dof)
        worst_p = min(worst_p, pval)
        print(f"\n{name}   (theta = {theta}, n = {n}, {args.reps} replicates, "
              f"{time.time() - t0:.0f}s)")
        print(f"   {'partition':<16}{'exact N(l)p(l)':>16}{'Monte Carlo':>14}{'z-score':>10}")
        rows = []
        for l in parts:
            pe = float(exact[l]); pm = counts[l] / args.reps
            se = math.sqrt(pe * (1 - pe) / args.reps) if 0 < pe < 1 else 0.0
            z = (pm - pe) / se if se else 0.0
            print(f"   {str(l):<16}{pe:>16.6f}{pm:>14.6f}{z:>10.2f}")
            rows.append({"partition": list(l), "exact": str(exact[l]), "exact_float": pe,
                         "mc": pm, "se": se, "z": z})
        print(f"   chi-square = {chi2:.2f} on {dof} d.f., p-value = {pval:.3f}")
        Ec = CorruptedEPPF(R, F(theta).limit_denominator())
        bad = {lam: V.nset(lam) * Ec.p(lam) for lam in parts}
        tot = sum(bad.values()); bad = {l: v / tot for l, v in bad.items()}
        chi2_bad = chi2_stat(counts, bad, args.reps)
        print(f"   power check: against the recursion without C(n_j,i)/C(n,i), "
              f"chi-square = {chi2_bad:.3g} (rejected)" if chi2_sf(chi2_bad, dof) < 1e-6 else
              f"   power check: corrupted recursion NOT rejected, chi-square = {chi2_bad:.3g}")
        out["models"][name] = {"rows": rows, "chi2": chi2, "dof": dof, "p_value": pval,
                               "chi2_corrupted": chi2_bad}
        assert chi2_sf(chi2_bad, dof) < 1e-6, "Monte Carlo has no power against the corruption"
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    path = os.path.join(ROOT, "results", f"simulation_n{n}.json")
    json.dump(out, open(path, "w"), indent=1)
    print(f"\nwrote results/simulation_n{n}.json")
    # five independent tests at the 0.1% level: a failure means a real disagreement
    assert worst_p > 1e-3, "Monte Carlo disagrees with the EPPF recursion"
    print("Monte Carlo agrees with the EPPF recursion for every model (all p > 0.001).")

if __name__ == "__main__":
    main()
