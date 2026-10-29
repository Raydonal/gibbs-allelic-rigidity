#!/usr/bin/env python3
"""
Figures for the repository (none of them is in the paper).

    python3 figures/make_figures.py          # ~2 min; writes figures/*.png and *.pdf

  fig1_simulation    Monte Carlo against the EPPF recursion at n = 6 (needs
                     results/simulation_n6.json from simulation/simulate_allelic.py)
  fig2_defect        log10 Def_6(sigma, theta, h1) over the whole box, from the certificate
  fig3_coefficients  the coefficients of N and D: every one is a positive integer
  fig4_exponents     sigma_star(alpha) against 2 - alpha, and the roots of O_n = 0
  fig5_windows       the difference windows H_12(sigma, theta) and the residuals eps_6..8

Every value plotted is computed here, from data/ or from verify/verify_paper.py; the
floating-point evaluation of N/D is stable because all coefficients are positive (no
cancellation can occur).
"""
import json, os, sys
from fractions import Fraction as F
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "verify"))
import verify_paper as V

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 200, "figure.dpi": 100})

def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(HERE, f"{name}.{ext}"), bbox_inches="tight")
    plt.close(fig)
    print("wrote figures/%s.{png,pdf}" % name)

def load_cert(fname):
    cert = json.load(open(os.path.join(ROOT, "data", fname)))
    out = {}
    for nm in ("N", "D"):
        e = np.array([t[0] for t in cert[nm]["terms"]], dtype=float)
        # log-coefficients keep huge integers inside double range
        lc = np.array([np.log(float(t[1])) if t[1] < 10**300 else
                       np.log(10) * (len(str(t[1])) - 1) for t in cert[nm]["terms"]])
        out[nm] = (e, lc, [int(t[1]) for t in cert[nm]["terms"]])
    return out

def eval_log(poly, a, b, c):
    """log of a positive-coefficient polynomial at positive (a,b,c), via log-sum-exp."""
    e, lc, _ = poly
    L = lc[:, None] + e[:, 0:1] * np.log(a)[None, :] + e[:, 1:2] * np.log(b)[None, :] \
        + e[:, 2:3] * np.log(c)[None, :]
    m = L.max(axis=0)
    return m + np.log(np.exp(L - m).sum(axis=0))

def log10_def6(cert, sigma, theta, h1):
    a, b, c = sigma / (1 - sigma), theta, h1 / (1 - h1)
    return (eval_log(cert["N"], a, b, c) - eval_log(cert["D"], a, b, c)) / np.log(10)

# --------------------------------------------------------------------------- 1
def fig1():
    path = os.path.join(ROOT, "results", "simulation_n6.json")
    if not os.path.exists(path):
        print("fig1 skipped: run simulation/simulate_allelic.py first"); return
    sim = json.load(open(path))
    models = list(sim["models"])
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.6), gridspec_kw={"width_ratios": [1.5, 1]})
    ax = axes[0]
    labels = [",".join(map(str, r["partition"])) for r in sim["models"][models[0]]["rows"]]
    x = np.arange(len(labels)); w = 0.8 / len(models)
    for i, mname in enumerate(models):
        rows = sim["models"][mname]["rows"]
        ex = np.array([r["exact_float"] for r in rows]); mc = np.array([r["mc"] for r in rows])
        se = np.array([r["se"] for r in rows])
        ax.bar(x + (i - (len(models) - 1) / 2) * w, ex, w, alpha=0.35, label=None, color=f"C{i}")
        ax.errorbar(x + (i - (len(models) - 1) / 2) * w, mc, yerr=3 * se, fmt="o", ms=2.5,
                    color=f"C{i}", label=mname, lw=0.8)
    ax.set_yscale("log"); ax.set_xticks(x); ax.set_xticklabels(labels, rotation=60, fontsize=7)
    ax.set_ylabel(r"$P(\Pi_6$ has block sizes $\lambda)$")
    ax.set_title("exact (bars) vs Monte Carlo (points, $\\pm3$ s.e.), n = 6, "
                 f"{sim['reps']:,} replicates", fontsize=8)
    ax.legend(fontsize=6.5, frameon=False, ncol=2)
    ax = axes[1]
    for i, mname in enumerate(models):
        z = [r["z"] for r in sim["models"][mname]["rows"]]
        ax.plot(z, np.arange(len(z)) + (i - 2) * 0.12, "o", ms=3, color=f"C{i}",
                label=f"{mname}: p = {sim['models'][mname]['p_value']:.2f}")
    ax.axvspan(-2, 2, color="0.9", zorder=0); ax.axvline(0, color="0.5", lw=0.6)
    ax.set_yticks(np.arange(len(labels))); ax.set_yticklabels(labels, fontsize=7)
    ax.set_xlabel("z-score (MC - exact) / s.e.")
    ax.legend(fontsize=6, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5))
    fig.tight_layout(); save(fig, "fig1_simulation")

# --------------------------------------------------------------------------- 2
def fig2():
    cert = load_cert("certificate-d3.json")
    s = np.linspace(0.005, 0.995, 200); z = np.linspace(0.0005, 0.9995, 200)
    S, Z = np.meshgrid(s, z)
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.2), sharey=True)
    for ax, th in zip(axes, (0.5, 1.0, 3.0)):
        val = log10_def6(cert, S.ravel(), np.full(S.size, th), Z.ravel()).reshape(S.shape)
        im = ax.pcolormesh(S, Z, val, shading="auto", cmap="viridis", vmin=-9, vmax=0)
        cs = ax.contour(S, Z, val, levels=[-8, -6, -4, -3, -2, -1], colors="w", linewidths=0.5)
        ax.clabel(cs, fmt="%d", fontsize=6)
        ax.set_title(rf"$\theta={th:g}$"); ax.set_xlabel(r"$\sigma$")
    axes[0].set_ylabel(r"$h_1$")
    fig.colorbar(im, ax=axes, label=r"$\log_{10}\mathcal{D}_6(\sigma,\theta,h_1)$", shrink=0.9)
    fig.suptitle(r"The Gibbs defect $\mathcal{D}_6=N/D$ is positive on the whole box "
                 r"(certificate of Theorem 5.10)", fontsize=9, y=1.02)
    save(fig, "fig2_defect")
    # the small-sigma law  D_6 ~ sigma^2 A_2(theta, h1)
    fig, ax = plt.subplots(figsize=(4.4, 3.2))
    sig = np.logspace(-4, np.log10(0.95), 120)
    for th, z0 in ((0.5, 0.5), (1.0, 0.1), (1.0, 0.9), (3.0, 0.5)):
        g = 1 + 2 * z0; t = th
        A2 = t**2 * g**4 * (729*t**4 + 3024*t**3*g + 4536*t**2*g**2 + 2880*t*g**3 + 635*g**4) / \
             (270 * (t+1) * (t+g)**3 * (3*t+2*g) * (3*t+4*g)**3 * (3*t+5*g)**2)
        d = 10 ** log10_def6(cert, sig, np.full(sig.size, th), np.full(sig.size, z0))
        ax.loglog(sig, d / (sig**2 * A2), label=rf"$\theta={th:g},\ h_1={z0:g}$")
    ax.axhline(1, color="0.5", lw=0.6)
    ax.set_xlabel(r"$\sigma$"); ax.set_ylabel(r"$\mathcal{D}_6/(\sigma^2A_2)$")
    ax.set_title(r"eq. (46): $\mathcal{D}_6=\sigma^2A_2+O(\sigma^3)$", fontsize=8)
    ax.legend(fontsize=6.5, frameon=False)
    save(fig, "fig2b_small_sigma")

# --------------------------------------------------------------------------- 3
def fig3():
    fig, axes = plt.subplots(1, 2, figsize=(8, 3))
    for ax, (fname, title) in zip(axes, (("certificate-d3.json", r"$0<\sigma<1$ (Thm 5.10)"),
                                          ("certificate-d3-negative.json", r"$\sigma<0$ (Thm 5.11)"))):
        cert = load_cert(fname)
        for nm, col in (("N", "C0"), ("D", "C1")):
            lg = np.array([np.log10(float(x)) if x < 10**300 else len(str(x)) - 1 for x in cert[nm][2]])
            ax.hist(lg, bins=40, alpha=0.6, color=col,
                    label=f"{nm}: {len(lg)} terms, min {min(cert[nm][2])}")
        ax.set_xlabel(r"$\log_{10}$ coefficient"); ax.set_title(title, fontsize=9)
        ax.legend(fontsize=7, frameon=False)
    axes[0].set_ylabel("number of monomials")
    fig.suptitle("Every coefficient of N and D is a positive integer", fontsize=9, y=1.02)
    fig.tight_layout(); save(fig, "fig3_coefficients")

# --------------------------------------------------------------------------- 4
def fig4():
    al = np.linspace(1.02, 1.98, 49)
    fig, ax = plt.subplots(figsize=(4.6, 3.3))
    ax.plot(al, 2 - al, "k--", lw=1, label=r"$2-\alpha$ ($\sigma$-diversity)")
    ax.plot(al, [float(V.sigma_star(F(x).limit_denominator(1000))) for x in al], "k-", lw=1.2,
            label=r"$\sigma_\star(\alpha)$ (obstruction, $n\to\infty$)")
    for n, mk in ((4, "o"), (50, "s"), (1000, "^")):
        ys = [V.sigma_at_level(F(x).limit_denominator(1000), F(1), n) for x in al[::4]]
        ax.plot(al[::4], [float(y) for y in ys], mk, ms=3.5, mfc="none",
                label=rf"root of $\mathcal{{O}}_{{{n}}}=0$, Beta$(2-\alpha,\alpha)$, $\theta=1$")
    ax.set_xlabel(r"$\alpha$"); ax.set_ylabel(r"$\sigma$")
    ax.set_title("The two exponents meet only at Kingman ($\\alpha=2$)", fontsize=8)
    ax.legend(fontsize=6.3, frameon=False)
    save(fig, "fig4_exponents")

# --------------------------------------------------------------------------- 5
def fig5():
    sig = [F(1, 20), F(1, 10), F(1, 5), F(3, 10), F(2, 5), F(1, 2), F(3, 5), F(7, 10), F(4, 5)]
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.3))
    for th, col in ((F(1, 2), "C0"), (F(1), "C1"), (F(3), "C2")):
        lo, hi, e6, e7, e8 = [], [], [], [], []
        for s in sig:
            L, R = V.H_J(s, th, 12)
            lo.append(float(L)); hi.append(float(R))
            hL = F(L).limit_denominator(10**12)
            e6.append(float(V.eps_n(s, th, hL, 6)))
            if th == 1:
                e7.append(float(V.eps_n(s, th, hL, 7))); e8.append(float(V.eps_n(s, th, hL, 8)))
        xs = [float(s) for s in sig]
        axes[0].fill_between(xs, lo, hi, color=col, alpha=0.4, lw=0)
        axes[0].plot(xs, lo, color=col, lw=0.8, label=rf"$\theta={th}$")
        axes[0].plot(xs, hi, color=col, lw=0.8)
        axes[1].semilogy(xs, e6, "o-", color=col, ms=3, lw=0.8, label=rf"$\varepsilon_6$, $\theta={th}$")
        if th == 1:
            axes[1].semilogy(xs, e7, "s--", color=col, ms=3, lw=0.8, label=r"$\varepsilon_7$, $\theta=1$")
            axes[1].semilogy(xs, e8, "^:", color=col, ms=3, lw=0.8, label=r"$\varepsilon_8$, $\theta=1$")
    axes[0].plot([0], [1], "ko", ms=3); axes[0].annotate(r"$\sigma=0$: $\{1\}$", (0, 1), (0.05, 0.98), fontsize=7)
    axes[0].set_xlabel(r"$\sigma$"); axes[0].set_ylabel(r"$h_1$")
    axes[0].set_title(r"difference windows $\mathcal{H}_{12}(\sigma,\theta)$ (sector $d=2$ alone)", fontsize=8)
    axes[0].legend(fontsize=7, frameon=False)
    axes[1].set_xlabel(r"$\sigma$"); axes[1].set_ylabel("residual at the left endpoint")
    axes[1].set_title(r"residuals $\varepsilon_n$: positive, and growing with $n$", fontsize=8)
    axes[1].legend(fontsize=6.5, frameon=False)
    fig.tight_layout(); save(fig, "fig5_windows")

if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "2", "3", "4", "5"]
    for w in which: globals()[f"fig{w}"]()
