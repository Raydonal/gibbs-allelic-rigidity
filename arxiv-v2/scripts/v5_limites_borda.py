"""v5 -- Secao 7 do manuscrito v2: identidades exatas dos limites do indice de borda e a Tabela 1.

Numeracao do manuscrito v2 (Coalescent-lean-v2.tex); r = theta/2.

Afirmacoes verificadas (identidades exatas; a tabela e conferida valor a valor, sem afirmar limites):

 (L1) (extra; a v2 prova a Prop. 7.2(b),(d) para densidades f(x) ~ C x^{1-alpha} e nao usa estas formulas)
      Lambda = Beta(2-alpha, alpha) (probabilidade), como funcoes racionais de alpha:
        h_j = (alpha)_j / (j+1)!,  h_{m-3} - h_{m-2} = (2-alpha) (alpha)_{m-3} / (m-1)!,
        g_m = (alpha+1)_{m-2} / (m-2)!.
 (L2) Prop. 7.2: algebra das constantes. Com L = C Gamma(2-alpha):
        (b) [(5-alpha) L^2/(alpha(2alpha-1))] / [L^2/alpha^2] = alpha(5-alpha)/(2alpha-1) =: R,
            (R-2)/(R-1) = sigma_star(alpha) = (2-alpha)(1+alpha)/(1+3alpha-alpha^2);
        (d) [r(2-alpha) L/alpha] / [L^2/alpha^2] = r alpha (2-alpha) / L;
        Beta(2-alpha, alpha): C = 1/B(2-alpha, alpha), L = 1/Gamma(alpha), r alpha(2-alpha)/L =
            r (2-alpha) Gamma(alpha+1);
        Gamma(3-alpha) = (2-alpha) Gamma(2-alpha) (constante da diferenca h_j - h_{j+1});
        sigma_star(alpha) - (2-alpha) = -alpha(2-alpha)^2/(1+3alpha-alpha^2), 1+3alpha-alpha^2 = 3+(alpha-1)(2-alpha);
        (c) (2+r)/(3+r) = (4+theta)/(6+theta).
 (L3) Tabela 1: sigma^(n) = (R_n-2)/(R_n-1) em n = 4, 10, 100, 1000 para as seis linhas; cada valor exato e
      afirmado igual ao valor de 4 casas impresso (|valor - impresso| <= 1/20000). Coluna "limit":
      5/13 = sigma_star(3/2), 5/7 e 9/11 = (4+theta)/(6+theta) em theta = 1 e 5, e os decimais impressos
      0.3846, 0.7143, 0.8182 (|limite - impresso| <= 1/20000).
 (L4) (conferencia do Lema 7.1, que o texto prova) P(K_n >= n-2) = p(1^n)[1 + g_n/(2r) + A_n/(6r^2) + B_n/(8r^2)]
      (formas fechadas do Teorema 4.1 e contagens C(n,2), C(n,3), 3C(n,4)) e nao crescente em n
      (n = 4..80, seis medidas, dois thetas) e igual a soma direta pela recursao para n <= 8.

Uso:  python3 v5_limites_borda.py      (menos de um minuto)
"""
import os
import sys
from fractions import Fraction as F

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eppf_exata import AllelicEPPF, edge_closed_forms, h_atoms, h_beta, n_labelled, partitions  # noqa: E402

import sympy as sp  # noqa: E402

al = sp.symbols('alpha', positive=True)


def rf(x, m):
    return sp.prod([x + i for i in range(m)]) if m > 0 else sp.Integer(1)


hB = [rf(al, j) / sp.factorial(j + 1) for j in range(21)]
# momentos de Beta(2-alpha, alpha): E[(1-X)^j] = (alpha)_j / (2)_j
for j in range(21):
    assert sp.cancel(hB[j] - rf(al, j) / rf(2, j)) == 0
for m in range(3, 21):
    assert sp.cancel(hB[m - 3] - hB[m - 2] - (2 - al) * rf(al, m - 3) / sp.factorial(m - 1)) == 0
for m in range(2, 21):
    gm = sum((j + 1) * hB[j] for j in range(m - 1))
    assert sp.cancel(gm - rf(al + 1, m - 2) / sp.factorial(m - 2)) == 0
for alpha in (F(3, 2), F(1, 2), F(5, 4)):
    hq = h_beta(2 - alpha, alpha, 21)
    for j in range(21):
        assert hq[j] == F(str(hB[j].subs(al, sp.Rational(alpha.numerator, alpha.denominator))))
print('(L1) Beta(2-alpha,alpha): formulas fechadas de h_j, h_{m-3}-h_{m-2} e g_m conferem')

R = al * (5 - al) / (2 * al - 1)
sstar = (2 - al) * (1 + al) / (1 + 3 * al - al ** 2)
assert sp.cancel((R - 2) / (R - 1) - sstar) == 0
assert sp.cancel(sstar - (2 - al) + al * (2 - al) ** 2 / (1 + 3 * al - al ** 2)) == 0
# positividade do denominador em [1,2]: 1 + 3a - a^2 = 3 + (a-1)(2-a) >= 3
assert sp.expand(1 + 3 * al - al ** 2 - (3 + (al - 1) * (2 - al))) == 0
Lc, Cc, th = sp.symbols('L C theta', positive=True)
rr = th / 2
Rb = ((5 - al) * Lc ** 2 / (al * (2 * al - 1))) / (Lc ** 2 / al ** 2)
assert sp.simplify(Rb - R) == 0
Rd = (rr * (2 - al) * Lc / al) / (Lc ** 2 / al ** 2)
assert sp.simplify(Rd - rr * al * (2 - al) / Lc) == 0
Cbeta = sp.gamma(2) / (sp.gamma(2 - al) * sp.gamma(al))       # 1/B(2-alpha, alpha)
Lbeta = Cbeta * sp.gamma(2 - al)
assert sp.simplify(Lbeta - 1 / sp.gamma(al)) == 0
assert sp.simplify(sp.gammasimp(rr * al * (2 - al) / Lbeta - rr * (2 - al) * sp.gamma(al + 1))) == 0
assert sp.simplify(sp.gammasimp(sp.gamma(3 - al) - (2 - al) * sp.gamma(2 - al))) == 0
assert sp.simplify((2 + rr) / (3 + rr) - (4 + th) / (6 + th)) == 0
print('(L2) sigma_star(alpha) = (2-a)(1+a)/(1+3a-a^2) e sigma_star - (2-a) = -a(2-a)^2/(1+3a-a^2);'
      ' 1+3a-a^2 = 3+(a-1)(2-a) >= 3 em [1,2]')


def sigma_path(hfun, r, checkpoints):
    """sigma^(n) exato nos checkpoints, com somas incrementais."""
    out = {}
    N = max(checkpoints)
    g_prev = F(0)          # g_{m-1}
    A = F(0)
    B = F(0)
    h = [hfun(j) for j in range(N)]
    g = [F(0), F(0)]       # g_0, g_1 (nao usados)
    for m in range(2, N + 1):
        g.append(g[-1] + (m - 1) * h[m - 2])     # g_m
    for n in range(3, N + 1):
        m = n
        A += 3 * h[m - 2] * g[m - 1] + (m - 2) * (h[m - 3] - h[m - 2]) * (g[m - 1] + (m - 1) * r)
        if m >= 4:
            B += 2 * (m - 3) * h[m - 2] * g[m - 1]
        if n in checkpoints:
            Rn = (n - 3) * A / B
            out[n] = (Rn - 2) / (Rn - 1)
    return out


CPS = (4, 10, 100, 1000)
hb32 = h_beta(F(1, 2), F(3, 2), 1001)
hbs = [F(1, j + 1) for j in range(1001)]
hd = h_beta(F(3, 2), F(1, 2), 1001)
h01 = h_atoms([(1, 0), (1, 1)], 3)
cases = [
    ('delta0+delta1, theta=1          (limite 0)', lambda j: F(1) if j else F(2), F(1, 2),
     ('0.3846', '0.0553', '0.0004', '0.0000')),
    ('Beta(1/2,3/2) [a=3/2], theta=1   (limite 5/13 = 0.3846)', lambda j: hb32[j], F(1, 2),
     ('0.4118', '0.4059', '0.3946', '0.3883')),
    ('Beta(1/2,3/2) [a=3/2], theta=5   (limite 5/13 = 0.3846)', lambda j: hb32[j], F(5, 2),
     ('0.6000', '0.5318', '0.4400', '0.4037')),
    ('Bolthausen-Sznitman, theta=1     (limite 5/7 = 0.7143)', lambda j: hbs[j], F(1, 2),
     ('0.6923', '0.6917', '0.7070', '0.7129')),
    ('Bolthausen-Sznitman, theta=5     (limite 9/11 = 0.8182)', lambda j: hbs[j], F(5, 2),
     ('0.8400', '0.8218', '0.8166', '0.8177')),
    ('Beta(3/2,1/2) [a=1/2], theta=1   (limite 1)', lambda j: hd[j], F(1, 2),
     ('0.8824', '0.8908', '0.9391', '0.9715')),
]
print('(L3) valores exatos de sigma^(n), conferidos com a tabela do manuscrito (4 casas):')
for label, hf, r, printed in cases:
    vals = sigma_path(hf, r, CPS)
    for n, t in zip(CPS, printed):
        assert abs(vals[n] - F(t)) <= F(1, 20000), (label, n, float(vals[n]), t)
    print('   %-58s' % label, '  '.join('n=%d: %.4f' % (n, float(vals[n])) for n in CPS))
assert F(5, 13) == (2 - F(3, 2)) * (1 + F(3, 2)) / (1 + 3 * F(3, 2) - F(3, 2) ** 2)
assert F(5, 7) == (4 + F(1)) / (6 + F(1)) and F(9, 11) == (4 + F(5)) / (6 + F(5))
for lim, printed in ((F(5, 13), '0.3846'), (F(5, 7), '0.7143'), (F(9, 11), '0.8182')):
    assert abs(lim - F(printed)) <= F(1, 20000), (lim, printed)
print('     coluna limit: 5/13, 5/7 = (4+1)/(6+1), 9/11 = (4+5)/(6+5); decimais 0.3846, 0.7143, 0.8182 conferem')

# ----------------------------------------------------------------- (L4) Lema 7.1 (conferencia)
J4 = 90
L4_MEASURES = {
    'Kingman': [F(1)] * J4,
    'estrela': [F(1)] + [F(0)] * (J4 - 1),
    'Bolthausen-Sznitman': [F(1, j + 1) for j in range(J4)],
    'Beta(1/2,3/2)': h_beta(F(1, 2), F(3, 2), J4),
    'delta0+delta1': h_atoms([(1, 0), (1, 1)], J4),
    '5d1+3d(1/3)': h_atoms([(5, 1), (3, F(1, 3))], J4),
}


def p_edge(h, r, n):
    d, c, a, b = edge_closed_forms(h, r, n)
    return d + (n * (n - 1) // 2) * c + (n * (n - 1) * (n - 2) // 6) * a + 3 * (n * (n - 1) * (n - 2) * (n - 3) // 24) * b


for name, hh in L4_MEASURES.items():
    for theta in (F(1), F(5)):
        r = theta / 2
        g = lambda m: sum((j + 1) * hh[j] for j in range(m - 1))
        prev = None
        for n in range(4, 81):
            d, c, a, b = edge_closed_forms(hh, r, n)
            A = a * n * (n - 1) * (n - 2) / d * r ** 2
            B = b * n * (n - 1) * (n - 2) * (n - 3) / d * r ** 2
            val = p_edge(hh, r, n)
            assert val == d * (1 + g(n) / (2 * r) + A / (6 * r ** 2) + B / (8 * r ** 2))
            if n <= 8:
                Mx = AllelicEPPF(hh, r)
                direct = sum(n_labelled(lam) * Mx.p(lam) for lam in partitions(n) if len(lam) >= n - 2)
                assert direct == val, (name, theta, n)
            assert prev is None or val <= prev, (name, theta, n)
            prev = val
print('(L4) P(K_n >= n-2) pelas formas fechadas = soma direta (n <= 8) e nao crescente (n = 4..80)')
print('Todas as verificacoes de v5 passaram.')
