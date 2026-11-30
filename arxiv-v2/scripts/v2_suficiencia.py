"""v2 -- Familias em theta: suficiencia de K_n (Teorema 5.1) e o Corolario 4.3 do manuscrito v2.

Numeracao do manuscrito v2 (Coalescent-lean-v2.tex); r = theta/2.

Afirmacoes verificadas (aritmetica racional exata; sympy so para a identidade de Mobius):

 (S1) Teorema 5.1(ii), estrela (Lambda = c delta_1): toda particao com probabilidade positiva tem forma
      (n-k+1, 1^{k-1}) ou 1^n; a lei de Pi_n dado K_n = k nao depende de theta (n <= 7).
 (S2) Teorema 5.1(ii), Kingman (Lambda = c delta_0): a lei de Pi_n dado K_n nao depende de theta (n <= 7).
 (S3) Teorema 5.1(ii),(iv), demais medidas testadas e n = 4..8:
        P(forma (3,1^{n-3}) | K_n = n-2) = R_n / (R_n + 3(n-3)/4)
      e esse valor muda com theta (logo K_n nao e suficiente para theta).
 (S4) (extra; a formula nao esta no manuscrito) sigma^(4)(theta) = (R_4 - 2)/(R_4 - 1) e uma
      transformacao de Mobius em theta com derivada de sinal igual ao de h_2 (g_3 - 3 h_2) >= 0.
 (S5) Corolario 4.3. U31, U22 = fracoes dos subconjuntos de 4 elementos de [n] em que Pi_n restrita
      tem forma (3,1), (2,2). Calculando E[U31], E[U22] diretamente pela lei de Pi_n (n = 4..7;
      contagem de subconjuntos, sem usar consistencia):
        E[3 U31 - 8 U22] = 6 theta (g3 + theta) kappa / (rho2 rho3 rho4),  kappa = g3 - 3 h2,
      que e >= 0 e = 0 so para Kingman; identidade simbolica A4 - 2 B4 = (g3 - 3h2)(g3 + 2r)
      e a formula final em Q(h0,h1,h2,theta). Teorema 5.1(iv):
        P(forma (3,1^{n-3}) | K_n = n-2) >= 8/(3n-1), com igualdade so para Kingman (n = 4..8).

Uso:  python3 v2_suficiencia.py      (segundos)
"""
import os
import sys
from fractions import Fraction as F
from math import comb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eppf_exata import (AllelicEPPF, edge_ratio, h_atoms, h_beta, h_kingman, h_star,  # noqa: E402
                        n_labelled, partitions)

J = 16
TH1, TH2 = F(1, 3), F(5)


def conditional_given_K(h, th, n):
    M = AllelicEPPF(h, th / 2)
    PK = {}
    for lam in partitions(n):
        PK[len(lam)] = PK.get(len(lam), F(0)) + n_labelled(lam) * M.p(lam)
    return {lam: M.p(lam) / PK[len(lam)] for lam in partitions(n)}, M


for c in (F(1), F(2)):
    hs = h_star(J, c)
    for n in range(2, 8):
        c1, M1 = conditional_given_K(hs, TH1, n)
        c2, _ = conditional_given_K(hs, TH2, n)
        assert c1 == c2, ('estrela', c, n)
        for lam in partitions(n):
            shape_ok = (lam == (1,) * n) or (lam == (n - len(lam) + 1,) + (1,) * (len(lam) - 1))
            assert (M1.p(lam) > 0) == shape_ok, (c, lam)
print('(S1) estrela: so formas (n-k+1,1^{k-1}); lei condicional dado K_n livre de theta (n<=7)')

for c in (F(1), F(3)):
    hk = h_kingman(J, c)
    for n in range(2, 8):
        assert conditional_given_K(hk, TH1, n)[0] == conditional_given_K(hk, TH2, n)[0]
print('(S2) Kingman: lei condicional dado K_n livre de theta (n<=7)')

OTHERS = {
    'Bolthausen-Sznitman': h_beta(1, 1, J),
    'Beta(1/2,3/2)': h_beta(F(1, 2), F(3, 2), J),
    'delta0+delta1': h_atoms([(1, 0), (1, 1)], J),
    '5d1+3d(1/3)': h_atoms([(5, 1), (3, F(1, 3))], J),
    'Beta(3/2,1/2)': h_beta(F(3, 2), F(1, 2), J),
}
for name, h in OTHERS.items():
    for n in range(4, 9):
        vals = []
        for th in (TH1, TH2):
            cond, M = conditional_given_K(h, th, n)
            lam3 = (3,) + (1,) * (n - 3)
            P3 = n_labelled(lam3) * cond[lam3]
            R = edge_ratio(h, th / 2, n)
            assert P3 == R / (R + F(3 * (n - 3), 4)), (name, n)
            vals.append(P3)
        assert vals[0] < vals[1], (name, n)
print('(S3) demais medidas: P(3,1^{n-3} | K_n=n-2) = R_n/(R_n + 3(n-3)/4), estritamente crescente em theta (n=4..8)')

from sympy import QQ  # noqa: E402
from sympy.polys.fields import field  # noqa: E402
K, h0, h1, h2, th = field("h0,h1,h2,theta", QQ)
g3 = h0 + 2 * h1
R4 = 2 + (g3 - 3 * h2) * (g3 + th) / (2 * g3 * h2)
sig3 = (R4 - 2) / (R4 - 1)
assert sig3 == (g3 + th) * (g3 - 3 * h2) / (g3 * (g3 - h2) + th * (g3 - 3 * h2))
# derivada em theta de (A + B th)/(C + D th) = (B C - A D)/(C + D th)^2
A_, B_, C_, D_ = g3 * (g3 - 3 * h2), (g3 - 3 * h2), g3 * (g3 - h2), (g3 - 3 * h2)
assert B_ * C_ - A_ * D_ == 2 * g3 * h2 * (g3 - 3 * h2)
print('(S4) [extra] sigma^(4)(theta) = (g3+theta)(g3-3h2)/(g3(g3-h2)+theta(g3-3h2)); derivada com sinal de h2(g3-3h2)')

# ---------------------------------------------------------------- (S5)
g3s = h0 + 2 * h1
rr = th / 2
rho2, rho3, rho4 = h0 + 2 * rr, g3s + 3 * rr, h0 + 2 * h1 + 3 * h2 + 4 * rr
A4 = 3 * h1 * h0 + (h0 - h1) * rho2 + 3 * h2 * g3s + 2 * (h1 - h2) * rho3   # definicao de A_n, n = 4
B4 = 2 * h2 * g3s                                                          # definicao de B_n, n = 4
assert A4 - 2 * B4 == (g3s - 3 * h2) * (g3s + 2 * rr)
P1_4 = 24 * rr ** 3 / (rho2 * rho3 * rho4)
p31, p22 = P1_4 * A4 / (24 * rr ** 2), P1_4 * B4 / (24 * rr ** 2)
assert 12 * (p31 - 2 * p22) == 6 * th * (g3s + th) * (g3s - 3 * h2) / (rho2 * rho3 * rho4)


def u_stats_expectation(h, theta, n):
    """E[U31], E[U22] pela lei de Pi_n, contando os 4-subconjuntos de cada particao."""
    M = AllelicEPPF(h, theta / 2)
    e31 = e22 = F(0)
    for lam in partitions(n):
        w = n_labelled(lam) * M.p(lam)
        c31 = sum(comb(x, 3) * (n - x) for x in lam)
        c22 = sum(comb(lam[i], 2) * comb(lam[j], 2) for i in range(len(lam)) for j in range(i + 1, len(lam)))
        e31 += w * c31
        e22 += w * c22
    return e31 / comb(n, 4), e22 / comb(n, 4)


ALL = dict(OTHERS)
ALL['Kingman'] = h_kingman(J, F(1))
ALL['Kingman c=3'] = h_kingman(J, F(3))
ALL['estrela'] = h_star(J, F(1))
for name, h in ALL.items():
    is_k = name.startswith('Kingman')
    g3 = h[0] + 2 * h[1]
    kappa = g3 - 3 * h[2]
    for theta in (TH1, F(1), TH2):
        r = theta / 2

        def rho(b):
            return sum((j + 1) * h[j] for j in range(b - 1)) + b * r
        target = 6 * theta * (g3 + theta) * kappa / (rho(2) * rho(3) * rho(4))
        for n in range(4, 8):
            e31, e22 = u_stats_expectation(h, theta, n)
            stat = 3 * e31 - 8 * e22
            assert stat == target, (name, theta, n)
            assert stat >= 0 and ((stat == 0) == is_k), (name, theta, n)
        for n in range(4, 9):
            cond, _ = conditional_given_K(h, theta, n)
            lam3 = (3,) + (1,) * (n - 3)
            P3 = n_labelled(lam3) * cond[lam3]
            bound = F(8, 3 * n - 1)
            assert P3 >= bound and ((P3 == bound) == is_k), (name, theta, n)
print('(S5) E[3U31 - 8U22] = 6 theta (g3+theta)(g3-3h2)/(rho2 rho3 rho4) (simbolico e exato, n=4..7, '
      '8 medidas, 3 thetas); = 0 so para Kingman; P(3,1^{n-3} | K_n=n-2) >= 8/(3n-1), igualdade so Kingman')
print('Todas as verificacoes de v2 passaram.')
