"""v3 -- O tamanho 6 e minimo: estrutura de Gibbs em [5] (Lema 6.3) e Prop. 6.4 do manuscrito v2.

Numeracao do manuscrito v2 (Coalescent-lean-v2.tex); r = theta/2.

Afirmacoes verificadas:

 (M1) (simbolica, corpo Q(sigma, r, h1), h0 = 1; confirmacao do Lema 6.3, que o manuscrito prova
      pela consistencia para toda particao permutavel) Se h2 e h3 sao fixados pelas identidades de
      borda em n = 4 e n = 5 (R_4 = R_5 = (2-sigma)/(1-sigma)), entao u_5(4,1) = u_5(3,2) vale
      identicamente. Logo, para sigma em (0,1): Pi_5 e Gibbs de tipo sigma <=> R_4 = R_5 = (2-sigma)/(1-sigma).
 (M2) (extra; o exemplo saiu do texto na v2, substituido pela frase de escala depois da Prop. 6.4)
      Lambda = 5 delta_1 + 3 delta_{1/3}, theta = 4: (h_0..h_4) = (8, 2, 4/3, 8/9, 16/27), r = 2,
      R_4 = R_5 = 6, R_6 = 2555/401 (pela EPPF e pelas formas fechadas); Pi_4 e Pi_5 Gibbs de tipo 4/5,
      Pi_6 de tipo nenhum (setores k = 2, 3, 4 de [6] falham). A mesma lei sai de
      (5/8) delta_1 + (3/8) delta_{1/3}, theta = 1/2 (escala).
 (M3) Prop. 6.4(b) e (4.7), Bolthausen-Sznitman (Lambda = Lebesgue, h_j = 1/(j+1)), simbolico em theta:
      R_4 = (14+3theta)/4, R_5 = (46+9theta)/13, R_6 = 3(163+30theta)/137 (pela EPPF),
      R_4 - R_5 = (3theta-2)/52, nulo so em theta = 2/3. Em theta = 2/3: R_4 = R_5 = 4, Pi_4 e Pi_5
      Gibbs de tipo 2/3 (todas as particoes conferidas), R_6 = 549/137 != 4 e Pi_6 nao e Gibbs de tipo
      algum (setores k = 2, 3, 4 de [6] falham). Escala (frase depois da Prop. 6.4): com
      Lambda = (3theta/2) Lebesgue e theta qualquer (theta = 1, 5 testados), a lei de Pi_6 e a de
      (Lebesgue, theta = 2/3).

Uso:  python3 v3_n5_minimalidade.py      (segundos)
"""
import os
import sys
from fractions import Fraction as F

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eppf_exata import AllelicEPPF, edge_ratio, h_atoms, n_labelled, partitions  # noqa: E402

from sympy import QQ  # noqa: E402
from sympy.polys.fields import field  # noqa: E402

# ----------------------------------------------------------------- (M1)
K, s, r, z = field("s,r,z", QQ)
one = K(1)


def gsum(h, m):
    return sum((j + 1) * h[j] for j in range(0, m - 1))


def edge_AB(h, n):
    A = sum(3 * h[m - 2] * gsum(h, m - 1) + (m - 2) * (h[m - 3] - h[m - 2]) * (gsum(h, m - 1) + (m - 1) * r)
            for m in range(3, n + 1))
    B = 2 * sum((m - 3) * h[m - 2] * gsum(h, m - 1) for m in range(4, n + 1))
    return A, B


h = [one, z]
for n in (4, 5):
    A0, B0 = edge_AB(h + [K(0)], n)
    A1, B1 = edge_AB(h + [one], n)
    F0 = (1 - s) * (n - 3) * A0 - (2 - s) * B0
    F1 = (1 - s) * (n - 3) * A1 - (2 - s) * B1
    h.append(-F0 / (F1 - F0))
M = AllelicEPPF(h, r, one=one)
assert M.u((3, 1), s) == M.u((2, 2), s)
assert M.u((3, 1, 1), s) == M.u((2, 2, 1), s)
assert M.u((4, 1), s) == M.u((3, 2), s)
print('(M1) com R_4 = R_5 = (2-s)/(1-s), u_5(4,1) = u_5(3,2) vale identicamente (Lema 6.3)')

# ----------------------------------------------------------------- (M2)
SIG = F(4, 5)


def sectors(Mx, n, sig):
    out = {}
    for lam in partitions(n):
        out.setdefault(len(lam), set()).add(Mx.u(lam, sig))
    return out


def check_example(atoms, theta):
    hx = h_atoms(atoms, 12)
    Mx = AllelicEPPF(hx, theta / 2)
    assert [hx[j] / hx[0] * 8 for j in range(5)] == [8, 2, F(4, 3), F(8, 9), F(16, 27)]
    for n in (4, 5, 6):
        assert sum(n_labelled(lam) * Mx.p(lam) for lam in partitions(n)) == 1
    R4 = Mx.p((3, 1)) / Mx.p((2, 2))
    assert R4 == 6 and (2 - SIG) / (1 - SIG) == 6        # o unico tipo compativel com [4] e 4/5
    assert Mx.p((3, 1, 1)) / Mx.p((2, 2, 1)) == 6
    assert Mx.p((3, 1, 1, 1)) / Mx.p((2, 2, 1, 1)) == F(2555, 401)
    for n, Rn in ((4, F(6)), (5, F(6)), (6, F(2555, 401))):
        assert edge_ratio(hx, theta / 2, n) == Rn, n
    for n in (4, 5):
        assert all(len(v) == 1 for v in sectors(Mx, n, SIG).values()), n
    bad = sorted(k for k, v in sectors(Mx, 6, SIG).items() if len(v) > 1)
    assert bad == [2, 3, 4], bad
    return hx, Mx


hx, Mx = check_example([(5, 1), (3, F(1, 3))], F(4))
assert hx[:5] == [8, 2, F(4, 3), F(8, 9), F(16, 27)]
hy, My = check_example([(F(5, 8), 1), (F(3, 8), F(1, 3))], F(1, 2))
for n in (4, 5, 6):
    for lam in partitions(n):
        assert Mx.p(lam) == My.p(lam)
print('(M2) [extra, fora do texto v2] Lambda = 5 delta_1 + 3 delta_{1/3}, theta = 4: R4 = R5 = 6, R6 = 2555/401; Gibbs de tipo 4/5 em [4] e [5];'
      ' nao Gibbs em [6]')
print('     momentos h_0..h_4 =', [str(x) for x in hx[:5]], '; setores que falham em [6]: k = 2, 3, 4')

# ----------------------------------------------------------------- (M3)
K2, rr = field("r", QQ)
hbs = [K2(1) / (j + 1) for j in range(10)]
Ms = AllelicEPPF(hbs, rr, one=K2(1))
R4s = Ms.p((3, 1)) / Ms.p((2, 2))
R5s = Ms.p((3, 1, 1)) / Ms.p((2, 2, 1))
assert R4s == (7 + 3 * rr) / 2 and R5s == (46 + 18 * rr) / 13
assert R4s - R5s == (3 * rr - 1) / 26
R6s = Ms.p((3, 1, 1, 1)) / Ms.p((2, 2, 1, 1))
assert R6s == 3 * (163 + 60 * rr) / 137
K3, th = field("theta", QQ)
hbt = [K3(1) / (j + 1) for j in range(10)]
Mt = AllelicEPPF(hbt, th / 2, one=K3(1))
R4t = Mt.p((3, 1)) / Mt.p((2, 2))
R5t = Mt.p((3, 1, 1)) / Mt.p((2, 2, 1))
R6t = Mt.p((3, 1, 1, 1)) / Mt.p((2, 2, 1, 1))
assert R4t == (14 + 3 * th) / 4 and R5t == (46 + 9 * th) / 13 and R6t == 3 * (163 + 30 * th) / 137
assert R4t - R5t == (3 * th - 2) / 52
hb = [F(1, j + 1) for j in range(12)]
Mb = AllelicEPPF(hb, F(1, 3))
SIGB = F(2, 3)
for n in (4, 5, 6):
    assert sum(n_labelled(lam) * Mb.p(lam) for lam in partitions(n)) == 1
assert Mb.p((3, 1)) / Mb.p((2, 2)) == 4 and Mb.p((3, 1, 1)) / Mb.p((2, 2, 1)) == 4 and (2 - SIGB) / (1 - SIGB) == 4
for n in (4, 5):
    assert all(len(v) == 1 for v in sectors(Mb, n, SIGB).values()), n
assert sorted(k for k, v in sectors(Mb, 6, SIGB).items() if len(v) > 1) == [2, 3, 4]
assert Mb.p((3, 1, 1, 1)) / Mb.p((2, 2, 1, 1)) == F(549, 137)
for theta in (F(1), F(5)):
    Mc = AllelicEPPF([F(3, 2) * theta / (j + 1) for j in range(12)], theta / 2)
    for n in (4, 5, 6):
        for lam in partitions(n):
            assert Mc.p(lam) == Mb.p(lam), (theta, lam)
print('(M3) Bolthausen-Sznitman: R_4 - R_5 = (3theta-2)/52; em theta = 2/3, Gibbs de tipo 2/3 em [4] e [5],'
      ' R_6 = 549/137, nao Gibbs em [6] (setores k = 2, 3, 4); escala (3theta/2) Lebesgue conferida')
print('Todas as verificacoes de v3 passaram.')
