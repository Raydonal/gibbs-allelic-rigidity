"""v1 -- Recursao EPPF (Prop. 2.2), formas fechadas da borda (Teorema 4.1) e a desigualdade R_n >= 2.

Numeracao do manuscrito v2 (Coalescent-lean-v2.tex). No manuscrito os enunciados usam theta; aqui
r = theta/2 e a taxa de mutacao por linhagem, como nas provas do manuscrito.

Afirmacoes verificadas (aritmetica racional exata; sympy so no bloco simbolico):

 (R1) A recursao (2.4) (forma "por subconjunto") coincide com a forma com o fator de conversao
      C(n_j,i)/C(n,i) da versao AOP e com uma forca bruta independente sobre linhagens rotuladas
      (n <= 5); a normalizacao sum N(lam) p(lam) = 1 vale (n <= 7); Lambda = c delta_0 da a
      formula de Ewens com parametro theta/c (Cor. 2.3; n <= 7).
 (R2) Formas fechadas da borda (Teorema 4.1(a)): para todo n >= 4,
        p(1^n)            = prod_{m=2}^n m r / rho_m,
        p(2,1^{n-2})      = p(1^n) g_n / (n(n-1) r),
        p(3,1^{n-3})      = p(1^n) A_n / (n(n-1)(n-2) r^2),
        p(2,2,1^{n-4})    = p(1^n) B_n / (n(n-1)(n-2)(n-3) r^2),
      com A_n = sum_{m=3}^n [3 h_{m-2} g_{m-1} + (m-2)(h_{m-3}-h_{m-2}) rho_{m-1}],
          B_n = 2 sum_{m=4}^n (m-3) h_{m-2} g_{m-1}
      (as somas \cA_n, \cB_n de (4.1); no codigo, A e B ja vem divididos por r^2).
      Verificado como IDENTIDADE simbolica em (h_0..h_5, r) para n = 4..7 e em pontos
      racionais para n = 4..9 (varias medidas e thetas).
 (R3) Teorema 4.1(d): R_4 = 2 + (g_3 - 3h_2)(g_3 + theta) / (2 g_3 h_2) (identidade simbolica).
 (R4) Prova do Teorema 4.1(b), (4.6): as somas parciais S_M de gamma_m nu_m
      (nu_m = 3(n-3) - 4(m-3), gamma_m = (m-1)(m-2)/2) sao >= 0 e S_n = 0 (n <= 400);
      a identidade (n-3)A_n - 2B_n = sum_m nu_m h_{m-2} g_{m-1}
      + (n-3) sum_m (m-2)(h_{m-3}-h_{m-2}) rho_{m-1} vale (simbolica, n <= 9).
      Kingman: R_n = 2; demais medidas testadas: R_n > 2 (n <= 30).
 (R5) Teorema 4.1(c): R_n e afim em theta: R_n = (n-3)(X_n + r Y_n)/B_n, Y_n > 0 salvo Kingman.
 (R6) (4.7) e Prop. 7.2(c), Bolthausen-Sznitman:
      R_n = (n-3)[(n-2)(4+r) - 4H_{n-1} + 4] / [(n-3)(n-4) + 4H_{n-1} - 6]   (n = 4..60, exato).
 (R7) Secao 8, segunda questao: para Lambda = delta_{1/2} (h_j = 2^{-j}) e theta = 1,
      p_6(4,2)/p_6(3,3) = 3633/2554 < 3/2, pela recursao e por forca bruta sobre linhagens rotuladas
      (particoes {1,2,3,6},{4,5} e {1,2,3},{4,5,6}).

Uso:  python3 v1_recursao_e_borda.py      (alguns segundos; sympy no bloco R2/R3/R4 simbolico)
"""
import os
import sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import comb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eppf_exata import (AllelicEPPF, edge_closed_forms, edge_ratio, h_atoms, h_beta,  # noqa: E402
                        h_kingman, h_star, n_labelled, partitions, rising)

J = 64
MEASURES = {
    'Kingman': h_kingman(J),
    'Kingman c=3': h_kingman(J, F(3)),
    'estrela': h_star(J),
    'Bolthausen-Sznitman': h_beta(1, 1, J),
    'Beta(1/2,3/2)': h_beta(F(1, 2), F(3, 2), J),
    'Beta(3/2,1/2)': h_beta(F(3, 2), F(1, 2), J),
    'delta0+delta1': h_atoms([(1, 0), (1, 1)], J),
    '5d1+3d(1/3)': h_atoms([(5, 1), (3, F(1, 3))], J),
    'tres atomos': h_atoms([(F(1, 3), 0), (F(1, 2), F(1, 2)), (F(1, 6), F(9, 10))], J),
}
THETAS = [F(1, 3), F(1), F(5)]


# ----------------------------------------------------------------- (R1) ancoras
def eppf_conversion_form(h, r):
    """Forma do artigo AOP v14 / SPA v2 (thm:eppf-recursion): taxas g_{n,n-i} e fator (n_j-i)/(n-i) C(n_j,i)/C(n,i)."""
    def gnk(n, k):
        return comb(n, k - 1) * sum((-1) ** a * comb(n - k - 1, a) * h[k - 1 + a] for a in range(0, n - k))

    @lru_cache(maxsize=None)
    def p(lam):
        n = sum(lam)
        if n == 1:
            return F(1)
        rho = sum((j + 1) * h[j] for j in range(n - 1)) + n * r
        tot = F(0)
        if 1 in lam:
            rest = list(lam)
            rest.remove(1)
            tot += lam.count(1) * r * p(tuple(rest))
        for i in range(1, n):
            for j, x in enumerate(lam):
                if x > i:
                    new = list(lam)
                    new[j] = x - i
                    tot += gnk(n, n - i) * F(x - i, n - i) * F(comb(x, i), comb(n, i)) * p(tuple(sorted(new, reverse=True)))
        return tot / rho
    return p


def brute_force(h, r, blocks):
    """Probabilidade da particao alelica 'blocks' (lista de conjuntos de [n]) por analise do primeiro
    passo sobre linhagens rotuladas: estado = conjunto de linhagens ativas (cada uma um conjunto de
    folhas). Mutacao numa linhagem a congela (tem de ser exatamente um bloco); fusao de um conjunto S
    de m linhagens tem taxa lam(b,m)."""
    blocks = [frozenset(B) for B in blocks]
    blk = {i: B for B in blocks for i in B}

    def lam_rate(b, m):
        return sum((-1) ** i * comb(m - 2, i) * h[b - m + i] for i in range(0, m - 1))

    @lru_cache(maxsize=None)
    def f(state):
        b = len(state)
        if b == 1:
            return F(1) if state[0] in blocks else F(0)
        total = b * r
        num = F(0)
        for L in state:
            if L in blocks:
                rest = tuple(sorted((x for x in state if x != L), key=min))
                num += r * f(rest) if rest else r
        for m in range(2, b + 1):
            rate = lam_rate(b, m)
            for S in combinations(state, m):
                total += rate
                U = frozenset().union(*S)
                if all(blk[min(x)] == blk[min(U)] for x in S):
                    rest = tuple(sorted([x for x in state if x not in S] + [U], key=min))
                    num += rate * f(rest)
        return num / total
    n = sum(len(B) for B in blocks)
    return f(tuple(frozenset([i]) for i in range(1, n + 1)))


def canonical_blocks(lam):
    out, i = [], 1
    for x in lam:
        out.append(set(range(i, i + x)))
        i += x
    return out


for name, h in MEASURES.items():
    for th in THETAS:
        r = th / 2
        M = AllelicEPPF(h, r)
        P2 = eppf_conversion_form(h, r)
        for n in range(2, 8):
            tot = F(0)
            for lam in partitions(n):
                assert M.p(lam) == P2(lam), (name, th, lam)
                tot += n_labelled(lam) * M.p(lam)
            assert tot == 1, (name, th, n)
        if th == 1:
            for n in range(2, 6):
                for lam in partitions(n):
                    assert brute_force(h, r, canonical_blocks(lam)) == M.p(lam), (name, lam)
for c in (F(1), F(3)):
    for th in THETAS:
        M = AllelicEPPF(h_kingman(J, c), th / 2)
        t = th / c
        for n in range(1, 8):
            for lam in partitions(n):
                ew = t ** len(lam) / rising(t, n)
                for x in lam:
                    ew *= rising(F(1), x - 1)
                assert M.p(lam) == ew
print('(R1) recursao: duas formas coincidem; forca bruta (n<=5) confere; normalizacao (n<=7); Ewens(theta/c)')

# ----------------------------------------------------------------- (R2) formas fechadas, pontos racionais
for name, h in MEASURES.items():
    for th in THETAS:
        r = th / 2
        M = AllelicEPPF(h, r)
        for n in range(4, 10):
            d, c2, a3, b22 = edge_closed_forms(h, r, n)
            assert d == M.p((1,) * n)
            assert c2 == M.p((2,) + (1,) * (n - 2))
            assert a3 == M.p((3,) + (1,) * (n - 3))
            assert b22 == M.p((2, 2) + (1,) * (n - 4))
            if name != 'estrela':
                assert edge_ratio(h, r, n) == a3 / b22
            else:
                assert b22 == 0 and a3 > 0
print('(R2) formas fechadas da borda conferem com a recursao (9 medidas x 3 thetas x n=4..9)')

# ----------------------------------------------------------------- (R2)-(R4) simbolico
from sympy import QQ  # noqa: E402
from sympy.polys.fields import field  # noqa: E402

KS = field("h0,h1,h2,h3,h4,h5,r", QQ)
Kf, H, rs = KS[0], list(KS[1:7]), KS[7]
Msym = AllelicEPPF(H + [Kf(0)] * 4, rs, one=Kf(1))
for n in range(4, 8):
    d, c2, a3, b22 = edge_closed_forms(H, rs, n)
    assert d == Msym.p((1,) * n)
    assert c2 == Msym.p((2,) + (1,) * (n - 2))
    assert a3 == Msym.p((3,) + (1,) * (n - 3))
    assert b22 == Msym.p((2, 2) + (1,) * (n - 4))
print('(R2) formas fechadas: identidade simbolica em (h0..h5, r) para n = 4..7')
g3 = H[0] + 2 * H[1]
R4 = Msym.p((3, 1)) / Msym.p((2, 2))
assert R4 == 2 + (g3 - 3 * H[2]) * (g3 + 2 * rs) / (2 * g3 * H[2])
print('(R3) R_4 = 2 + (g3 - 3 h2)(g3 + theta)/(2 g3 h2): identidade simbolica')

KT = field("h0,h1,h2,h3,h4,h5,h6,h7,r", QQ)
HT, rt = list(KT[1:9]), KT[9]
for n in range(4, 10):
    g = lambda m: sum((j + 1) * HT[j] for j in range(m - 1))
    rho = lambda m: g(m) + m * rt
    A = sum(3 * HT[m - 2] * g(m - 1) + (m - 2) * (HT[m - 3] - HT[m - 2]) * rho(m - 1) for m in range(3, n + 1))
    B = 2 * sum((m - 3) * HT[m - 2] * g(m - 1) for m in range(4, n + 1))
    rhs = sum(HT[m - 2] * g(m - 1) * (3 * (n - 3) - 4 * (m - 3)) for m in range(3, n + 1)) \
        + (n - 3) * sum((m - 2) * (HT[m - 3] - HT[m - 2]) * rho(m - 1) for m in range(3, n + 1))
    assert (n - 3) * A - 2 * B == rhs, n
for n in range(4, 401):
    S = 0
    for m in range(3, n + 1):
        S += (m - 1) * (m - 2) // 2 * (3 * (n - 3) - 4 * (m - 3))
        assert S >= 0, (n, m)
    assert S == 0, n
print('(R4) identidade da decomposicao (simbolica, n<=9); somas parciais S_M >= 0 e S_n = 0 (n<=400)')

for name, h in MEASURES.items():
    if name == 'estrela':
        continue
    for th in THETAS:
        for n in range(4, 31):
            R = edge_ratio(h, th / 2, n)
            if name.startswith('Kingman'):
                assert R == 2
            else:
                assert R > 2, (name, th, n)
    # phi_m = h_{m-2} g_{m-1} / g^K_{m-1} nao crescente (fato usado na prova)
    gK = lambda m: F(m * (m - 1), 2)
    g = lambda m: sum((j + 1) * h[j] for j in range(m - 1))
    phis = [h[m - 2] * g(m - 1) / gK(m - 1) for m in range(3, 40)]
    assert all(x >= y for x, y in zip(phis, phis[1:])), name
print('(R4) Kingman: R_n = 2; demais medidas: R_n > 2 (n=4..30, 3 thetas); phi_m nao crescente')

# ----------------------------------------------------------------- (R5) afim em theta
for name, h in MEASURES.items():
    if name == 'estrela':
        continue
    for n in range(4, 16):
        g = lambda m: sum((j + 1) * h[j] for j in range(m - 1))
        X = sum((3 * h[m - 2] + (m - 2) * (h[m - 3] - h[m - 2])) * g(m - 1) for m in range(3, n + 1))
        Y = sum((m - 2) * (m - 1) * (h[m - 3] - h[m - 2]) for m in range(3, n + 1))
        Z = 2 * sum((m - 3) * h[m - 2] * g(m - 1) for m in range(4, n + 1))
        for th in THETAS:
            assert edge_ratio(h, th / 2, n) == (n - 3) * (X + th / 2 * Y) / Z
        assert (Y == 0) == name.startswith('Kingman') and Y >= 0
print('(R5) R_n = (n-3)(X_n + r Y_n)/Z_n, afim em theta; Y_n > 0 salvo Kingman (n=4..15)')

# ----------------------------------------------------------------- (R6) Bolthausen-Sznitman
hBS = MEASURES['Bolthausen-Sznitman']
for th in THETAS:
    r = th / 2
    for n in range(4, 61):
        Hn1 = sum(F(1, k) for k in range(1, n))
        closed = (n - 3) * ((n - 2) * (4 + r) - 4 * Hn1 + 4) / ((n - 3) * (n - 4) + 4 * Hn1 - 6)
        assert edge_ratio(hBS, r, n) == closed
print('(R6) Bolthausen-Sznitman: formula com numeros harmonicos exata (n = 4..60)')
# ----------------------------------------------------------------- (R7) contraexemplo da Secao 8
hhalf = [F(1, 2) ** j for j in range(12)]
assert hhalf == h_atoms([(1, F(1, 2))], 12)
Mh = AllelicEPPF(hhalf, F(1, 2))
ratio = Mh.p((4, 2)) / Mh.p((3, 3))
assert ratio == F(3633, 2554) and ratio < F(3, 2)
assert brute_force(hhalf, F(1, 2), [{1, 2, 3, 6}, {4, 5}]) == Mh.p((4, 2))
assert brute_force(hhalf, F(1, 2), [{1, 2, 3}, {4, 5, 6}]) == Mh.p((3, 3))
print('(R7) Lambda = delta_{1/2}, theta = 1: p6(4,2)/p6(3,3) = 3633/2554 < 3/2 (recursao e forca bruta)')
print('Todas as verificacoes de v1 passaram.')
