"""v6 -- Verificacao independente da identidade (6.3) (Lema 6.6 e Apendice A do manuscrito v2).

Rota independente da de v4: este script NAO importa eppf_exata nem usa as formas fechadas do
Teorema 4.1 para obter h2, h3, h4; tem a sua propria implementacao da recursao (2.4) e le apenas o
arquivo suplementar. Adaptado da rota do parecer revisao-final-1 (scripts/revisao-final-1/t5, t7):
avaliacao em pontos racionais e verificacao simbolica completa no corpo Q(a,b,c).

Notacao do manuscrito v2: h0 = 1, sigma = a/(1+a), theta = b, h1 = c/(1+c) (Lema 6.6);
r = theta/2 e a taxa de mutacao por linhagem; Delta_n = (1-sigma)(n-3) A_n - (2-sigma) B_n e a
identidade de borda (Lema 6.5), de inclinacao kappa_n em h_{n-2}; eta2, eta3, eta4 os valores de
h2, h3, h4 que a anulam em n = 4, 5, 6.

Afirmacoes verificadas:
 (I1) O arquivo ../manuscrito/supplementary/certificate-n6.json lista Q, F4, F8, F16, k4, k5, k6 com
      530, 15, 70, 396, 6, 18, 75 termos, expoentes distintos e coeficientes inteiros positivos;
      graus totais 18, 4, 8, 16 (Q, F4, F8, F16), 2, 4, 8 (k4, k5, k6); Q tem graus (8, 9, 9).
 (I2) Em P pontos racionais aleatorios (a, b, c) de (0, inf)^3 (P = 200 por omissao): resolvendo as
      identidades de borda (1-sigma) p_n(3,1^{n-3}) = (2-sigma) p_n(2,2,1^{n-4}), n = 4, 5, 6, so
      pela recursao (2.4) (avaliacao em h_{n-2} = 0, 1, 3 e verificacao da afinidade), e calculando
      D6 = u6(3,2,1) - u6(2,2,2) pela recursao: D6 e EXATAMENTE o lado direito de (6.3) montado a
      partir do arquivo; D6 > 0; as identidades de borda valem; e rho2..rho6, eta2, k4, k5, F4 e
      kappa4, kappa5, kappa6 sao os do Apendice A; a inclinacao interpolada e
      kappa_n / (n(n-1)(n-2)(n-3) r^2), com kappa_n a formula do Lema 6.5.
 (I3) Simbolico: o mesmo calculo no corpo Q(a,b,c); D6 == lado direito de (6.3) como funcoes
      racionais (igualdade exata), e eta2, rho2..rho6, kappa4..kappa6 como no Apendice A.

Uso:  python3 v6_identidade_independente.py [--pontos P] [--sem-simbolico]
      (cerca de 1 min para os pontos e alguns minutos para o bloco simbolico; sympy)
"""
import json
import os
import random
import sys
import time
from fractions import Fraction as Fr
from math import comb

from sympy import QQ
from sympy.polys.fields import field

HERE = os.path.dirname(os.path.abspath(__file__))
_SUPL_CAND = [os.path.normpath(os.path.join(HERE, '..', d, 'certificate-n6.json'))
              for d in (os.path.join('manuscrito', 'supplementary'), 'supplementary')]
SUPL = next((p for p in _SUPL_CAND if os.path.exists(p)), _SUPL_CAND[0])  # pos-SPA/ ou repositorio arxiv-v2/
t0 = time.time()


def stamp():
    return '(%.0f s)' % (time.time() - t0)


args = sys.argv[1:]
NPTS = 200
SYMB = True
i = 0
while i < len(args):
    if args[i] == '--pontos':
        NPTS = int(args[i + 1])
        i += 2
    elif args[i] == '--sem-simbolico':
        SYMB = False
        i += 1
    else:
        sys.exit('opcao desconhecida: %s' % args[i])

# ----------------------------------------------------------------- (I1) o arquivo
J = json.load(open(SUPL))
NAMES = ['Q', 'F4', 'F8', 'F16', 'k4', 'k5', 'k6']
COUNTS = {'Q': 530, 'F4': 15, 'F8': 70, 'F16': 396, 'k4': 6, 'k5': 18, 'k6': 75}
TDEG = {'Q': 18, 'F4': 4, 'F8': 8, 'F16': 16, 'k4': 2, 'k5': 4, 'k6': 8}
for name in NAMES:
    terms = J[name]
    assert len(terms) == COUNTS[name], name
    assert len(set(tuple(e) for e, _ in terms)) == len(terms), name
    assert all(isinstance(q, int) and q > 0 for _, q in terms), name
    assert max(sum(e) for e, _ in terms) == TDEG[name], name
assert tuple(max(e[v] for e, _ in J['Q']) for v in range(3)) == (8, 9, 9)
print('(I1) arquivo suplementar: termos', COUNTS, '; coeficientes inteiros positivos; graus conferem', stamp())


def ev(name, a, b, c, one):
    """Polinomio do arquivo avaliado em (a, b, c) (Fraction ou elemento de corpo)."""
    tot = one * 0
    for (i1, j1, k1), q in J[name]:
        tot = tot + q * a ** i1 * b ** j1 * c ** k1
    return tot


# ----------------------------------------------------------------- recursao (2.4), implementacao propria
def canon(lam):
    return tuple(sorted(lam, reverse=True))


class Recursion:
    """p_n por (2.4): rho_n p_n(l) = r sum_{l_j=1} p_{n-1}(l^(j)) + sum_m lam_{n,m} sum_j C(l_j,m) p(l-(m-1)e_j),
    com lam_{b,m} = sum_i (-1)^i C(m-2,i) h_{b-m+i} (2.2).  O tamanho maximo e len(h) + 1."""

    def __init__(self, h, r, one):
        self.h, self.r, self.one = list(h), r, one
        self.cache = {}

    def lam(self, n, m):
        return sum(((-1) ** i2 * comb(m - 2, i2) * self.h[n - m + i2] for i2 in range(m - 1)), self.one * 0)

    def rho(self, n):
        return sum((comb(n, m) * self.lam(n, m) for m in range(2, n + 1)), self.one * 0) + n * self.r

    def p(self, lam):
        lam = canon(lam)
        n = sum(lam)
        if n == 1:
            return self.one
        if lam in self.cache:
            return self.cache[lam]
        acc = self.one * 0
        for j, x in enumerate(lam):
            if x == 1:
                acc = acc + self.r * self.p(lam[:j] + lam[j + 1:])
        for m in range(2, n + 1):
            lm = self.lam(n, m)
            if lm == 0:
                continue
            for j, x in enumerate(lam):
                if x >= m:
                    mu = list(lam)
                    mu[j] -= m - 1
                    acc = acc + lm * comb(x, m) * self.p(mu)
        val = acc / self.rho(n)
        self.cache[lam] = val
        return val


def partitions(n, maxpart=None):
    """Particoes inteiras de n, partes em ordem nao crescente."""
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield ()
        return
    for k in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


def top_level(base, h_ext, lam):
    """p_n(lam) para n = sum(lam) = len(h_ext) + 1, com os tamanhos menores ja no cache de 'base'
    (eles nao dependem de h_{n-2}): so a ultima aplicacao da recursao envolve h_{n-2}."""
    top = Recursion(h_ext, base.r, base.one)
    top.cache = dict(base.cache)
    return top.p(lam)


def solve_edge_moments(s, r, h1, one):
    """h2, h3, h4 pelas identidades de borda em n = 4, 5, 6, so pela recursao. Devolve os momentos, as
    inclinacoes interpoladas de G_n(t) = (1-s) y_n - (2-s) z_n (y_n, z_n: razoes a p_n(1^n), com
    h_{n-2} = t) e o cache de p para os tamanhos <= 5, calculado com os momentos finais."""
    hs = [one, h1]
    cache = {}
    slopes = []
    for n in (4, 5, 6):
        base = Recursion(hs, r, one)
        base.cache = cache
        for m in range(2, n):
            for lam in partitions(m):
                base.p(lam)

        def G(t):
            he = hs + [t]
            p1 = top_level(base, he, (1,) * n)
            y = top_level(base, he, (3,) + (1,) * (n - 3)) / p1
            z = top_level(base, he, (2, 2) + (1,) * (n - 4)) / p1
            return (1 - s) * y - (2 - s) * z
        g0, g1, g3 = G(one * 0), G(one), G(3 * one)
        assert g3 - g0 == 3 * (g1 - g0), n            # afim em h_{n-2}
        slope = g1 - g0
        assert slope != 0, n
        slopes.append(slope)
        hs.append(-g0 / slope)
    return hs, slopes, cache


def defect(hs, s, r, one, cache):
    E = Recursion(hs, r, one)
    E.cache = cache
    w321 = (1 - s) * (2 - s) * (1 - s)
    w222 = (1 - s) ** 3
    return E.p((3, 2, 1)) / w321 - E.p((2, 2, 2)) / w222, E


def rhs_63(a, b, c, one):
    Q, F4, F8, F16 = (ev(k, a, b, c, one) for k in ('Q', 'F4', 'F8', 'F16'))
    num = a ** 2 * b ** 2 * (1 + a) ** 3 * (1 + c) * (1 + 3 * c) ** 4 * (1 + b + 3 * c + b * c) * Q
    den = (2 + a) * (1 + b) * (2 + 3 * b + 6 * c + 3 * b * c) * F4 * F8 * F16
    return num / den


def appendix_checks(a, b, c, hs, E, s, r, slopes, one):
    """Formulas do Apendice A e do Lema 6.5 no ponto (ou no corpo)."""
    x, y = b * (1 + c), 1 + 3 * c
    k4, k5, k6, F4, F8, F16 = (ev(k, a, b, c, one) for k in ('k4', 'k5', 'k6', 'F4', 'F8', 'F16'))
    assert k4 == (3 + 2 * a) * y + 3 * x
    assert k5 == 2 * (a + 2) * (a + 3) * y ** 2 + 3 * (4 * a + 7) * x * y + 9 * x ** 2
    assert F4 == (a + 3) * y ** 2 + 2 * (a + 3) * x * y + 3 * x ** 2
    assert hs[2] == y * (x + y) / ((1 + c) * k4)                                  # eta2
    rho = [E.rho(m) for m in range(2, 7)]
    assert rho[0] == 1 + b and rho[1] == (2 * y + 3 * x) / (2 * (1 + c))
    assert rho[2] == 2 * F4 / ((1 + c) * k4)
    assert rho[3] == F8 / (2 * (1 + c) * k4 * k5)
    assert rho[4] == F16 / (3 * (1 + c) * k4 * k5 * k6)

    def g(m):
        return sum(((j + 1) * hs[j] for j in range(m - 1)), one * 0)
    kap = [-(n - 3) * ((1 + s) * g(n - 1) + (1 - s) * (n - 2) * (g(n - 1) + (n - 1) * r)) for n in (4, 5, 6)]
    assert kap[0] == -k4 / ((1 + a) * (1 + c))
    assert kap[1] == -4 * k5 / ((1 + a) * (1 + c) * k4)
    assert kap[2] == -6 * k6 / ((1 + a) * (1 + c) * k4 * k5)
    for idx, n in enumerate((4, 5, 6)):
        assert slopes[idx] == kap[idx] / (n * (n - 1) * (n - 2) * (n - 3) * r ** 2), n
    for n in (4, 5, 6):                                                           # identidades de borda
        assert (1 - s) * E.p((3,) + (1,) * (n - 3)) == (2 - s) * E.p((2, 2) + (1,) * (n - 4)), n


# ----------------------------------------------------------------- (I2) pontos racionais
random.seed(20261130)


def rnd():
    t = random.choice((1, 2, 3))
    if t == 1:
        return Fr(random.randint(1, 50), random.randint(1, 50))
    if t == 2:
        return Fr(random.randint(1, 10 ** 6), random.randint(1, 10 ** 3))
    return Fr(random.randint(1, 10 ** 3), random.randint(1, 10 ** 6))


one = Fr(1)
for it in range(NPTS):
    a, b, c = rnd(), rnd(), rnd()
    s, r, h1 = a / (1 + a), b / 2, c / (1 + c)
    hs, slopes, cache = solve_edge_moments(s, r, h1, one)
    D6, E = defect(hs, s, r, one, cache)
    assert D6 == rhs_63(a, b, c, one), (a, b, c)
    assert D6 > 0
    assert all(sl < 0 for sl in slopes)
    appendix_checks(a, b, c, hs, E, s, r, slopes, one)
print('(I2) %d pontos racionais: D6 == lado direito de (6.3), D6 > 0; Apendice A e Lema 6.5 conferem' % NPTS, stamp())

# ----------------------------------------------------------------- (I3) simbolico em Q(a,b,c)
if SYMB:
    K, A, B, C = field('a,b,c', QQ)
    oneK = K.one
    s, r, h1 = A / (1 + A), B / 2, C / (1 + C)
    hs, slopes, cache = solve_edge_moments(s, r, h1, oneK)
    print('     eta2, eta3, eta4 obtidos no corpo Q(a,b,c)', stamp())
    D6, E = defect(hs, s, r, oneK, cache)
    print('     D6 calculado no corpo Q(a,b,c)', stamp())
    diff = D6 - rhs_63(A, B, C, oneK)
    assert diff == 0
    appendix_checks(A, B, C, hs, E, s, r, slopes, oneK)
    print('(I3) identidade (6.3) exata em Q(a,b,c); eta2, rho2..rho6, kappa4..kappa6 do Apendice A conferem', stamp())
else:
    print('(I3) bloco simbolico omitido (--sem-simbolico)')
print('Todas as verificacoes de v6 passaram.')
