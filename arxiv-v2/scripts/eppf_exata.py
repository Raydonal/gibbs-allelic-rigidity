"""Motor exato comum aos scripts de verificacao do artigo enxuto (pos-SPA).

Somente biblioteca padrao. A aritmetica e generica: funciona com
fractions.Fraction (exato racional) e tambem com elementos de um corpo de
funcoes racionais do sympy (sympy.polys.fields), usados nos scripts simbolicos.

Convencoes (as do artigo):
  * Lambda: medida finita nao nula em [0,1]; momentos h_j = int (1-x)^j Lambda(dx).
  * r = theta/2: taxa de mutacao por linhagem (modelo de infinitos alelos).
  * Com b linhagens, cada fusao de m linhagens especificas tem taxa
        lam(b,m) = int x^(m-2) (1-x)^(b-m) Lambda(dx)
                 = sum_{i=0}^{m-2} (-1)^i C(m-2,i) h_{b-m+i}.
  * g_b = taxa total de fusao com b linhagens = sum_{j=0}^{b-2} (j+1) h_j;
    rho_b = g_b + b r.
  * p(lam) = EPPF: probabilidade de UMA particao rotulada de [n] com tamanhos
    de bloco lam. Analise do primeiro passo (para tras no tempo):
        rho_n p(lam) = r a_1(lam) p(lam sem um singleto)
                       + sum_{m=2}^{n} lam(n,m) sum_j C(lam_j, m) p(lam - (m-1) e_j),
    que e a eq. (7) de Dong, Gnedin & Pitman (2007) na forma "por subconjunto".
"""
from fractions import Fraction
from math import comb, factorial


def partitions(n, maxpart=None):
    """Particoes inteiras de n em ordem nao crescente."""
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield ()
        return
    for p in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - p, p):
            yield (p,) + rest


def n_labelled(lam):
    """Numero de particoes rotuladas de [n] com tamanhos de bloco lam."""
    n = sum(lam)
    num = factorial(n)
    for x in lam:
        num //= factorial(x)
    mult = {}
    for x in lam:
        mult[x] = mult.get(x, 0) + 1
    for a in mult.values():
        num //= factorial(a)
    return num


def rising(a, m, one=Fraction(1)):
    """Fatorial crescente (a)_m."""
    v = one
    for i in range(m):
        v = v * (a + i)
    return v


def gibbs_weight(lam, s, one=Fraction(1)):
    """w_s(lam) = prod_j (1-s)_{lam_j - 1}; s = None codifica s = -infinito (peso 1)."""
    if s is None:
        return one
    v = one
    for x in lam:
        v = v * rising(1 - s, x - 1, one)
    return v


class AllelicEPPF:
    """EPPF da particao alelica de um Lambda-coalescente, dada pelos momentos h_0, h_1, ...

    h: sequencia indexavel (lista) com h[0..N]; r: taxa de mutacao por linhagem.
    Para amostras de tamanho n so entram h_0, ..., h_{n-2}.
    """

    def __init__(self, h, r, one=Fraction(1)):
        self.h = h
        self.r = r
        self.one = one
        self.zero = one * 0
        self._cache = {}

    def lam(self, b, m):
        return sum((-1) ** i * comb(m - 2, i) * self.h[b - m + i] for i in range(0, m - 1))

    def g(self, b):
        return sum((j + 1) * self.h[j] for j in range(0, b - 1)) if b >= 2 else self.zero

    def rho(self, b):
        return self.g(b) + b * self.r

    def p(self, lam):
        lam = tuple(sorted((x for x in lam if x > 0), reverse=True))
        if lam in self._cache:
            return self._cache[lam]
        n = sum(lam)
        if n == 1:
            return self.one
        tot = self.zero
        a1 = lam.count(1)
        if a1:
            rest = list(lam)
            rest.remove(1)
            tot = tot + a1 * self.r * self.p(tuple(rest))
        for m in range(2, n + 1):
            inner = self.zero
            for j, x in enumerate(lam):
                if x >= m:
                    new = list(lam)
                    new[j] = x - (m - 1)
                    inner = inner + comb(x, m) * self.p(tuple(new))
            if inner != 0:
                tot = tot + self.lam(n, m) * inner
        val = tot / self.rho(n)
        self._cache[lam] = val
        return val

    def u(self, lam, s):
        """u(lam) = p(lam) / w_s(lam): constante em cada setor k se e so se a lei e Gibbs de tipo s."""
        return self.p(lam) / gibbs_weight(lam, s, self.one)


# --- momentos de medidas concretas (racionais exatos) -------------------------------

def h_kingman(J, c=Fraction(1)):
    return [c] * J


def h_star(J, c=Fraction(1)):
    return [c] + [Fraction(0)] * (J - 1)


def h_beta(a, b, J):
    """Lambda = lei Beta(a,b) (probabilidade): h_j = (b)_j / (a+b)_j."""
    a, b = Fraction(a), Fraction(b)
    return [rising(b, j) / rising(a + b, j) for j in range(J)]


def h_atoms(atoms, J):
    """atoms: lista de (peso, x) com x em [0,1]; h_j = sum peso (1-x)^j."""
    return [sum(Fraction(w) * (1 - Fraction(x)) ** j for w, x in atoms) for j in range(J)]


# --- formas fechadas da borda (Teorema da borda) -------------------------------------

def edge_closed_forms(h, r, n):
    """Retorna (d_n, c_n, a_n, b_n) = p(1^n), p(2,1^{n-2}), p(3,1^{n-3}), p(2,2,1^{n-4})
    pelas formulas fechadas do artigo (n >= 4)."""
    g = lambda m: sum((j + 1) * h[j] for j in range(0, m - 1))
    rho = lambda m: g(m) + m * r
    d = h[0] * 0 + 1
    for m in range(2, n + 1):
        d = d * m * r / rho(m)
    c = d * g(n) / (n * (n - 1) * r)
    A = sum(3 * h[m - 2] * g(m - 1) + (m - 2) * (h[m - 3] - h[m - 2]) * rho(m - 1)
            for m in range(3, n + 1)) / r ** 2
    B = 2 * sum((m - 3) * h[m - 2] * g(m - 1) for m in range(4, n + 1)) / r ** 2
    a = d * A / (n * (n - 1) * (n - 2))
    b = d * B / (n * (n - 1) * (n - 2) * (n - 3))
    return d, c, a, b


def edge_ratio(h, r, n):
    """R_n = p(3,1^{n-3}) / p(2,2,1^{n-4}) = (n-3) A_n / B_n (formula fechada)."""
    g = lambda m: sum((j + 1) * h[j] for j in range(0, m - 1))
    rho = lambda m: g(m) + m * r
    A = sum(3 * h[m - 2] * g(m - 1) + (m - 2) * (h[m - 3] - h[m - 2]) * rho(m - 1)
            for m in range(3, n + 1))
    B = 2 * sum((m - 3) * h[m - 2] * g(m - 1) for m in range(4, n + 1))
    return (n - 3) * A / B
