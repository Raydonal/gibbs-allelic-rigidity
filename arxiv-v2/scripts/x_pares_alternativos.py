"""x -- (opcional) Outras igualdades de Gibbs em n = 6: por que o certificado usa (3,2,1)/(2,2,2).

Nao sustenta nenhuma afirmacao do artigo; documenta a escolha feita no memorando (secao 4.1).
Com h2, h3, h4 fixados pelas igualdades de borda em n = 4, 5, 6 (Lema C1) e nas coordenadas
a = sigma/(1-sigma), b = theta, c = h1/(1-h1) do certificado, fatora o numerador de
u6(lam) - u6(mu) (u = p / prod (1-sigma)_{lam_j - 1}) para tres pares:

 (X1) (4,1,1) x (3,2,1), setor k = 3:  512 a^2 b^2 (1+b+3c+bc) (1+3c)^4 * Q,
      com Q proporcional ao Q de ../manuscrito/supplementary/certificate-n6.json (530 coeficientes
      positivos).
 (X2) (5,1) x (4,2), setor k = 2:      512 a^2 b (1+b+3c+bc) (1+3c)^4 * P21,
      P21 irredutivel, graus (9,10,10), total 21, 781 termos, de ambos os sinais.
 (X3) (4,2) x (3,3), setor k = 2:     -256 a^2 b (1+b+3c+bc) (1+3c)^5 * P20,
      P20 irredutivel, graus (9,9,9), total 20, 700 termos, de ambos os sinais.

Conclusao: o setor k = 2 nao da certificado menor nem de coeficientes de sinal constante.
O numerador e calculado ate fatores positivos (potencias de 1+a, 1+c e 2).

Uso:  python3 x_pares_alternativos.py      (sympy; cerca de 12 minutos; le Q do arquivo suplementar
      ../manuscrito/supplementary/certificate-n6.json)
"""
import json
import os
import sys
import time

from sympy import QQ, Poly, factor_list, symbols
from sympy.polys.fields import field
from sympy.polys.rings import ring

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eppf_exata import AllelicEPPF  # noqa: E402

t0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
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
for n in (4, 5, 6):
    A0, B0 = edge_AB(h + [K(0)], n)
    A1, B1 = edge_AB(h + [one], n)
    F0 = (1 - s) * (n - 3) * A0 - (2 - s) * B0
    F1 = (1 - s) * (n - 3) * A1 - (2 - s) * B1
    h.append(-F0 / (F1 - F0))
M = AllelicEPPF(h, r, one=one)
RQ, aq, bq, cq = ring("a,b,c", QQ)
A_, B_, C_ = symbols('a b c')


def to_abc(P):
    Ds = max(m[0] for m in P.monoms())
    Dr = max(m[1] for m in P.monoms())
    Dz = max(m[2] for m in P.monoms())
    T = RQ(0)
    for (i, j, k), co in P.terms():
        T += co * aq ** i * (1 + aq) ** (Ds - i) * bq ** j * QQ(2) ** (Dr - j) * cq ** k * (1 + cq) ** (Dz - k)
    return T


_SUPL_CAND = [os.path.normpath(os.path.join(HERE, '..', d, 'certificate-n6.json'))
              for d in (os.path.join('manuscrito', 'supplementary'), 'supplementary')]
SUPL = next((p for p in _SUPL_CAND if os.path.exists(p)), _SUPL_CAND[0])  # pos-SPA/ ou repositorio arxiv-v2/
Qj = json.load(open(SUPL))['Q']
Qpoly = Poly(sum(co * A_ ** e[0] * B_ ** e[1] * C_ ** e[2] for e, co in Qj), A_, B_, C_)


def factor_numerator(pair):
    Dd = M.u(pair[0], s) - M.u(pair[1], s)
    cst, fl = factor_list(Poly(to_abc(Dd.numer).as_expr(), A_, B_, C_))
    small = {}
    big = []
    for f, e in fl:
        if f.total_degree() <= 2:
            small[str(f.as_expr())] = e
        else:
            big.append((f, e))
    assert len(big) == 1 and big[0][1] == 1, pair
    return cst, small, big[0][0]


SMALL_K3 = {'a': 2, 'b': 2, '3*c + 1': 4, 'b*c + b + 3*c + 1': 1}
cst, small, f = factor_numerator(((4, 1, 1), (3, 2, 1)))
assert cst == 512 and small == SMALL_K3, (cst, small)
assert f.degree_list() == (8, 9, 9) and len(f.coeffs()) == 530
assert (f * Qpoly.LC() - Qpoly * f.LC()).is_zero
print('(X1) (4,1,1)x(3,2,1): 512 a^2 b^2 (1+b+3c+bc)(1+3c)^4 Q, o mesmo Q do certificado (%.0f s)'
      % (time.time() - t0), flush=True)

for pair, (c0, small0, degs, nt, npos, nneg) in [
        (((5, 1), (4, 2)), (512, {'a': 2, 'b': 1, '3*c + 1': 4, 'b*c + b + 3*c + 1': 1}, (9, 10, 10), 781, 88, 693)),
        (((4, 2), (3, 3)), (-256, {'a': 2, 'b': 1, '3*c + 1': 5, 'b*c + b + 3*c + 1': 1}, (9, 9, 9), 700, 80, 620))]:
    cst, small, f = factor_numerator(pair)
    co = f.coeffs()
    assert cst == c0 and small == small0, (pair, cst, small)
    assert f.degree_list() == degs and len(co) == nt, pair
    assert sum(1 for x in co if x > 0) == npos and sum(1 for x in co if x < 0) == nneg, pair
    print('(X%d) %s x %s: fator central de graus %s, total %d, %d termos (%d positivos, %d negativos) (%.0f s)'
          % (2 if pair[0] == (5, 1) else 3, pair[0], pair[1], degs, f.total_degree(), nt, npos, nneg,
             time.time() - t0), flush=True)
print('Todas as verificacoes de x_pares_alternativos passaram.')
