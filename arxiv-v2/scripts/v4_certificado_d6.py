"""v4 -- Certificado de tamanho seis (Lema 6.6 e Apendice A do manuscrito v2), derivado aqui.

Notacao do manuscrito v2: h0 = 1; sigma em (0,1), theta > 0, h1 em (0,1); coordenadas
a = sigma/(1-sigma), b = theta, c = h1/(1-h1); r = theta/2 (so nas provas); Delta_n =
(1-sigma)(n-3) A_n - (2-sigma) B_n (Lema 6.5), de inclinacao kappa_n em h_{n-2}; eta2, eta3, eta4 os
valores de h2, h3, h4 que anulam Delta_4, Delta_5, Delta_6.

Afirmacoes verificadas (aritmetica exata; sympy para polinomios). Este script NAO precisa de
nenhum arquivo fora de pos-SPA: N e D saem do proprio D6 calculado aqui.

 (C1) No corpo Q(sigma, r, h1): Delta_4, Delta_5, Delta_6 sao afins em h_{n-2} com inclinacao
      kappa_n = -(n-3)[(1+sigma) g_{n-1} + (1-sigma)(n-2) rho_{n-1}] (Lema 6.5); eta2, eta3, eta4
      obtidos pelas formas fechadas A_n, B_n do Teorema 4.1; (6.2): eta2 = (1-sigma) g3 (g3+theta) /
      ((3-sigma) g3 + 3(1-sigma) theta), g3 = 1 + 2h1.
 (C2) D6 = u6(3,2,1) - u6(2,2,2) calculado pela recursao (2.4) (motor eppf_exata) com os momentos
      (1, h1, eta2, eta3, eta4); as identidades de borda valem em n = 4, 5, 6; nas coordenadas
      (a, b, c), reduzido a termos minimos, D6 = N/D com N, D em Z[a,b,c] primitivos.
 (C3) N = a^2 b^2 (1+a)^3 (1+c)(1+3c)^4 (1+b+3c+bc) Q, Q com 530 coeficientes inteiros positivos,
      graus (8, 9, 9) em (a, b, c), grau total 18.
 (C4) D = (2+a)(1+b)(2+3b+6c+3bc) F4 F8 F16 (fatoracao sobre Q), com F4, F8, F16 de graus totais
      4, 8, 16, com 15, 70, 396 termos, todos os coeficientes positivos; e a identidade (6.3),
        D6 = a^2 b^2 (1+a)^3 (1+c)(1+3c)^4 (1+b+3c+bc) Q / ((2+a)(1+b)(2+3b+6c+3bc) F4 F8 F16),
      vale exatamente (multiplicacao cruzada em Q[a,b,c]).
 (C5) Apendice A: kappa4 = -k4/((1+a)(1+c)), kappa5 = -4k5/((1+a)(1+c)k4),
      kappa6 = -6k6/((1+a)(1+c)k4k5), com k4 = (3+2a)y + 3x, k5 = 2(a+2)(a+3)y^2 + 3(4a+7)xy + 9x^2
      (x = b(1+c), y = 1+3c) e k6 de grau total 8 com 75 termos positivos; eta2 = y(x+y)/((1+c)k4);
      rho2 = 1+b, rho3 = (2y+3x)/(2(1+c)), rho4 = 2F4/((1+c)k4), rho5 = F8/(2(1+c)k4k5),
      rho6 = F16/(3(1+c)k4k5k6), F4 = (a+3)y^2 + 2(a+3)xy + 3x^2; 1+b+3c+bc = x+y e
      2+3b+6c+3bc = 2y+3x.
 (C6) O JSON montado com Q, F4, F8, F16, k4, k5, k6 e identico, byte a byte, ao arquivo suplementar
      ../manuscrito/supplementary/certificate-n6.json.

Opcoes:
  --gravar ARQ  grava o JSON montado em ARQ (para regenerar o arquivo suplementar).
  --com-d3      extra opcional, fora das afirmacoes do manuscrito: confere que N/D coincide com o N/D
                de ../../certificate-d3.json (certificado da versao AOP v14), se o arquivo existir.

Uso:  python3 v4_certificado_d6.py [--gravar ARQ] [--com-d3]      (sympy; cerca de 3 minutos)
"""
import json
import os
import sys
import time

from sympy import QQ, ZZ, Poly, cancel, factor, factor_list, fraction, symbols, together
from sympy.polys.fields import field
from sympy.polys.rings import ring

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eppf_exata import AllelicEPPF  # noqa: E402

t0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
_SUPL_CAND = [os.path.normpath(os.path.join(HERE, '..', d, 'certificate-n6.json'))
              for d in (os.path.join('manuscrito', 'supplementary'), 'supplementary')]
SUPL = next((p for p in _SUPL_CAND if os.path.exists(p)), _SUPL_CAND[0])  # pos-SPA/ ou repositorio arxiv-v2/
_D3_CAND = [os.path.normpath(os.path.join(HERE, '..', '..', d, 'certificate-d3.json')) for d in ('', 'data')]
CERT_D3 = next((p for p in _D3_CAND if os.path.exists(p)), _D3_CAND[0])

args = sys.argv[1:]
GRAVAR = None
COM_D3 = False
i = 0
while i < len(args):
    if args[i] == '--gravar':
        GRAVAR = args[i + 1]
        i += 2
    elif args[i] == '--com-d3':
        COM_D3 = True
        i += 1
    else:
        sys.exit('opcao desconhecida: %s' % args[i])


def stamp():
    return '(%.0f s)' % (time.time() - t0)


# ---------------------------------------------------------------- (C1) eta2, eta3, eta4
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
kappa = {}
for n in (4, 5, 6):
    A0, B0 = edge_AB(h + [K(0)], n)
    A1, B1 = edge_AB(h + [one], n)
    F0 = (1 - s) * (n - 3) * A0 - (2 - s) * B0
    F1 = (1 - s) * (n - 3) * A1 - (2 - s) * B1
    gp = gsum(h, n - 1)
    assert F1 - F0 == -(n - 3) * ((1 + s) * gp + (1 - s) * (n - 2) * (gp + (n - 1) * r)), n
    kappa[n] = F1 - F0
    h.append(-F0 / (F1 - F0))
g3 = gsum(h, 3)
assert g3 == 1 + 2 * z
assert h[2] == (1 - s) * g3 * (g3 + 2 * r) / ((3 - s) * g3 + 6 * (1 - s) * r)     # (6.2), theta = 2r
print('(C1) Delta_4, Delta_5, Delta_6 afins em h_{n-2}, inclinacao kappa_n do Lema 6.5; eta2, eta3, eta4 obtidos', stamp())

# ---------------------------------------------------------------- (C2) D6 e a forma reduzida N/D
M = AllelicEPPF(h, r, one=one)
for n in (4, 5, 6):
    assert M.u((3,) + (1,) * (n - 3), s) == M.u((2, 2) + (1,) * (n - 4), s), n
D6 = M.u((3, 2, 1), s) - M.u((2, 2, 2), s)
print('     D6 = u6(3,2,1) - u6(2,2,2) calculado no corpo Q(sigma, r, h1); identidades de borda conferem', stamp())

RQ, aq, bq, cq = ring("a,b,c", QQ)


def to_abc(P):
    """P(s,r,z) -> (T, (Ds,Dr,Dz)) com P(a/(1+a), b/2, c/(1+c)) = T / ((1+a)^Ds 2^Dr (1+c)^Dz)."""
    Ds = max(m[0] for m in P.monoms())
    Dr = max(m[1] for m in P.monoms())
    Dz = max(m[2] for m in P.monoms())
    T = RQ(0)
    for (i1, j1, k1), co in P.terms():
        T += co * aq ** i1 * (1 + aq) ** (Ds - i1) * bq ** j1 * QQ(2) ** (Dr - j1) * cq ** k1 * (1 + cq) ** (Dz - k1)
    return T, (Ds, Dr, Dz)


Tn, (ns_, nr_, nz_) = to_abc(D6.numer)
Td, (ds_, dr_, dz_) = to_abc(D6.denom)
# D6 = Tnum / Tden nas coordenadas (a, b, c)
Tnum = Tn * (1 + aq) ** ds_ * (1 + cq) ** dz_ * QQ(2) ** dr_
Tden = Td * (1 + aq) ** ns_ * (1 + cq) ** nz_ * QQ(2) ** nr_
Nq, Dq = Tnum.cancel(Tden)
A_, B_, C_ = symbols('a b c')


def primitive_int(Pq):
    """Polinomio de Q[a,b,c] -> (Poly primitivo em Z[a,b,c] com coeficientes de sinal do primeiro, fator)."""
    P = Poly(Pq.as_expr(), A_, B_, C_, domain='QQ')
    cont, Pp = P.clear_denoms()
    Pz = Poly(Pp.as_expr(), A_, B_, C_, domain='ZZ')
    g, Pz = Pz.primitive()
    return Pz


N = primitive_int(Nq)
D = primitive_int(Dq)
if any(co < 0 for co in D.coeffs()):
    N, D = -N, -D
assert all(co > 0 for co in N.coeffs()) and all(co > 0 for co in D.coeffs())
print('     N/D reduzido: N com %d termos, D com %d termos, todos os coeficientes positivos'
      % (len(N.coeffs()), len(D.coeffs())), stamp())

# ---------------------------------------------------------------- (C3) o fator Q
small = Poly(A_ ** 2 * B_ ** 2 * (1 + A_) ** 3 * (1 + C_) * (1 + 3 * C_) ** 4 * (1 + B_ + 3 * C_ + B_ * C_),
             A_, B_, C_, domain='ZZ')
Q, rem = N.div(small)
assert rem.is_zero
Q = Poly(Q.as_expr(), A_, B_, C_, domain='ZZ')
qc = Q.coeffs()
assert len(qc) == 530 and all(x > 0 for x in qc)
assert (Q.degree(A_), Q.degree(B_), Q.degree(C_)) == (8, 9, 9)
assert Q.total_degree() == 18
print('(C3) N = a^2 b^2 (1+a)^3 (1+c)(1+3c)^4 (1+b+3c+bc) Q;  Q: 530 coeficientes inteiros positivos,'
      ' graus (8,9,9), total 18', stamp())

# ---------------------------------------------------------------- (C4) denominador e identidade (6.3)
cst, facs = factor_list(D)
assert cst == 1
degs = sorted((f.total_degree(), e) for f, e in facs)
assert degs == [(1, 1), (1, 1), (2, 1), (4, 1), (8, 1), (16, 1)], degs
lin = sorted([f for f, e in facs if f.total_degree() == 1], key=lambda f: str(f.as_expr()))
assert set(f.as_expr() for f in lin) == {1 + B_, 2 + A_}
quad = [f for f, e in facs if f.total_degree() == 2][0]
assert quad == Poly(2 + 3 * B_ + 6 * C_ + 3 * B_ * C_, A_, B_, C_)
Fd = {f.total_degree(): f for f, e in facs if f.total_degree() >= 4}
F4, F8, F16 = Fd[4], Fd[8], Fd[16]
for F_ in (F4, F8, F16):
    assert all(co > 0 for co in F_.coeffs())
assert [len(F4.coeffs()), len(F8.coeffs()), len(F16.coeffs())] == [15, 70, 396]
den_formula = Poly((2 + A_) * (1 + B_) * (2 + 3 * B_ + 6 * C_ + 3 * B_ * C_), A_, B_, C_) * F4 * F8 * F16
assert den_formula == D
# identidade (6.3) exata: Tnum * DEN == small * Q * Tden
lhs = Poly(Tnum.as_expr(), A_, B_, C_, domain='QQ') * den_formula
rhs = Poly(Tden.as_expr(), A_, B_, C_, domain='QQ') * small * Q
assert (lhs - rhs).is_zero
print('(C4) D = (2+a)(1+b)(2+3b+6c+3bc) F4 F8 F16, fatores de coeficientes positivos (15, 70, 396 termos);'
      ' identidade (6.3) exata', stamp())

# ---------------------------------------------------------------- (C5) Apendice A
S_, R_, Z_ = symbols('s r z')


def abc_expr(fr):
    """Elemento de Q(s,r,z) como expressao racional em (a,b,c), simplificada."""
    e = fr.as_expr().subs({S_: A_ / (1 + A_), R_: B_ / 2, Z_: C_ / (1 + C_)}, simultaneous=True)
    return factor(together(e))


k4 = Poly(3 + 2 * A_ + 3 * B_ + 9 * C_ + 6 * A_ * C_ + 3 * B_ * C_, A_, B_, C_)
assert cancel(abc_expr(kappa[4]) + k4.as_expr() / ((1 + A_) * (1 + C_))) == 0
num5, den5 = fraction(abc_expr(kappa[5]))
c5, l5 = factor_list(Poly(num5, A_, B_, C_))
assert c5 == -4 and len(l5) == 1 and l5[0][1] == 1
k5 = l5[0][0]
assert k5.total_degree() == 4 and len(k5.coeffs()) == 18 and all(x > 0 for x in k5.coeffs())
assert cancel(abc_expr(kappa[5]) + 4 * k5.as_expr() / ((1 + A_) * (1 + C_) * k4.as_expr())) == 0
num6, den6 = fraction(abc_expr(kappa[6]))
c6, l6 = factor_list(Poly(num6, A_, B_, C_))
assert c6 == -6 and len(l6) == 1 and l6[0][1] == 1
k6 = l6[0][0]
assert k6.total_degree() == 8 and len(k6.coeffs()) == 75 and all(x > 0 for x in k6.coeffs())
assert cancel(abc_expr(kappa[6]) + 6 * k6.as_expr() / ((1 + A_) * (1 + C_) * k4.as_expr() * k5.as_expr())) == 0
X_, Y_ = B_ * (1 + C_), 1 + 3 * C_
assert cancel(abc_expr(h[2]) - Y_ * (X_ + Y_) / ((1 + C_) * k4.as_expr())) == 0
rho_target = {
    2: 1 + B_,
    3: (2 * Y_ + 3 * X_) / (2 * (1 + C_)),
    4: 2 * F4.as_expr() / ((1 + C_) * k4.as_expr()),
    5: F8.as_expr() / (2 * (1 + C_) * k4.as_expr() * k5.as_expr()),
    6: F16.as_expr() / (3 * (1 + C_) * k4.as_expr() * k5.as_expr() * k6.as_expr()),
}
for m in range(2, 7):
    assert cancel(abc_expr(gsum(h, m) + m * r) - rho_target[m]) == 0, m
assert k4 == Poly((3 + 2 * A_) * Y_ + 3 * X_, A_, B_, C_)
assert k5 == Poly(2 * (A_ + 2) * (A_ + 3) * Y_ ** 2 + 3 * (4 * A_ + 7) * X_ * Y_ + 9 * X_ ** 2, A_, B_, C_)
assert F4 == Poly((A_ + 3) * Y_ ** 2 + 2 * (A_ + 3) * X_ * Y_ + 3 * X_ ** 2, A_, B_, C_)
assert Poly(1 + B_ + 3 * C_ + B_ * C_ - (X_ + Y_), A_, B_, C_).is_zero
assert Poly(2 + 3 * B_ + 6 * C_ + 3 * B_ * C_ - (2 * Y_ + 3 * X_), A_, B_, C_).is_zero
print('(C5) kappa4, kappa5, kappa6 = -(k4, 4k5, 6k6)/(...), k_n de coeficientes positivos; eta2 = y(x+y)/((1+c)k4);'
      ' rho2..rho6 e formas em x, y do Apendice A conferem', stamp())


# ---------------------------------------------------------------- (C6) o arquivo suplementar
def terms_of(P):
    return sorted([[list(m), int(co)] for m, co in P.terms()])


content = json.dumps({
    'description': 'Certificate for the sample-size-six lemma: the Gibbs defect D6 = u6(3,2,1) - u6(2,2,2), '
                   'with h0 = 1 and h2, h3, h4 fixed by the edge identities at n = 4, 5, 6.',
    'coordinates': 'a = sigma/(1-sigma), b = theta, c = h1/(1-h1); a, b, c > 0',
    'identity': 'D6 = a^2 b^2 (1+a)^3 (1+c) (1+3c)^4 (1+b+3c+bc) Q / ((2+a) (1+b) (2+3b+6c+3bc) F4 F8 F16)',
    'rates': 'rho2 = 1+b, rho3 = (2+3b+6c+3bc)/(2 (1+c)), rho4 = 2 F4/((1+c) k4), '
             'rho5 = F8/(2 (1+c) k4 k5), rho6 = F16/(3 (1+c) k4 k5 k6), with h0 = 1',
    'assertion': 'every coefficient of Q, F4, F8, F16, k4, k5 and k6 is a positive integer',
    'variables': ['a', 'b', 'c'],
    'format': 'each polynomial is a list of [[i, j, k], coefficient] meaning coefficient * a^i b^j c^k',
    'Q': terms_of(Q),
    'F4': terms_of(F4), 'F8': terms_of(F8), 'F16': terms_of(F16),
    'k4': terms_of(k4), 'k5': terms_of(k5), 'k6': terms_of(k6),
})
if GRAVAR:
    with open(GRAVAR, 'w') as fh:
        fh.write(content)
    print('     JSON gravado em', GRAVAR)
if os.path.exists(SUPL):
    with open(SUPL) as fh:
        assert fh.read() == content, 'o arquivo suplementar difere do JSON montado aqui'
    print('(C6) supplementary/certificate-n6.json e identico ao JSON montado (Q: 530, F4: 15, F8: 70, F16: 396,'
          ' k4: 6, k5: 18, k6: 75 termos)')
else:
    assert GRAVAR, 'arquivo suplementar ausente; use --gravar para gera-lo'

# ---------------------------------------------------------------- extra opcional: certificate-d3.json
if COM_D3:
    if not os.path.exists(CERT_D3):
        print('(extra) --com-d3: %s nao encontrado; comparacao omitida' % CERT_D3)
    else:
        R3, a3, b3, c3 = ring("a,b,c", ZZ)
        cert = json.load(open(CERT_D3))

        def from_json(P):
            out = R3(0)
            for e, co in P['terms']:
                out += int(co) * a3 ** e[0] * b3 ** e[1] * c3 ** e[2]
            return out
        Nc = Poly(from_json(cert['N']).as_expr(), A_, B_, C_)
        Dc = Poly(from_json(cert['D']).as_expr(), A_, B_, C_)
        assert (N * Dc - Nc * D).is_zero
        print('(extra) N/D coincide com o N/D de certificate-d3.json (AOP v14)', stamp())
print('Conclusao: D6(sigma,theta,h1) > 0 para 0<sigma<1, theta>0, 0<h1<1.  Todas as verificacoes de v4 passaram.')
