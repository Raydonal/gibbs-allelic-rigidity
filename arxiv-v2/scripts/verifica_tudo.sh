#!/usr/bin/env bash
# Roda, em ordem, as verificacoes exatas que sustentam o manuscrito pos-SPA
# (pos-SPA/manuscrito/Coalescent-lean-v2.tex) e para na primeira falha.  O mapa
# afirmacao -> verificacao esta em ../manuscrito/CONTRATO.md.
#
#   v1_recursao_e_borda.py        recursao (2.4), formas fechadas do Teorema 4.1, R_n >= 2,
#                                 Bolthausen-Sznitman (4.7), contraexemplo 3633/2554 da secao 8    (~8 s)
#   v2_suficiencia.py             Teorema 5.1, Corolario 4.3                                         (~1 s)
#   v3_n5_minimalidade.py         Lema 6.3, Proposicao 6.4, h_4 = 16/27, formas em theta, escala     (~2 s)
#   v4_certificado_d6.py          Lema 6.6 e Apendice A: deriva N/D, Q, fatores de D e confere byte a
#                                 byte o arquivo suplementar (nao precisa de nada fora de pos-SPA)   (~4 min)
#   v5_limites_borda.py           Lema 7.1, Proposicao 7.2, Tabela 1 (com 5/7, 9/11, 5/13)           (~1 min)
#   v6_identidade_independente.py rota independente de v4 para a identidade (6.3): implementacao
#                                 propria da recursao, 200 pontos racionais e verificacao simbolica
#                                 completa em Q(a,b,c), lendo so o arquivo suplementar              (~5 min)
#
# Opcoes (extras; nenhuma sustenta afirmacao do artigo):
#   --com-d3      passa --com-d3 a v4: compara o N/D derivado com o de ../../certificate-d3.json
#                 (certificado da versao AOP v14), se o arquivo existir; nao altera nada
#   --x-pares     roda tambem x_pares_alternativos.py (~12 min; outros pares de Gibbs em n = 6)
#   --rederivar   roda tambem ../../rederive-certificate.py (~2.5 min; rederivacao independente da
#                 eliminacao por tras de certificate-d3.json; nao altera nada)
#
# Requisitos: python3 com sympy (testado com Python 3.10.12 e sympy 1.14.0).
# Cada script afirma tudo por assert e termina com "Todas as verificacoes ... passaram.";
# um script interrompido conta como falha.
set -euo pipefail

AQUI="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$AQUI"

COM_D3=0
X_PARES=0
REDERIVAR=0
for arg in "$@"; do
  case "$arg" in
    --com-d3) COM_D3=1 ;;
    --x-pares) X_PARES=1 ;;
    --rederivar) REDERIVAR=1 ;;
    *) echo "opcao desconhecida: $arg" >&2; exit 2 ;;
  esac
done

roda() {
  echo "=== $* ==="
  local t0=$SECONDS
  python3 "$@"
  echo "=== $1: OK ($((SECONDS - t0)) s) ==="
  echo
}

roda v1_recursao_e_borda.py
roda v2_suficiencia.py
roda v3_n5_minimalidade.py
if [ "$COM_D3" -eq 1 ]; then
  roda v4_certificado_d6.py --com-d3
else
  roda v4_certificado_d6.py
fi
roda v5_limites_borda.py
roda v6_identidade_independente.py

if [ "$X_PARES" -eq 1 ]; then
  roda x_pares_alternativos.py
fi

if [ "$REDERIVAR" -eq 1 ]; then
  if [ -f "$AQUI/../../rederive-certificate.py" ]; then
    echo "=== ../../rederive-certificate.py ==="
    (cd "$AQUI/../.." && python3 rederive-certificate.py)
    echo "=== rederive-certificate.py: OK ==="
  else
    echo "=== --rederivar: ../../rederive-certificate.py nao encontrado (so existe na pasta dos autores); omitido ==="
  fi
  echo
fi

echo "Todas as verificacoes do manuscrito passaram."
