"""Experimento #26 -- ERRATA: r_min=3.2 NAO e' o ISCO.

O ERRO
------
Desde o #20 eu escrevi, em docs e em licoes, que `r_min = 3.2` era o ISCO de
Kerr e portanto "fisicamente fixo". Isso esta ERRADO.

Os parametros do projeto sao M=1.5, A=0.8 (experimento_02/03/06/07/08).
O ISCO de Kerr prograde com esses parametros e'

    r_isco(a=0.8, M=1.5) = M [3 + Z2 - sqrt((3-Z1)(3+Z1+2Z2))] = 4.3600

Logo r_min=3.2 esta' 27% ABAIXO do ISCO. Nao e' o ISCO: e' o piso da grade
(experimento_13 usa R_MIN, R_MAX = 3.2, 200.0).

CONSEQUENCIAS
-------------
1. O `3.2` nao e' fixado pela fisica -- e' escolha de grade, logo e' uma
   ALAVANCA LIVRE de desenho. Isso e' melhor para o projeto, nao pior.
2. A grade entra DENTRO do ISCO (r < 4.36), regiao onde nao ha orbita estavel
   circular. O modelo extrapola para uma regiao sem trajetorias. E' um problema
   de VALIDADE do modelo, nao da algebra.
3. Se a grade comecasse no ISCO, a variancia seria MAIOR -- o fator e'
   (4.36/3.2)^(2m+5):

       m=2:  16.2x      m=4:  55.8x
       m=6: 192.2x      m=8: 662.2x

   Ou seja: os numeros de variancia do #22 sao 16x a 662x MENORES do que
   seriam com a grade fisicamente valida. A formula do #22 esta certa; o
   `r_min` usado e' que nao correspondia ao que eu disse que era.

O QUE A ALGEBRA NAO PERDE
-------------------------
As identidades do #21 (G = D H D, congruencia, det = r^-2S det H) e a lei de
variancia do #22 sao ALGEBRICAS em `r`. Valem para qualquer `r`, feche grade
ou nao. O que estava errado era a INTERPRETACAO de `r` como ISCO.

A leitura correta:

    r_min e' uma ALAVANCA LIVRE de desenho.
    a fisica impoe um PISO (o ISCO) para que a medida faca sentido.
    baixar r_min abaixo do ISCO "melhora" a precisao mas mede o vazio.

O GANHO COM SPIN (o eixo que o Laya sugeriu)
--------------------------------------------
Se o desenho for feito com spin alto, o ISCO DESCE:

    a=0.0: r_isco=9.000   (M=1.5)
    a=0.5: r_isco=6.350
    a=0.8: r_isco=4.360   <- parametros do projeto
    a=0.9: r_isco=3.481
    a=0.99: r_isco=2.182
    a=1.0: r_isco=1.500

Como Var ~ r_min^(2m+c-1), baixar o ISCO de 4.36 (a=0.8) para 1.5 (a=1.0)
da' fator (4.36/1.5)^(2m+5):

    m=2: 1.48e+04    m=4: 1.06e+06
    m=6: 7.55e+07    m=8: 5.39e+09

E o numero de ordens (n_max = log(1/tol)/log(4 r_min)) cresce 2.0x em tol=1e-8.
a=0.9, que e' mais realista, ja' da' 7.6x (m=2) a 113x (m=8) na variancia.

O ganho GRANDE esta' na variancia por ordem; o numero de ordens ganha pouco.
"""
import json
import math
import os

import numpy as np

M, A = 1.5, 0.8
R_MIN_GRADE = 3.2


def r_isco(a, M=M):
    """ISCO de Kerr prograde (Bardeen-Press-Teukolsky 1972)."""
    a = float(a)
    if a >= 1.0:
        return M
    z1 = 1.0 + (1.0 - a ** 2) ** (1.0 / 3.0) * (
        (1.0 + a) ** (1.0 / 3.0) + (1.0 - a) ** (1.0 / 3.0))
    z2 = np.sqrt(3.0 * a * a + z1 * z1)
    return M * (3.0 + z2 - np.sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2)))


def main():
    print("=" * 88)
    print("# EXPERIMENTO #26 -- ERRATA: r_min=3.2 NAO e' o ISCO")
    print("=" * 88)

    print()
    print("[1/4] VALIDACAO da formula do ISCO contra valores tabelados (M=1)")
    print("=" * 88)
    print(f"  {'a':>6}{'r_isco/M':>12}{'BPT tabelado':>16}{'ok?':>6}")
    tab = {0.0: 6.0, 0.5: 4.2330, 0.9: 2.3209, 0.99: 1.4545, 1.0: 1.0}
    val = []
    for a, esp in tab.items():
        got = r_isco(a, M=1.0)
        print(f"  {a:>6.2f}{got:>12.4f}{esp:>16.4f}"
              f"{'OK' if abs(got - esp) < 2e-3 else 'ERRADO':>6}")
        val.append({"a": a, "r_isco_M": got, "tabelado": esp})
    print()
    print("  => formula correta. Usar com M=1.5 e a=0.8.")

    print()
    print("[2/4] O ERRO: r_isco(0.8, M=1.5) = 4.3600, nao 3.2")
    print("=" * 88)
    ris = r_isco(A)
    print(f"  M = {M}, a = {A}")
    print(f"  r_isco = {ris:.6f}")
    print(f"  R_MIN da grade = {R_MIN_GRADE}")
    print(f"  razao = {R_MIN_GRADE / ris:.4f}  "
          f"({100 * (1 - R_MIN_GRADE / ris):.1f}% ABAIXO do ISCO)")
    print()
    print("  => NAO e' o ISCO. E' o piso da grade, dentro da regiao sem")
    print("  orbita estavel. A frase 'r_min=3.2 e' o ISCO, fisicamente fixo'")
    print("  que eu escrevi nos #20-#24 esta ERRADA.")
    print()
    print(f"  {'a':>6}{'r_isco':>10}{'3.2 vs ISCO':>18}")
    tab2 = []
    for a in (0.0, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 0.99, 1.0):
        r = r_isco(a)
        rel = "dentro (invalido)" if R_MIN_GRADE < r else "fora (ok)"
        print(f"  {a:>6.2f}{r:>10.4f}{rel:>18}")
        tab2.append({"a": a, "r_isco": r, "R_MIN_dentro": R_MIN_GRADE < r})

    print()
    print("[3/4] CONSEQUENCIA: a variancia reportada e' menor que a real")
    print("=" * 88)
    print("  Var ~ r_min^(2m+c-1). Usar 3.2 em vez de 4.36 divide a variancia")
    print("  pelo fator abaixo (ou seja: eu reportei numeros BONS DEMAIS).")
    print(f"  {'m':>3}{'(4.36/3.2)^(2m+5)':>22}")
    custo = []
    for m in (2, 4, 6, 8):
        f = (ris / R_MIN_GRADE) ** (2 * m + 5)
        print(f"  {m:>3}{f:>22.1f}x")
        custo.append({"m": m, "fator": f})
    print()
    print("  A formula do #22 esta' certa. O `r_min` usado e' que nao")
    print("  correspondia ao que eu disse que era.")

    print()
    print("[4/4] O GANHO REAL: spin alto baixa o ISCO")
    print("=" * 88)
    print("  Var ~ r_min^(2m+c-1), e r_min >= r_isco(a). Baixar o ISCO por")
    print("  spin e' a unica alavanca FISICA.")
    print()
    print(f"  {'a':>6}{'r_isco':>9}" + "".join(f"{'m=' + str(m):>13}"
                                               for m in (2, 4, 6, 8)))
    ganho = []
    for a in (0.8, 0.9, 0.95, 0.99, 1.0):
        r = r_isco(a)
        fac = [(ris / r) ** (2 * m + 5) for m in (2, 4, 6, 8)]
        print(f"  {a:>6.2f}{r:>9.4f}" + "".join(f"{f:>13.2e}" for f in fac))
        ganho.append({"a": a, "r_isco": r,
                      "ganho_vs_a08": dict(zip((2, 4, 6, 8), fac))})
    print()
    print("  (ganho = fator de reducao de Var vs a=0.8, que e' o projeto)")
    print()
    print("  E o numero de ordens:")
    print(f"  {'a':>6}{'r_isco':>9}{'n_max 1e-8':>13}{'ganho':>9}")
    base = None
    ordens = []
    for a in (0.0, 0.5, 0.8, 0.9, 0.99, 1.0):
        r = r_isco(a)
        n = math.log(1e8) / math.log(4 * r)
        if base is None:
            base = n
        print(f"  {a:>6.2f}{r:>9.4f}{n:>13.2f}{n / base:>9.3f}")
        ordens.append({"a": a, "r_isco": r, "n_max_1e8": n,
                       "ganho_vs_a0": n / base})
    print()
    print("  Ganho de ordens: 2.0x de a=0.8 para a=1.0. Modesto.")
    print("  Ganho de VARIANCIA: 1.48e4 (m=2) a 5.39e9 (m=8). Enorme.")
    print()
    print("  CUIDADO: a=1.0 e' extremal. Spins altos vem com custo de")
    print("  estabilidade da orbita e de luminosidade; a=0.9 ja' da' 7.6x a")
    print("  113x, que e' o regime realista.")

    res = {
        "experimento": 26,
        "titulo": "ERRATA: r_min=3.2 nao e' o ISCO; o ISCO e' 4.36",
        "validade_formula_isco": val,
        "erro": {
            "afirmado": "r_min=3.2 e' o ISCO de Kerr, fisicamente fixo",
            "real": f"r_isco(a=0.8, M=1.5) = {ris:.4f}; 3.2 e' piso de grade",
            "defasagem_pct": 100 * (1 - R_MIN_GRADE / ris),
            "parametros": {"M": M, "a": A, "R_MIN_grade": R_MIN_GRADE},
            "tabela": tab2,
        },
        "consequencia_variancia": custo,
        "ganho_com_spin": ganho,
        "ordens_com_spin": ordens,
        "o_que_nao_muda": [
            "G = D H D (#21) -- identidade algebrica em r",
            "G(c r) = D_c G D_c (#21) -- idem",
            "det G = r^-2S det H (#21) -- idem",
            "Var = sigma^2 r^(2m+c-1) (H^-1)_mm (#22) -- idem",
            "Var ~ r^(-2m) e det ~ r^(-N^2) (#24, #25) -- idem",
        ],
        "o_que_muda": [
            "r_min NAO e' fixado pela fisica; e' alavanca livre",
            "a fisica impoe PISO (ISCO), nao o valor",
            "os numeros de variancia do #22 sao 16x-662x menores que os "
            "de uma grade fisicamente valida",
            "a grade do projeto entra dentro do ISCO (r<4.36): extrapolacao",
        ],
    }
    os.makedirs("resultados", exist_ok=True)
    with open("resultados/resultado_26.json", "w") as fh:
        json.dump(res, fh, indent=2, default=float)
    print("\n  gravado: resultados/resultado_26.json")


if __name__ == "__main__":
    main()
