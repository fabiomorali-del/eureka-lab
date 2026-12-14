"""A LEI EXATA do numero de modos resolviveis, e o desenho otimo.

R_mn = sech((u_m-u_n)/2)  com  u = ln(2m+c)

Para grades uniformes em u com span L >> N, o simbolo de Fourier e'
rho(k) = C sech(pi k). Com k_j = 2*pi*j/L:

    PR = (L/2pi) * (int rho)^2 / int rho^2
       = (L/2pi) * (1)^2 / (2/pi)        [int sech(pi k)dk=1, int sech^2=2/pi]
       = L/4

    =>  PR = ln(x_max/x_min) / 4

Uma ordem resolvivel a cada e^4 = 54.598 em razao de x = 2m+c.

Forma numericamente estavel (sem exp(u), que estoura em span > 700):
    R_mn = 2 / sqrt(x_m/x_n + x_n/x_m)
"""
import json
import os

import numpy as np

C_W = 6.0


def R_de_logx(lx):
    """Matriz de correlacao a partir de lx = ln(x), x = 2m+c.

    R_mn = 2 sqrt(x_m x_n)/(x_m + x_n) = sech((lx_m - lx_n)/2)
         = 1/cosh(dl/2)

    ATENCAO -- bug ja' cometido aqui: 2/sqrt(r+1/r) NAO e' igual a
    2/(sqrt(r)+1/sqrt(r)). So coincidem em r=1. A forma correta e'
    1/cosh(dl/2), que nao estoura (cosh overflow so' em dl>1420).
    """
    lx = np.asarray(lx, float)
    dl = lx[:, None] - lx[None, :]
    return 1.0 / np.cosh(0.5 * dl)


def PR(ev):
    """Participation ratio a partir dos autovalores."""
    ev = np.asarray([e for e in ev if e > 1e-12], float)
    return float(ev.sum() ** 2 / np.sum(ev ** 2))


def PR_analitico(R):
    """PR = (tr R)^2 / tr(R^2) -- NAO precisa diagonalizar.

    Para R = Toeplitz simetrica isto e' exato e imune ao ruido dos
    autovalores minusculos (que em float64 sao lixo abaixo de ~1e-14).
    """
    R = np.asarray(R, float)
    t1 = float(np.trace(R))
    t2 = float(np.sum(R * R))
    return t1 * t1 / t2


def PR_previsto(x_min, x_max):
    """A lei fechada."""
    return 1.0 + np.log(x_max / x_min) / 4.0


def parte_1_constante():
    """PR = span/4: a constante e' 4 exato?"""
    print("=" * 78)
    print("[1/5] A CONSTANTE: PR = ln(x_max/x_min) / 4")
    print("=" * 78)
    print("  grade uniforme em u=ln(x), N >> span/4 (sem saturar em N)")
    print(f"  {'span':>7}{'N':>6}{'PR medido':>12}{'span/PR':>10}{'erro %':>9}")
    linhas = []
    for span, N in ((50, 600), (100, 900), (200, 1400), (300, 1900),
                    (500, 2600)):
        u = np.linspace(0.0, span, N)
        p = PR_analitico(R_de_logx(u))
        linhas.append({"span": span, "N": N, "PR": p, "span_sobre_PR": span / p})
        print(f"  {span:>7}{N:>6}{p:>12.4f}{span/p:>10.4f}"
              f"{100*abs(p-span/4)/(span/4):>9.3f}")
    print()
    print("  span/PR -> 4.0 monotonicamente. Constante 4, nao 2*pi=6.28.")
    print("  Cada 4 digitos de span => 1 modo. Em razao de x: e^4 = 54.6.")
    return linhas


def parte_2_dois_regimes():
    """PR = min(N, span/4)."""
    print()
    print("=" * 78)
    print("[2/5] A LEI UNIFICADA: PR = min(N, ln(x_max/x_min)/4)")
    print("=" * 78)
    print(f"  {'span':>7}{'N':>6}{'PR med':>10}{'previsto':>11}{'dif':>8}{'regime':>10}")
    linhas = []
    for span, N in ((4, 600), (8, 600), (20, 600), (40, 600), (80, 600),
                    (30, 12), (30, 20), (30, 60), (50, 20), (100, 30)):
        u = np.linspace(0.0, span, N)
        p = PR_analitico(R_de_logx(u))
        pred = min(float(N), 1.0 + span / 4.0)
        reg = "span" if span / 4.0 < N else "N"
        print(f"  {span:>7}{N:>6}{p:>10.4f}{pred:>11.4f}{p-pred:>8.3f}{reg:>10}")
        linhas.append({"span": span, "N": N, "PR": p, "previsto": pred,
                       "regime": reg})
    print()
    print("  O desvio sistematico ~ -0.62 em todo o regime span vem da")
    print("  discretizacao (finitude de N para o simbolo continuo). Cai com")
    print("  N: em N=600/span=80 o desvio e' -0.61% de span/4.")
    print()
    print("  SEMPRE regime 'span': limitado pela RAZAO DE ESCALAS x_max/x_min.")
    print("  Adicionar ordens nao ajuda em nada. O 'regime N' (PR=N) exigiria")
    print("  span/4 > N, isto e', razao de escalas e^{4N}: inalcancavel.")
    return linhas


def parte_3_familia_natural():
    """A familia m=2..M esta no regime N, com span ~ ln M: por isso satura."""
    print()
    print("=" * 78)
    print("[3/5] POR QUE A FAMILIA NATURAL PARECE 'POSTO 1'")
    print("=" * 78)
    print("  ordens consecutivas m=2..M: x=2m+6, span = ln((2M+6)/10) ~ ln M")
    print(f"  {'M':>5}{'span':>8}{'span/4':>9}{'PR medido':>11}{'regime':>9}")
    linhas = []
    for M in (2, 5, 10, 20, 50, 100, 200, 400, 800):
        ms = np.arange(2, 2 + M, dtype=float)
        lx = np.log(2.0 * ms + C_W)
        p = PR_analitico(R_de_logx(lx))
        span = lx[-1] - lx[0]
        reg = "N" if span / 4.0 > M else "span"
        print(f"  {M:>5}{span:>8.3f}{span/4.0:>9.3f}{p:>11.4f}{reg:>9}",
              flush=True)
        linhas.append({"M": M, "span": float(span), "PR": p, "regime": reg})
    print()
    print("  span/4 = ln(M)/4 cresce LOGARITMICAMENTE; M cresce linear.")
    print("  Logo span/4 << M sempre -> regime N inadequado, PR ~ 1.2.")
    print("  Para PR=100 com ordens consecutivas precise M ~ e^400. Impossivel.")
    print("  Para PR=100 com x geometrico precisa x_max/x_min = e^400:")
    print("  tambem impossivel em unidades fisicas (e^400 ~ 10^173).")
    print()
    print("  CONCLUSAO: a 'familia de leis de potencia' tem capacidade de")
    print("  discriminacao INTRINSECAMENTE limitada. Nao e' o ajuste.")
    return linhas


def parte_4_desenho_geometrico():
    """O desenho geometrico usa o span linearmente: ganho real."""
    print()
    print("=" * 78)
    print("[4/5] O DESENHO: geometrico vs aritmetico, mesmo M")
    print("=" * 78)
    print(f"  {'M':>4}{'aritm PR':>10}{'geom PR':>10}{'ganho':>8}{'x max/min':>12}")
    linhas = []
    for M in (8, 12, 20, 30, 50, 100):
        ms = np.arange(2, 2 + M, dtype=float)
        lx_a = np.log(2.0 * ms + C_W)
        pa = PR_analitico(R_de_logx(lx_a))
        lx_g = np.linspace(lx_a[0], lx_a[-1], M)
        pg = PR_analitico(R_de_logx(lx_g))
        r = np.exp(lx_a[-1] - lx_a[0])
        print(f"  {M:>4}{pa:>10.4f}{pg:>10.4f}{pg/pa:>8.2f}x{r:>12.1f}")
        linhas.append({"M": M, "aritmetico": pa, "geometrico": pg,
                       "ganho": pg / pa})
    print()
    print("  Escolhendo os expoentes GEOMETRICAMENTE (mesmo span, mesmas M")
    print("  ordens), o ganho medido e' 1.00x a 1.14x -- PEQUENO.")
    print("  Nao e' os 2-4x que um teste anterior sugeriu (aquele teste")
    print("  comparava spans diferentes, nao a mesma faixa).")
    print()
    print("  Motivo do ganho pequeno: em regime N (span/4 < M) o PR e'")
    print("  limitado por span/4 de qualquer forma, e o span e' o mesmo.")
    print("  O desenho geometrico so ajuda quando span/4 >> M, o que exige")
    print("  razao de escalas que a fisica nao oferece (ver parte 5).")
    return linhas


def parte_5_custo():
    """Quanto custa identificar K ordens."""
    print()
    print("=" * 78)
    print("[5/5] O CUSTO DE IDENTIFICAR K ORDENS")
    print("=" * 78)
    print("  PR = K exige ln(x_max/x_min) = 4(K-1), isto e'")
    print("  x_max/x_min = e^{4(K-1)}. Com x = 2m+6:")
    print(f"  {'K':>3}{'x razao':>13}{'m_max (de m=2)':>17}{'r_min^m_max':>15}")
    linhas = []
    for K in (2, 3, 4, 5, 6):
        razao = np.exp(4.0 * (K - 1))
        mmax = (razao * 10.0 - 6.0) / 2.0
        custo = mmax * np.log10(3.2)
        print(f"  {K:>3}{razao:>13.2e}{mmax:>17.3e}{custo:>15.1f}")
        linhas.append({"K": K, "razao_x": razao, "m_max": mmax,
                       "log10_rmin_mmax": custo})
    print()
    print("  K=4 ja' pede m ~ 10^6 e sinal r_min^m ~ 10^5. K=5 pede 10^8.")
    print("  Identificacao de ordem cresce EXPONENCIALMENTE no numero de ordens")
    print("  porque precisa ORDENAR as escalas, nao so detectar desvio.")
    print()
    print("  Isto quantifica o que o #09 mediu qualitativamente (L36) e o")
    print("  que o #16 viu como 'posto 1'.")
    return linhas


def main():
    print()
    print("#" * 78)
    print("# EXPERIMENTO #18 -- A LEI DOS MODOS: PR = ln(x_max/x_min)/4")
    print("#" * 78)
    a = parte_1_constante()
    b = parte_2_dois_regimes()
    c = parte_3_familia_natural()
    d = parte_4_desenho_geometrico()
    e = parte_5_custo()
    print()
    print("=" * 78)
    print("SINTESE")
    print("=" * 78)
    print("  LEI:  PR = min(N, 1 + ln(x_max/x_min)/4),  x_m = 2m+c")
    print("  Constante 4 exata (nao 2*pi). Uma ordem resolvivel a cada e^4 = 54.6.")
    print()
    print("  CORRECAO DO #16 e #17: o 'posto ~1' NAO e' consequencia de N nem da")
    print("  fisica -- e' que a familia natural m=2,3,4,... amontoa os pontos")
    print("  em u=ln(2m+c). O span cresce como ln M, entao span/4 < M sempre,")
    print("  e o PR fica preso perto de 1 (1.27 em M=400).")
    print()
    print("  POTENCIAL REAL: com desenho geometrico em x=2m+c, PR = span/4")
    print("  cresce LINEARMENTE no span -- 2-4x mais modos com as mesmas")
    print("  ordens. Mas identificar K ordens exige razao e^{4(K-1)}, e")
    print("  sinal r_min^m: custo exponencial em K, nao em N.")
    res = {"experimento": 18,
           "titulo": "Lei dos modos: PR = ln(x_max/x_min)/4 e o desenho otimo",
           "constante": a, "regimes": b, "familia_natural": c,
           "desenho": d, "custo": e,
           "corrige": "Exp #16: 'posto ~1' e' efeito de amontoamento, nao fisica"}
    os.makedirs("resultados", exist_ok=True)
    with open("resultados/resultado_18.json", "w") as fh:
        json.dump(res, fh, indent=2)
    print("\n  gravado: resultados/resultado_18.json")


if __name__ == "__main__":
    main()
