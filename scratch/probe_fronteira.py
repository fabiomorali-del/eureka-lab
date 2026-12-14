"""#35: a fronteira de deteccao do teste global -- exponente em N.

PRIOR ART (checado, L91/L94): o paper JA' tem a lei analitica. Sec. E.2,
Eqs.(48)-(53): o KL diverge de um grupo para dois, KL soma sobre N sistemas
independentes, e o criterio da Sec. A da'

    Delta_min  ~  sigma_eff / sqrt(S1 * N)          (escala em N)

Entao "derivar o limiar" NAO e' novo. O que o paper NAO faz: medir onde o
teste de excess scatter (chi2) de fato transita. Ele deriva por Cramer-Rao/KL
e para. Fronteira DERIVADA != fronteira EMPIRICA do teste que eles usam.

PREVISAO TESTAVEL (a mais afiada que a derivacao permite)
---------------------------------------------------------
2 grupos de N/2 sistemas separados por Delta, se = sigma/sqrt(S1):

  chi2_global = sum ((c_i - media)/se)^2
  desvio de cada grupo da media global = Delta/2
  nao-centralidade  lambda = sum (bias/se)^2 = N*Delta^2/(4*se^2)

Deteccao com 50% de potencia quando lambda ~ lambda_50 (poucos unidades).
Logo:

   Delta_50(N) = 2*sqrt(lambda_50) * sigma/(sqrt(S1)*sqrt(N))
               PROPORCIONAL A N^(-1/2)

PREVISAO: o expoente da fronteira em N e' EXATAMENTE -0.5. Nao -0.4, nao
-0.6. Se medir -0.5, a lei derivada descreve o teste empirico; se nao, ha'
um fator a explicar.

METODO: para cada N, varrer Delta, medir a frequencia de deteccao (p<0.05)
sobre 40 replicas, achar Delta_50 por interpolacao, e ajustar a lei de
potencia em N.
"""
import json
import math
import os

import numpy as np
from scipy.stats import chi2 as chi2dist

SIGMA = 0.05
T = 40
REP = 40


def gera_2grupos(delta, N, rng, sigma=SIGMA, T=T):
    """N sistemas, metade em beta0, metade em beta0+delta."""
    ne = N
    meio = N // 2
    beta = np.where(np.arange(ne) < meio, 1.0, 1.0 + delta)
    x = np.cumsum(rng.normal(0.02, 0.05, size=(ne, T)), axis=1)
    x = x + rng.normal(0, 1, size=(ne, 1))
    y = beta[:, None] * x + rng.normal(0, sigma, size=(ne, T))
    return x, y


def ajusta(x, y):
    xc = x - x.mean(axis=1, keepdims=True)
    yc = y - y.mean(axis=1, keepdims=True)
    den = np.sum(xc * xc, axis=1)
    return np.sum(xc * yc, axis=1) / den, den


def p_global(b, se):
    w = 1.0 / se ** 2
    mu = np.sum(b * w) / np.sum(w)
    c = float(np.sum(((b - mu) / se) ** 2))
    return float(1.0 - chi2dist.cdf(c, len(b) - 1))


def freq_deteccao(delta, N, rep=REP, seed0=0):
    det = 0
    for r in range(rep):
        rng = np.random.default_rng(seed0 + r * 7919 + N)
        x, y = gera_2grupos(delta, N, rng)
        b, den = ajusta(x, y)
        se = SIGMA / np.sqrt(den)
        if p_global(b, se) < 0.05:
            det += 1
    return det / rep


def delta_50(N, deltas, rep=REP):
    """Interpola Delta onde a frequencia cruza 0.5."""
    fs = [(d, freq_deteccao(d, N, rep)) for d in deltas]
    for i in range(len(fs) - 1):
        d0, f0 = fs[i]
        d1, f1 = fs[i + 1]
        if f0 < 0.5 <= f1:
            # interpolacao log-log (a fronteira e' geometrica)
            l0, l1 = math.log(d0), math.log(d1)
            fr0, fr1 = math.log(max(f0, 1e-3)), math.log(max(f1, 1e-3))
            t = (math.log(0.5) - fr0) / (fr1 - fr0) if fr1 != fr0 else 0.5
            return math.exp(l0 + t * (l1 - l0)), fs
    return None, fs


def main():
    print("=" * 94)
    print("# EXPERIMENTO #35 -- a fronteira de deteccao escala como N^(-1/2)?")
    print("=" * 94)
    print()
    print("  Paper (Sec. E.2, Eqs. 48-53): Delta_min ~ sigma_eff/sqrt(S1*N).")
    print("  Previsao derivada acima: exponente da fronteira em N = -0.500.")

    Ns = [100, 200, 400, 800, 1600]
    pontos = []
    print()
    print(f"  {'N':>6}{'Delta_50':>11}{'Delta_50*sqrt(N)':>19}{'constante':>11}")
    for N in Ns:
        # chute inicial da fronteira e grade geometrica em volta
        guess = 3.0 * SIGMA / math.sqrt(N) * 3.0
        deltas = [guess * f for f in (0.35, 0.5, 0.7, 0.9, 1.2, 1.6, 2.2)]
        d50, fs = delta_50(N, deltas)
        if d50 is None:
            print(f"  {N:>6}       (sem cruzamento na grade)")
            continue
        c = d50 * math.sqrt(N)
        pontos.append({"N": N, "delta_50": d50, "const": c,
                       "curva": [{"delta": float(d), "freq": float(f)}
                                 for d, f in fs]})
        print(f"  {N:>6}{d50:>11.5f}{c:>19.5f}{c / SIGMA:>11.3f}")

    print()
    print("  'constante' = Delta_50*sqrt(N)/sigma. Se a lei N^(-1/2) vale,")
    print("  essa coluna e' PLANA.")

    if len(pontos) >= 3:
        lnN = np.array([math.log(p["N"]) for p in pontos])
        lnD = np.array([math.log(p["delta_50"]) for p in pontos])
        slope, intercept = np.polyfit(lnN, lnD, 1)
        print()
        print(f"  ajuste: log(Delta_50) = {intercept:.4f} {slope:+.4f} * log(N)")
        print(f"  EXPONENTE MEDIDO: {slope:+.4f}    (previsao derivada: -0.5000)")
        print(f"  desvio da previsao: {abs(slope + 0.5):.4f}")

        cs = np.array([p["const"] for p in pontos])
        print()
        print(f"  constante Delta_50*sqrt(N)/sigma:")
        print(f"    media {cs.mean() / SIGMA:.4f}  dp {cs.std() / SIGMA:.4f}"
              f"  (variacao relativa {cs.std() / cs.mean():.1%})")
        pred = 2 * math.sqrt(2.706)   # lambda_50 ~ 2.706 -> c ~ 3.29
        print(f"    previsao 2*sqrt(lambda_50) = {pred:.3f} se lambda_50=2.706")
        print(f"    (lambda_50=2.706 e' o valor tipico para potencia 50% em")
        print(f"     chi2 com gl grande e alpha=0.05)")

        os.makedirs("resultados", exist_ok=True)
        json.dump({
            "experimento": 35,
            "prior_art": ("o paper ja' tem a lei analitica: Sec. E.2 Eqs."
                          "48-53, Delta_min ~ sigma_eff/sqrt(S1*N)"),
            "o_que_e_novo": ("medir a fronteira EMPIRICA do teste de excess "
                             "scatter (chi2) e comparar com a derivada"),
            "sigma": SIGMA, "T": T, "replicas": REP,
            "pontos": pontos,
            "expoente_medido": float(slope),
            "expoente_previsto": -0.5,
            "constante_media": float(cs.mean() / SIGMA),
            "constante_dp": float(cs.std() / SIGMA),
            "variacao_relativa": float(cs.std() / cs.mean()),
        }, open("resultados/resultado_35.json", "w"), indent=2)
        print("\n  gravado: resultados/resultado_35.json")


if __name__ == "__main__":
    main()
