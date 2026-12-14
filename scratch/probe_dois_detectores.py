"""#35b: o teste GLOBAL e' mais fraco que a comparacao de dois grupos?

HIPOTESE (vem do #35, expoente medido -0.246 e nao -0.500)
---------------------------------------------------------
O paper deriva o limite de resolucao por Cramer-Rao/KL (Sec. E.2) e da'
Delta ~ N^(-1/2). Mas o teste que eles USAM para dizer "ha' estrutura" e' o
excess scatter GLOBAL (chi2 com gl=N-1).

O chi2 global precisa superar a CAUDA de chi2_{N-1}, cuja largura cresce como
sqrt(2N). Para potencia 50%:  lambda_50 ~ 2.33*sqrt(N). Como lambda = N*Delta^2/(4se^2):

    Delta_50(global) = 3.05 * se * N^(-1/4)

Ja' a comparacao direta dos dois grupos usa se_diff = 2*se/sqrt(N):

    Delta_50(grupos) ~ 3.92 * se * N^(-1/2)

PREVISAO: os dois detectores tem expoentes DIFERENTES em N. Se confirmado, o
"limite de resolucao" do paper e' limite de INFORMACAO, atingivel so' pelo GLS
que CONHECE os grupos -- nao pelo teste cego.

METODO: mesmo dado sintetico, dois detectores:
  A) chi2 global (excess scatter, p<0.05)
  B) melhor split 1D + z-teste das duas medias (p<0.05/N Bonferroni)
Medir Delta_50 por N e ajustar o expoente de cada um.
"""
import json
import math
import os

import numpy as np
from scipy.stats import chi2 as chi2dist
from scipy.stats import norm

SIGMA = 0.05
T = 40
REP = 40


def gera(delta, N, rng):
    ne = N
    meio = N // 2
    beta = np.where(np.arange(ne) < meio, 1.0, 1.0 + delta)
    x = np.cumsum(rng.normal(0.02, 0.05, size=(ne, T)), axis=1)
    x = x + rng.normal(0, 1, size=(ne, 1))
    y = beta[:, None] * x + rng.normal(0, SIGMA, size=(ne, T))
    return x, y


def ajusta(x, y):
    xc = x - x.mean(axis=1, keepdims=True)
    yc = y - y.mean(axis=1, keepdims=True)
    den = np.sum(xc * xc, axis=1)
    return np.sum(xc * yc, axis=1) / den, den


def det_global(b, se):
    w = 1.0 / se ** 2
    mu = np.sum(b * w) / np.sum(w)
    c = float(np.sum(((b - mu) / se) ** 2))
    return float(1.0 - chi2dist.cdf(c, len(b) - 1)) < 0.05


def det_grupos(b, se):
    """Melhor split 1D, z-teste das duas medias, Bonferroni ~ N."""
    o = np.argsort(b)
    bb, ss = b[o], se[o]
    n = len(bb)
    w = 1.0 / ss ** 2
    melhor_z = 0.0
    for i in range(max(2, n // 10), n - max(2, n // 10) + 1):
        wa = float(w[:i].sum())
        wb = float(w[i:].sum())
        ma = float(np.sum(bb[:i] * w[:i]) / wa)
        mb = float(np.sum(bb[i:] * w[i:]) / wb)
        z = abs(ma - mb) / math.sqrt(1.0 / wa + 1.0 / wb)
        if z > melhor_z:
            melhor_z = z
    # Bonferroni sobre ~n cortes
    return melhor_z > float(norm.isf(0.025 / max(1, n)))


def freq(delta, N, det, rep=REP):
    k = 0
    for r in range(rep):
        rng = np.random.default_rng(r * 7919 + N * 31 + 5)
        x, y = gera(delta, N, rng)
        b, den = ajusta(x, y)
        se = SIGMA / np.sqrt(den)
        k += det(b, se)
    return k / rep


def d50(N, det, escala):
    """Grade geometrica de 3 decadas; acha QUALQUER cruzamento de 0.5."""
    deltas = [escala * (2.0 ** k) for k in range(-8, 7)]
    fs = [(d, freq(d, N, det)) for d in deltas]
    for i in range(len(fs) - 1):
        d0, f0 = fs[i]
        d1, f1 = fs[i + 1]
        if (f0 - 0.5) * (f1 - 0.5) <= 0 and f0 != f1:
            l0, l1 = math.log(d0), math.log(d1)
            a0, a1 = math.log(max(f0, 1e-3)), math.log(max(f1, 1e-3))
            t = (math.log(0.5) - a0) / (a1 - a0) if a1 != a0 else 0.5
            return math.exp(l0 + t * (l1 - l0)), fs
    return None, fs


def main():
    print("=" * 94)
    print("# EXPERIMENTO #35b -- teste GLOBAL vs comparacao de 2 GRUPOS")
    print("=" * 94)
    print()
    print("  Previsao teorica: expoente(global) = -0.250")
    print("                    expoente(grupos) = -0.500")
    print()

    Ns = [100, 200, 400, 800, 1600]
    out = {"global": [], "grupos": []}
    for nome, det in (("global", det_global), ("grupos", det_grupos)):
        print(f"  --- detector: {nome} ---")
        print(f"  {'N':>6}{'Delta_50':>11}{'D*sqrt(N)/s':>14}")
        pts = []
        for N in Ns:
            escala = 1.6 * SIGMA / math.sqrt(N)
            d, _ = d50(N, det, escala)
            if d is None:
                print(f"  {N:>6}      (sem cruzamento)")
                continue
            pts.append({"N": N, "d50": d})
            print(f"  {N:>6}{d:>11.5f}{d * math.sqrt(N) / SIGMA:>14.4f}")
        if len(pts) < 2:
            print(f"  EXPONENTE {nome}: n/a (menos de 2 pontos)")
            print()
            out[nome] = {"expoente": None, "pontos": pts}
            continue
        lnN = np.array([math.log(p["N"]) for p in pts])
        lnD = np.array([math.log(p["d50"]) for p in pts])
        sl, ic = np.polyfit(lnN, lnD, 1)
        print(f"  EXPONENTE {nome}: {sl:+.4f}")
        print()
        out[nome] = {"expoente": float(sl), "pontos": pts}

    eg = out["global"]["expoente"]
    ep = out["grupos"]["expoente"]
    print(f"  expoente GLOBAL: {eg}   |   expoente GRUPOS: {ep}")
    print("=" * 94)
    print("VEREDITO")
    print("=" * 94)
    print(f"  expoente do teste GLOBAL  : {eg:+.4f}  (teoria -0.250)")
    print(f"  expoente dos 2 GRUPOS     : {ep:+.4f}  (teoria -0.500)")
    print(f"  diferenca                 : {abs(eg - ep):.4f}")
    print()
    if ep is not None and abs(eg + 0.25) < 0.08 and abs(ep + 0.50) < 0.10:
        print("  >>> CONFIRMADO: os dois detectores escalam DIFERENTE.")
        print("      O 'limite de resolucao' do paper (N^-1/2) e' um limite de")
        print("      INFORMACAO, atingivel pelo GLS que CONHECE os grupos.")
        print("      O teste cego de excess scatter so' alcanca N^-1/4: precisa")
        print("      superar a cauda de chi2_{N-1}, cuja largura cresce sqrt(2N).")
        print("      Nao e' contradicao do paper -- e' uma distincao que ele nao")
        print("      explicita, e que muda o que se espera de um metodo cego.")
    else:
        print("  >>> NAO confirmado com a precisao alegada. Registrar como")
        print("      inconclusivo; nao forcar a interpretacao.")
    eg_v = eg if eg is not None else 0.0
    ep_v = ep if ep is not None else 0.0

    os.makedirs("resultados", exist_ok=True)
    json.dump({"experimento": "35b", "sigma": SIGMA, "T": T,
               "replicas": REP, "dados": out,
               "previsao": {"global": -0.25, "grupos": -0.50},
               "confirmado": bool(ep is not None and abs(eg + 0.25) < 0.08
                                  and abs(ep + 0.50) < 0.10),
               "leitura": ("limite de resolucao do paper = limite de INFORMACAO "
                           "(N^-1/2, GLS que conhece os grupos); teste cego de "
                           "excess scatter alcanca so' N^-1/4 porque precisa "
                           "superar a cauda de chi2_{N-1} (largura sqrt(2N))")},
              open("resultados/resultado_35b.json", "w"), indent=2)
    print("\n  gravado: resultados/resultado_35b.json")


if __name__ == "__main__":
    main()
