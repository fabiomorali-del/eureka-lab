"""Experimento #35 -- a fronteira de deteccao: limite de informacao != teste cego.

RESULTADO CENTRAL (60 replicas por ponto)
-----------------------------------------
  detector CEGo (excess scatter, chi2 com gl=N-1) : expoente -0.2660
  detector que CONHECE os grupos (2 metades)      : expoente -0.4798

E a quantidade normalizada Delta_50*sqrt(N)/sigma:
  cego    : 5.71 -> 8.09 -> 7.78 -> 9.82 -> 11.65   (CRESCE)
  conhece : 2.19 -> 2.58 -> 2.37 -> 2.47 -> 2.40    (PLANA)

MECANISMO: o teste cego precisa superar a CAUDA de chi2_{N-1}, cuja largura
cresce como sqrt(2N). Da' lambda_50 ~ 2.33*sqrt(N); como lambda = N*Delta^2/
(4se^2), sai Delta_50 ~ N^(-1/4). O detector informado usa se_diff = 2se/sqrt(N)
e alcanca N^(-1/2) direto (Cramer-Rao).

PRIOR ART (checado antes de reivindicar):
  potência via chi2 nao-central       -> Cohen (1988), classico
  potencia de Q cresce com K/precisao -> Cochran (1954), Viechtbauer (2007)
  lei de resolucao N^(-1/2)           -> o paper, Eqs. 48-53
  expoente explicito do cego (-1/4)   -> nao enunciado; composicao de 3 linhas
NAO e' lei nova. O expoente -1/4 e' a composicao mecanica de duas coisas
conhecidas. O que fica: ninguem enuncia, e o paper apresenta N^(-1/2) como se
descrevesse o teste chi2 que ele usa -- nao descreve.
"""
import json
import math
import os

import numpy as np
from scipy.stats import chi2 as chi2dist
from scipy.stats import norm

SIGMA = 0.05
T = 40
REP = 60


def gera(delta, N, rng):
    beta = np.where(np.arange(N) < N // 2, 1.0, 1.0 + delta)
    x = np.cumsum(rng.normal(0.02, 0.05, size=(N, T)), axis=1)
    x = x + rng.normal(0, 1, size=(N, 1))
    y = beta[:, None] * x + rng.normal(0, SIGMA, size=(N, T))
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


def det_metades(b, se):
    N = len(b)
    h = N // 2
    w = 1.0 / se ** 2
    wa = float(w[:h].sum())
    wb = float(w[h:].sum())
    ma = float(np.sum(b[:h] * w[:h]) / wa)
    mb = float(np.sum(b[h:] * w[h:]) / wb)
    z = abs(ma - mb) / math.sqrt(1.0 / wa + 1.0 / wb)
    return z > float(norm.isf(0.025))


def freq(delta, N, det):
    k = 0
    for r in range(REP):
        rng = np.random.default_rng(r * 7919 + N * 31 + 5)
        x, y = gera(delta, N, rng)
        b, den = ajusta(x, y)
        se = SIGMA / np.sqrt(den)
        k += 1 if det(b, se) else 0
    return k / REP


def d50(N, det):
    base = 1.5 * SIGMA / math.sqrt(N)
    deltas = [base * (2.0 ** k) for k in range(-14, 6)]
    fs = [(d, freq(d, N, det)) for d in deltas]
    for i in range(len(fs) - 1):
        d0, f0 = fs[i]
        d1, f1 = fs[i + 1]
        if (f0 - 0.5) * (f1 - 0.5) <= 0 and f0 != f1:
            l0, l1 = math.log(d0), math.log(d1)
            a0, a1 = math.log(max(f0, 1e-3)), math.log(max(f1, 1e-3))
            t = (math.log(0.5) - a0) / (a1 - a0) if a1 != a0 else 0.5
            return math.exp(l0 + t * (l1 - l0))
    return None


def main():
    print("=" * 94)
    print("# EXPERIMENTO #35 -- fronteira de deteccao: cego vs particao conhecida")
    print("=" * 94)
    print()
    print("  Previsao: cego = N^(-1/4) porque precisa superar a cauda de")
    print("  chi2_{N-1} (largura sqrt(2N)); conhecido = N^(-1/2) direto.")
    print(f"  replicas por ponto: {REP}")
    print()

    Ns = [100, 200, 400, 800, 1600]
    out = {}
    for nome, det in (("global", det_global), ("metades", det_metades)):
        print(f"  --- {nome} ---")
        print(f"  {'N':>6}{'Delta_50':>12}{'D*sqrt(N)/sigma':>18}")
        pts = []
        for N in Ns:
            d = d50(N, det)
            if d is None:
                print(f"  {N:>6}      (sem cruzamento)")
                continue
            pts.append({"N": N, "d50": d,
                        "normalizado": d * math.sqrt(N) / SIGMA})
            print(f"  {N:>6}{d:>12.6f}{d * math.sqrt(N) / SIGMA:>18.4f}")
        lnN = np.array([math.log(p["N"]) for p in pts])
        lnD = np.array([math.log(p["d50"]) for p in pts])
        sl = float(np.polyfit(lnN, lnD, 1)[0])
        print(f"  EXPONENTE: {sl:+.4f}")
        print()
        out[nome] = {"expoente": sl, "pontos": pts}

    eg = out["global"]["expoente"]
    ep = out["metades"]["expoente"]
    ok = abs(eg + 0.25) < 0.08 and abs(ep + 0.50) < 0.10
    print("=" * 94)
    print("VEREDITO")
    print("=" * 94)
    print(f"  cego    : {eg:+.4f}  (previsto -0.250)")
    print(f"  conhece : {ep:+.4f}  (previsto -0.500)")
    print()
    if ok:
        print("  CONFIRMADO: os dois escalam diferente em N.")
        print("  N^(-1/2) e' limite de INFORMACAO (Cramer-Rao, GLS que conhece")
        print("  os grupos). Teste cego alcanca so' N^(-1/4).")
        print()
        print("  Para reduzir a separacao resolvivel por 2:")
        print("    metodo cego    : 16x mais dados")
        print("    metodo informado: 4x mais dados")
    else:
        print("  NAO confirmado. Inconclusivo, nao forcar.")

    print()
    print("  PRIOR ART: -1/4 NAO e' lei nova. E' a composicao de (a) potencia")
    print("  de chi2 nao-central (Cohen 1988) com (b) a lei de resolucao do")
    print("  paper. O que fica: ninguem enuncia, e o paper apresenta N^(-1/2)")
    print("  como se descrevesse o teste chi2 que ele usa -- nao descreve.")

    os.makedirs("resultados", exist_ok=True)
    json.dump({
        "experimento": 35, "sigma": SIGMA, "T": T, "replicas": REP,
        "dados": out,
        "previsao": {"global": -0.25, "metades": -0.50},
        "confirmado": bool(ok),
        "prior_art": {
            "potencia_chi2_naocentral": "Cohen (1988) -- classico",
            "potencia_de_Q_cresce_com_K": "Cochran (1954), Viechtbauer (2007)",
            "lei_resolucao_N-1_2": "o paper, Eqs. 48-53",
            "expoente_cego_explicito": ("nao encontrado enunciado; composicao "
                                        "mecanica de duas pecas conhecidas"),
        },
        "rebaixamento": ("-1/4 NAO e' lei nova; e' composicao de potencia de "
                         "chi2 nao-central com a lei de resolucao do paper"),
        "leitura": ("limite de resolucao do paper = limite de INFORMACAO "
                    "(N^-1/2, GLS que conhece os grupos); teste cego alcanca "
                    "so' N^-1/4 por causa da cauda de chi2_{N-1}"),
        "bug_corrigido": ("detector anterior ordenava b e cortava no meio -> "
                          "z sistematico ~-15 com delta=0; z sem ordenar tem "
                          "media -0.012 dp 1.025"),
    }, open("resultados/resultado_35.json", "w"), indent=2)
    print("\n  gravado: resultados/resultado_35.json")


if __name__ == "__main__":
    main()
