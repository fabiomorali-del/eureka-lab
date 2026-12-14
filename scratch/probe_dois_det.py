"""#35b (corrigido): teste GLOBAL vs comparacao das DUAS metades.

BUG QUE EU ACABEI DE COMETER (registrado, L105)
-----------------------------------------------
Na versao anterior o detector de grupos ORDENAVA b e cortava no meio. Isso
compara as N/2 menores estimativas com as N/2 maiores -- diferenca SISTEMATICA
de ~15 desvios padrao, nao ruido. Resultado: o detector "detectava" com
delta=0 em 100% dos casos, e nunca cruzava 0.5 (porque comecava em 1.0).

Medido, para calibrar o erro:
  z em corte fixo SEM ordenar : media -0.012  dp 1.025   (N(0,1) correto)
  z em corte fixo APOS ordenar: media -14.966 dp 0.602   (lixo)
  max de z sobre cortes apos ordenar: ~14.9

Correcao: comparar as DUAS METADES VERDADEIRAS (particao conhecida pelo
experimentador, nao pelo algoritmo). Isso mede o detector com informacao
perfeita sobre quem e' quem -- o que corresponde ao GLS do paper.

Ja' o teste GLOBAL nao precisa saber os grupos: ele so' ve' o conjunto de
estimativas e mede se o espalhamento excede o erro individual.

Se os expoentes diferirem (-0.25 vs -0.50), a conclusao do #35 fica:
o limite N^-1/2 e' de INFORMACAO (GLS que conhece os grupos); um teste cego
so' alcanca N^-1/4 porque precisa superar a cauda de chi2_{N-1}.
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
    """Cego: so' ve' o conjunto. H0 = um grupo."""
    w = 1.0 / se ** 2
    mu = np.sum(b * w) / np.sum(w)
    c = float(np.sum(((b - mu) / se) ** 2))
    return float(1.0 - chi2dist.cdf(c, len(b) - 1)) < 0.05


def det_metades(b, se):
    """Conhece a particao verdadeira: compara as duas metades."""
    N = len(b)
    h = N // 2
    w = 1.0 / se ** 2
    wa = float(w[:h].sum())
    wb = float(w[h:].sum())
    ma = float(np.sum(b[:h] * w[:h]) / wa)
    mb = float(np.sum(b[h:] * w[h:]) / wb)
    z = abs(ma - mb) / math.sqrt(1.0 / wa + 1.0 / wb)
    return z > float(norm.isf(0.025))


def freq(delta, N, det, rep=REP):
    k = 0
    for r in range(rep):
        rng = np.random.default_rng(r * 7919 + N * 31 + 5)
        x, y = gera(delta, N, rng)
        b, den = ajusta(x, y)
        se = SIGMA / np.sqrt(den)
        k += 1 if det(b, se) else 0
    return k / rep


def d50(N, det):
    # grade geometrica larga, centrada longe da fronteira esperada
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
            return math.exp(l0 + t * (l1 - l0)), fs
    return None, fs


def main():
    print("=" * 94)
    print("# EXPERIMENTO #35b -- GLOBAL (cego) vs METADES (particao conhecida)")
    print("=" * 94)
    print()
    print("  Previsao: expoente(global) = -0.250, expoente(metades) = -0.500")
    print(f"  replicas por ponto: {REP}")
    print()

    Ns = [100, 200, 400, 800, 1600]
    out = {}
    for nome, det in (("global", det_global), ("metades", det_metades)):
        print(f"  --- {nome} ---")
        print(f"  {'N':>6}{'Delta_50':>11}{'D*sqrt(N)/sigma':>18}")
        pts = []
        for N in Ns:
            d, _ = d50(N, det)
            if d is None:
                print(f"  {N:>6}      (sem cruzamento)")
                continue
            pts.append({"N": N, "d50": d,
                        "normalizado": d * math.sqrt(N) / SIGMA})
            print(f"  {N:>6}{d:>11.6f}{d * math.sqrt(N) / SIGMA:>18.4f}")
        if len(pts) >= 2:
            lnN = np.array([math.log(p["N"]) for p in pts])
            lnD = np.array([math.log(p["d50"]) for p in pts])
            sl, ic = np.polyfit(lnN, lnD, 1)
            print(f"  EXPONENTE: {sl:+.4f}")
            out[nome] = {"expoente": float(sl), "pontos": pts}
        else:
            out[nome] = {"expoente": None, "pontos": pts}
        print()

    eg = out["global"]["expoente"]
    ep = out["metades"]["expoente"]
    print("=" * 94)
    print("VEREDITO")
    print("=" * 94)
    print(f"  expoente GLOBAL  (cego)   : "
          f"{f'{eg:+.4f}' if eg is not None else 'n/a'}  (teoria -0.250)")
    print(f"  expoente METADES (conhece): "
          f"{f'{ep:+.4f}' if ep is not None else 'n/a'}  (teoria -0.500)")
    ok = (eg is not None and ep is not None
          and abs(eg + 0.25) < 0.08 and abs(ep + 0.50) < 0.10)
    print()
    if ok:
        print("  >>> CONFIRMADO: os dois escalam DIFERENTE em N.")
        print("      N^-1/2 e' limite de INFORMACAO (GLS que conhece os grupos).")
        print("      Teste cego so' alcanca N^-1/4: precisa superar a cauda de")
        print("      chi2_{N-1}, cuja largura cresce sqrt(2N).")
        print("      Nao contradiz o paper -- distincao que ele nao explicita,")
        print("      e que muda o que se espera de um metodo cego.")
    else:
        print("  >>> NAO confirmado. Registrar inconclusivo, nao forcar.")

    os.makedirs("resultados", exist_ok=True)
    json.dump({"experimento": "35b", "sigma": SIGMA, "T": T, "replicas": REP,
               "dados": out, "previsao": {"global": -0.25, "metades": -0.50},
               "confirmado": bool(ok),
               "bug_corrigido": ("detector anterior ordenava b e cortava no "
                                 "meio: z sistematico ~-15 com delta=0. "
                                 "z sem ordenar: media -0.012 dp 1.025"),
               "leitura": ("limite de resolucao do paper = limite de "
                           "INFORMACAO (N^-1/2, GLS que conhece os grupos); "
                           "teste cego alcanca so' N^-1/4 por causa da cauda "
                           "de chi2_{N-1} (largura sqrt(2N))")},
              open("resultados/resultado_35b.json", "w"), indent=2)
    print("\n  gravado: resultados/resultado_35b.json")


if __name__ == "__main__":
    main()
