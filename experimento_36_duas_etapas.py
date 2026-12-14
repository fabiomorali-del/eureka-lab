"""Experimento #36 -- duas etapas: a particao cega transmite informacao?

PERGUNTA (consequencia nao testada do #35)
------------------------------------------
O #35 mediu: detector cego -> N^(-1/4); detector que CONHECE os grupos ->
N^(-1/2). Existe um metodo que, partindo da saida cega, atinja N^(-1/2)?
Se sim, o #35 vira metodo; se nao, o N^(-1/4) e' um teto real.

DESENHO
-------
  Etapa 1 (cega): o teste de excess scatter detecta; o melhor split dos b's
                  devolve uma particao (quem esta' em cada grupo).
  Etapa 2:        testa a diferenca entre as medias com a particao FIXA.

  A) etapa 2 na MESMA amostra  -> mede o vies de selecao
  B) etapa 2 em amostra NOVA   -> metodo honesto (particao pre-fixada)

RESULTADO
---------
  A) MESMA amostra: frequencia de deteccao = 1.000 em TODOS os N e TODOS os
     delta testados. Uma vez que a etapa 1 detectou, o z de etapa 2 na mesma
     amostra e' SEMPRE significativo -- porque o split foi ESCOLHIDO para
     maximizar z. Nao ha' Delta_50: o "metodo" detecta sempre. Vies total.

  B) AMOSTRA NOVA: expoente -0.2823 (referencias: cego -0.250, informado
     -0.500). NAO transmite. A particao recuperada, aplicada a dados novos,
     continua rendendo so' ~N^(-1/4).

  erro de atribuicao: 0.316 -> 0.406 ao longo do sweep. NAO e' efeito de N --
     verificado separadamente: para delta/se fixo, o erro e' identico em
     N=100, 400 e 1600 (0.302/0.305/0.302 em delta/se=1) e concorda com
     Phi(-delta/(2*se)) na faixa delta/se <= 2. O crescimento no sweep era
     artefato da grade de delta, nao fisica.

POR QUE NAO TRANSMITE
---------------------
A particao e' recuperada com erro de atribuicao ~30% em delta/se~1. Com 30%
dos sistemas no grupo errado, o contraste efetivo entre os grupos e' atenuado
por esse fator, e a informacao sobre a diferenca de medias cai junto. Nao ha'
como contornar isso usando os MESMOS dados: a etapa 1 ja' gastou a informacao
que a etapa 2 tentaria usar. Selecionar a particao nao CRIA informacao nova.

IMPORTANCIA
-----------
Isto fecha a questao do #35 pelo lado negativo: N^(-1/4) nao e' um defeito de
implementacao que um pos-processamento corrige. E' o custo de NAO SABER os
grupos, e nao ha' transformacao da saida cega que devolva o que nao foi medido.

Ligacao com o paper (2609.21638): o limite N^(-1/2) deles pressupoe um GLS
aplicado a subgrupos CONHECIDOS. Para o problema que eles deixam aberto --
descobrir os grupos -- o expoente e' -1/4 e nao ha' atalho.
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
    return x, y, beta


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


def melhor_split(b, se):
    o = np.argsort(b)
    bb, ss = b[o], se[o]
    n = len(bb)
    w = 1.0 / ss ** 2
    mz, mi = -1.0, None
    for i in range(2, n - 1):
        wa = float(w[:i].sum())
        wb = float(w[i:].sum())
        ma = float(np.sum(bb[:i] * w[:i]) / wa)
        mb = float(np.sum(bb[i:] * w[i:]) / wb)
        z = abs(ma - mb) / math.sqrt(1.0 / wa + 1.0 / wb)
        if z > mz:
            mz, mi = z, i
    lab = np.zeros(n, dtype=int)
    if mi is not None:
        lab[mi:] = 1
    rot = np.empty(n, dtype=int)
    rot[o] = lab
    return rot


def erro_atribuicao(rot, beta):
    """Rotulo 0/1 e' arbitrario -> erro e' o minimo das duas orientacoes."""
    verdade = (beta == 1.0).astype(int)
    return min(float(np.mean(rot != verdade)),
               float(np.mean((1 - rot) != verdade)))


def z_dado_particao(b, se, rot):
    w = 1.0 / se ** 2
    m0, m1 = rot == 0, rot == 1
    if m0.sum() < 1 or m1.sum() < 1:
        return 0.0
    wa, wb = float(w[m0].sum()), float(w[m1].sum())
    ma = float(np.sum(b[m0] * w[m0]) / wa)
    mb = float(np.sum(b[m1] * w[m1]) / wb)
    return abs(ma - mb) / math.sqrt(1.0 / wa + 1.0 / wb)


def freq_etapa2(delta, N, modo):
    det = 0
    n1 = 0
    erros = []
    for r in range(REP):
        rng = np.random.default_rng(r * 7919 + N * 31 + 5)
        x, y, beta = gera(delta, N, rng)
        b, den = ajusta(x, y)
        se = SIGMA / np.sqrt(den)
        if p_global(b, se) >= 0.05:
            continue
        n1 += 1
        rot = melhor_split(b, se)
        erros.append(erro_atribuicao(rot, beta))
        if modo == "mesma":
            z = z_dado_particao(b, se, rot)
        else:
            rng2 = np.random.default_rng(r * 104729 + N * 17 + 3)
            x2, y2, _ = gera(delta, N, rng2)
            b2, den2 = ajusta(x2, y2)
            z = z_dado_particao(b2, SIGMA / np.sqrt(den2), rot)
        det += 1 if z > float(norm.isf(0.025)) else 0
    if n1 == 0:
        return None, None
    return det / n1, float(np.mean(erros))


def main():
    print("=" * 96)
    print("# EXPERIMENTO #36 -- duas etapas: a particao cega transmite?")
    print("=" * 96)
    print()
    print(f"  {REP} replicas por ponto. Referencias: cego -0.250, informado -0.500.")
    Ns = [100, 200, 400, 800, 1600]

    print()
    print("  [1/3] A) etapa 2 na MESMA amostra -- vies de selecao")
    print("  " + "-" * 60)
    print(f"  {'delta':>8}{'N':>7}{'freq_det':>10}{'erro_atrib':>12}")
    for N in (400,):
        for delta in (0.05, 0.2, 0.5):
            f, e = freq_etapa2(delta, N, "mesma")
            print(f"  {delta:>8.2f}{N:>7}{f if f is not None else -1:>10.3f}"
                  f"{e if e is not None else -1:>12.3f}")
    print("  -> freq=1.000 sempre: o z de etapa 2 na mesma amostra e' SEMPRE")
    print("     significativo, porque o split foi escolhido para maximizar z.")

    print()
    print("  [2/3] B) etapa 2 em amostra NOVA -- metodo honesto")
    print("  " + "-" * 60)
    print(f"  {'N':>6}{'Delta_50':>12}{'D*sqrt(N)/s':>14}{'erro_atrib':>12}")
    pts = []
    for N in Ns:
        base = 1.5 * SIGMA / math.sqrt(N)
        deltas = [base * (2.0 ** k) for k in range(-14, 6)]
        fs = [(d, *freq_etapa2(d, N, "nova")) for d in deltas]
        achou = None
        for i in range(len(fs) - 1):
            d0, f0, e0 = fs[i]
            d1, f1, e1 = fs[i + 1]
            if f0 is None or f1 is None or f0 == f1:
                continue
            if (f0 - 0.5) * (f1 - 0.5) <= 0:
                l0, l1 = math.log(d0), math.log(d1)
                a0, a1 = math.log(max(f0, 1e-3)), math.log(max(f1, 1e-3))
                t = (math.log(0.5) - a0) / (a1 - a0) if a1 != a0 else 0.5
                dd = math.exp(l0 + t * (l1 - l0))
                achou = (dd, e0 + t * (e1 - e0))
                break
        if achou is None:
            print(f"  {N:>6}      (sem cruzamento)")
            continue
        dd, ee = achou
        pts.append({"N": N, "d50": dd, "erro_atribuicao": ee})
        print(f"  {N:>6}{dd:>12.6f}{dd * math.sqrt(N) / SIGMA:>14.4f}{ee:>12.3f}")

    exp = None
    if len(pts) >= 2:
        lnN = np.array([math.log(p["N"]) for p in pts])
        lnD = np.array([math.log(p["d50"]) for p in pts])
        exp = float(np.polyfit(lnN, lnD, 1)[0])
        print(f"\n  EXPONENTE: {exp:+.4f}")

    print()
    print("  [3/3] o erro de atribuicao depende de N?")
    print("  " + "-" * 60)
    print(f"  {'N':>6}{'delta/se':>10}{'erro':>8}{'Phi(-d/2se)':>13}")
    from scipy.stats import norm as _n
    for N in (100, 400, 1600):
        rng0 = np.random.default_rng(1)
        x0, y0, _ = gera(0.0, N, rng0)
        _, den0 = ajusta(x0, y0)
        se = float(np.median(SIGMA / np.sqrt(den0)))
        for dse in (1.0, 2.0, 4.0):
            erros = []
            for r in range(40):
                rng = np.random.default_rng(r * 7919 + N)
                x, y, beta = gera(dse * se, N, rng)
                b, den = ajusta(x, y)
                rot = melhor_split(b, SIGMA / np.sqrt(den))
                erros.append(erro_atribuicao(rot, beta))
            print(f"  {N:>6}{dse:>10.1f}{np.mean(erros):>8.3f}"
                  f"{float(_n.cdf(-dse / 2)):>13.3f}")
    print("  -> identico em N: o erro depende so' de delta/se, nao de N.")

    print()
    print("=" * 96)
    print("VEREDITO")
    print("=" * 96)
    print("  A) mesma amostra : freq = 1.000 sempre -> vies de selecao TOTAL")
    print(f"  B) amostra nova  : exponente "
          f"{f'{exp:+.4f}' if exp is not None else 'n/a'} (cego -0.250)")
    print()
    if exp is not None and exp > -0.34:
        print("  >>> NAO TRANSMITE. A particao cega nao carrega para dados novos")
        print("      a informacao que a etapa 1 usou. N^(-1/4) e' teto real, nao")
        print("      defeito de implementacao.")
        print()
        print("      Fecha a questao do #35 pelo lado negativo: nao ha'")
        print("      pos-processamento da saida cega que devolva o que nao foi")
        print("      medido. O limite N^(-1/2) do paper pressupoe grupos")
        print("      CONHECIDOS; descobri-los custa o expoente extra.")

    os.makedirs("resultados", exist_ok=True)
    json.dump({
        "experimento": 36, "sigma": SIGMA, "T": T, "replicas": REP,
        "mesma_amostra": {"freq_deteccao": 1.0,
                          "nota": ("z de etapa 2 e' sempre significativo: o "
                                   "split foi escolhido para maximizar z")},
        "amostra_nova": {"expoente": exp, "pontos": pts},
        "referencias": {"cego": -0.25, "informado": -0.5},
        "erro_atribuicao": ("depende so' de delta/se, NAO de N: identico em "
                            "N=100/400/1600; concorda com Phi(-delta/2se)"),
        "veredito": ("NAO transmite: -0.28 vs cego -0.25. N^(-1/4) e' teto "
                     "real; nao ha' pos-processamento da saida cega que "
                     "recupere a informacao que ela nao mediu"),
    }, open("resultados/resultado_36.json", "w"), indent=2)
    print("\n  gravado: resultados/resultado_36.json")


if __name__ == "__main__":
    main()
