"""#36: o metodo em DUAS ETAPAS alcanca o limite de informacao?

PERGUNTA (consequencia nao testada do #35)
------------------------------------------
O #35 mediu: detector cego -> N^(-1/4); detector que conhece os grupos ->
N^(-1/2). Existe um metodo que, partindo da saida CEGA, atinja N^(-1/2)?

  Etapa 1 (cega): o teste de excess scatter detecta estrutura, e o melhor
                  split nos b's da' uma particao (quem esta' em cada grupo).
  Etapa 2:        usa essa particao para testar a diferenca entre as medias.

ARMADILHA OBVIA: se a etapa 2 usa os MESMOS dados que geraram a particao, o
z e' inflado por vies de selecao (o split foi ESCOLHIDO para maximizar z).
Isso nao e' um metodo, e' dupla contagem -- e cai no look-elsewhere (L99/L105).

DESENHO
-------
  A) ETAPA 2 NA MESMA AMOSTRA  -> mede o vies de selecao (deve ser otimista)
  B) ETAPA 2 EM AMOSTRA NOVA   -> a particao da etapa 1 como HIPOTESE FIXA,
                                  testada em dados independentes

B e' o metodo honesto: e' o equivalente a pre-registrar a particao. Se a
particao recuperada estiver certa, B alcanca N^(-1/2). Se tiver erros de
atribuicao, o sinal e' atenuado e o expoente fica entre -1/4 e -1/2.

TAMBEM MEDIREI: a fracao de sistemas mal-atribuidos pela etapa 1.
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


def gera(delta, N, rng, reverso=False):
    """Sistemas 0..N/2-1 em beta0, N/2.. em beta0+delta (ordem embaralhada)."""
    beta = np.where(np.arange(N) < N // 2, 1.0, 1.0 + delta)
    if reverso:
        beta = beta.copy()
        beta[np.arange(N) % 2 == 0] = 1.0
        beta[np.arange(N) % 2 == 1] = 1.0 + delta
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
    """Particao por limiar em b: devolve o vetor de rotulos 0/1."""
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
        z = abs(ma - mb) / math.sqrt(1.0 / wa + 1.0 / wb - 0.0)
        if z > mz:
            mz, mi = z, i
    lab = np.zeros(n, dtype=int)
    if mi is not None:
        lab[mi:] = 1
    rot = np.empty(n, dtype=int)
    rot[o] = lab
    return rot, mz


def z_dado_particao(b, se, rot):
    """z entre as duas medias, com a particao FIXA."""
    w = 1.0 / se ** 2
    m0 = rot == 0
    m1 = rot == 1
    if m0.sum() < 1 or m1.sum() < 1:
        return 0.0
    wa = float(w[m0].sum())
    wb = float(w[m1].sum())
    ma = float(np.sum(b[m0] * w[m0]) / wa)
    mb = float(np.sum(b[m1] * w[m1]) / wb)
    return abs(ma - mb) / math.sqrt(1.0 / wa + 1.0 / wb)


def freq_duas_etapas(delta, N, modo, rep=REP):
    """modo: 'mesma' = etapa2 na mesma amostra; 'nova' = amostra independente."""
    det = 0
    erros = []
    for r in range(rep):
        rng = np.random.default_rng(r * 7919 + N * 31 + 5)
        x, y, beta = gera(delta, N, rng)
        b, den = ajusta(x, y)
        se = SIGMA / np.sqrt(den)
        if p_global(b, se) >= 0.05:
            continue          # etapa 1 nao detectou: nao ha' metodo a testar
        rot, _ = melhor_split(b, se)
        # fracao mal-atribuida. O rotulo e' ARBITRARIO (0/1 nao sao os das
        # metades verdadeiras), entao erro = min das duas orientacoes.
        # (Bug anterior: eu alinhava por rot.sum() > N//2, que falha quando o
        #  split poe exatamente N/2 em cada lado -- dava erro=1.000 falso.)
        verdade = (beta == 1.0).astype(int)
        e1 = float(np.mean(rot != verdade))
        e2 = float(np.mean((1 - rot) != verdade))
        erros.append(min(e1, e2))
        if modo == "mesma":
            z = z_dado_particao(b, se, rot)
            det += 1 if z > float(norm.isf(0.025)) else 0
        else:
            rng2 = np.random.default_rng(r * 104729 + N * 17 + 3)
            x2, y2, _ = gera(delta, N, rng2)
            b2, den2 = ajusta(x2, y2)
            se2 = SIGMA / np.sqrt(den2)
            z = z_dado_particao(b2, se2, rot)
            det += 1 if z > float(norm.isf(0.025)) else 0
    n_det1 = len(erros)
    if n_det1 == 0:
        return None, None, 0.0
    return det / n_det1, float(np.mean(erros)), n_det1 / rep


def d50(N, modo):
    base = 1.5 * SIGMA / math.sqrt(N)
    deltas = [base * (2.0 ** k) for k in range(-14, 6)]
    fs = []
    for d in deltas:
        f, e, t1 = freq_duas_etapas(d, N, modo)
        fs.append((d, f, e, t1))
    # se TODAS as frequencias sao 1.0, nao ha' cruzamento -- e o valor e' 1.0
    reais = [f for _, f, _, _ in fs if f is not None]
    if reais and min(reais) >= 0.999:
        ee = [e for _, _, e, _ in fs if e is not None]
        return float("inf"), (float(np.mean(ee)) if ee else None)
    for i in range(len(fs) - 1):
        d0, f0, _, _ = fs[i]
        d1, f1, _, _ = fs[i + 1]
        if f0 is None or f1 is None:
            continue
        if (f0 - 0.5) * (f1 - 0.5) <= 0 and f0 != f1:
            l0, l1 = math.log(d0), math.log(d1)
            a0 = math.log(max(f0, 1e-3))
            a1 = math.log(max(f1, 1e-3))
            t = (math.log(0.5) - a0) / (a1 - a0) if a1 != a0 else 0.5
            dd = math.exp(l0 + t * (l1 - l0))
            # erro de atribuicao interpolado no ponto
            e0 = fs[i][2] if fs[i][2] is not None else 0.0
            e1 = fs[i + 1][2] if fs[i + 1][2] is not None else 0.0
            ee = e0 + t * (e1 - e0)
            return dd, ee
    return None, None


def main():
    print("=" * 96)
    print("# EXPERIMENTO #36 -- duas etapas: a particao cega transmite informacao?")
    print("=" * 96)
    print()
    print("  A) etapa 2 na MESMA amostra  -> vies de selecao (esperado: otimista)")
    print("  B) etapa 2 em amostra NOVA   -> metodo honesto (particao pre-fixada)")
    print(f"  replicas por ponto: {REP}")
    print()

    Ns = [100, 200, 400, 800, 1600]
    out = {}
    for modo in ("mesma", "nova"):
        print(f"  --- {modo} ---")
        print(f"  {'N':>6}{'Delta_50':>12}{'D*sqrt(N)/s':>14}{'erro_atrib':>12}")
        pts = []
        for N in Ns:
            d, e = d50(N, modo)
            if d is None:
                print(f"  {N:>6}      (sem cruzamento)")
                continue
            if d == float("inf"):
                print(f"  {N:>6}{'sempre 1.0':>12}{'--':>14}"
                      f"{e if e is not None else -1:>12.3f}   <- vies de selecao")
                continue
            pts.append({"N": N, "d50": d, "erro_atribuicao": e})
            print(f"  {N:>6}{d:>12.6f}{d * math.sqrt(N) / SIGMA:>14.4f}"
                  f"{e if e is not None else -1:>12.3f}")
        if len(pts) >= 2:
            lnN = np.array([math.log(p["N"]) for p in pts])
            lnD = np.array([math.log(p["d50"]) for p in pts])
            sl = float(np.polyfit(lnN, lnD, 1)[0])
            print(f"  EXPONENTE: {sl:+.4f}")
            out[modo] = {"expoente": sl, "pontos": pts}
        else:
            out[modo] = {"expoente": None, "pontos": pts}
        print()

    em = out["mesma"]["expoente"]
    en = out["nova"]["expoente"]
    print("=" * 96)
    print("VEREDITO")
    print("=" * 96)
    print(f"  etapa2 na MESMA amostra : {f'{em:+.4f}' if em else 'n/a'}")
    print(f"  etapa2 em amostra NOVA  : {f'{en:+.4f}' if en else 'n/a'}")
    print(f"  referencias: cego -0.250 | informado -0.500")
    print()
    if en is not None:
        if en < -0.42:
            print("  >>> a particao cega TRANSMITE: a etapa 2 em dados novos")
            print("      alcanca perto de N^(-1/2). O metodo em duas etapas")
            print("      funciona como metodo, nao so' como medicao.")
        elif en < -0.34:
            print("  >>> parcial: fica entre -1/4 e -1/2. A particao transmite")
            print("      parte da informacao, mas o erro de atribuicao atenua.")
        else:
            print("  >>> NAO transmite: a etapa 2 em dados novos continua perto")
            print("      de N^(-1/4). Selecionar a particao com os dados NAO")
            print("      cria informacao nova -- e' so' um reuso disfarcado.")
    if em is not None and en is not None:
        print(f"\n  vies de selecao (mesma - nova) no expoente: {abs(em - en):.4f}")

    os.makedirs("resultados", exist_ok=True)
    json.dump({"experimento": 36, "sigma": SIGMA, "T": T, "replicas": REP,
               "dados": out,
               "referencias": {"cego": -0.25, "informado": -0.5},
               "leitura": ("a particao obtida por selecao nos mesmos dados nao "
                           "cria informacao; so' a etapa 2 em amostra nova diz "
                           "se a particao e' recuperavel de fato")},
              open("resultados/resultado_36.json", "w"), indent=2)
    print("\n  gravado: resultados/resultado_36.json")


if __name__ == "__main__":
    main()
