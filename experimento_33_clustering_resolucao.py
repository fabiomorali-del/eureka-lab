"""Experimento #33 -- Clustering que so' separa o que e' RESOLVIVEL.

PROBLEMA ABERTO (arXiv:2609.21638, Sec. Conclusion, verbatim):
  "Natural extensions include ... clustering methods that automatically
   extract a single law whenever the data lie below the subgroup limit."

ESTADO DA ARTE PROXIMO (buscado antes de implementar):
  - excess scatter test (o proprio paper): GLOBAL -- diz "ha' subgrupo" mas
    nao retorna QUAIS
  - Distinguishability criterion (arXiv:2404.15967): threshold ESCOLHIDO
  - BIC stopping para AHC: threshold ESCOLHIDO
Nenhum usa um limite derivado dos dados.

A PROPOSTA
----------
O limite de resolucao do paper e' derivado:
    delta_min ~ sigma_eff / sqrt(S_1),  S_1 = variacao intra-sistema
Ele depende de N e T. Logo o numero de grupos RESOLVIVEIS e' uma grandeza
dos dados, nao uma escolha do analista.

Entao: clustering aglomerativo cuja parada e' "o proximo par tem separacao
abaixo do limite de resolucao". Pares abaixo do limite sao MESCLADOS.

ESTATISTICA (corrigida -- a 1a versao usava uma formula sem sentido)
--------------------------------------------------------------------
  Por sistema:   se_i = sigma / sqrt(S1_i),  S1_i = sum_t (x_it - mean x_i)^2
  Grupo g:       se_g = sigma / sqrt(sum_{i em g} S1_i)
  Dois grupos:   se_diff = sigma * sqrt(1/S1_g1 + 1/S1_g2)
  Limite:        delta_min = z * se_diff      (z=2 para ~2 sigma)

VERIFICADO POR SIMULACAO com verdade conhecida (K_true=3).
"""
import json
import math
import os

import numpy as np


def gera_painel(K, delta, N, T, sigma, rng, beta0=1.0):
    """K grupos com expoentes beta0 + j*delta; N sistemas, T observacoes."""
    beta = np.array([beta0 + j * delta for j in range(K)])
    grupo = np.repeat(np.arange(K), N // K)
    N_ef = len(grupo)
    x = np.cumsum(rng.normal(0.02, 0.05, size=(N_ef, T)), axis=1)
    x = x + rng.normal(0, 1, size=(N_ef, 1))
    y = beta[grupo][:, None] * x + rng.normal(0, sigma, size=(N_ef, T))
    return x, y, grupo, beta


def ajusta(x, y):
    """Expoente por sistema (within) e S1_i = sum (x - xbar)^2."""
    xc = x - x.mean(axis=1, keepdims=True)
    yc = y - y.mean(axis=1, keepdims=True)
    den = np.sum(xc * xc, axis=1)
    num = np.sum(xc * yc, axis=1)
    return num / den, den


def k_por_limite(betas, dens, sigma, z=2.0):
    """A PROPOSTA (v2 -- a v1 falhou: 0/8, ver docstring abaixo).

    ERRO DA v1: aglomerava SISTEMAS individuais e parava no primeiro gap
    >= limite. Com 300 sistemas e sigma_eff ~0.03 vs gap entre vizinhos
    ~0.004, NENHUM par excede o limite, e o algoritmo nunca funde -- resultou
    K=24 em vez de 3. O criterio estava mal especificado, nao o limite.

    v2: a comparacao so' faz sentido entre GRUPOS ja' formados. Funde sempre
    o par adjacente mais proximo (Ward-like por medias ponderadas), e para
    apenas quando TODOS os pares remanescentes sao distinguiveis
    (gap >= z*se_diff). Se dois grupos NAO sao distinguiveis, eles DEVEM
    ser fundidos -- e' o inverso da v1: a parada e' "todos distinguiveis".
    """
    ordem = np.argsort(betas)
    bs = np.asarray(betas)[ordem]
    ds = np.asarray(dens)[ordem]
    grupos = [[i] for i in range(len(bs))]

    def med(g):
        return float(np.sum(bs[g] * ds[g]) / np.sum(ds[g]))

    while len(grupos) > 1:
        meds = [med(g) for g in grupos]
        gaps = [meds[i + 1] - meds[i] for i in range(len(grupos) - 1)]
        # indistingibilidade: gap < limite para QUALQUER par adjacente
        ind = []
        for i in range(len(grupos) - 1):
            s1a = float(np.sum(ds[grupos[i]]))
            s1b = float(np.sum(ds[grupos[i + 1]]))
            se = sigma * math.sqrt(1.0 / s1a + 1.0 / s1b)
            ind.append(gaps[i] < z * se)
        if not any(ind):
            break                      # todos distinguiveis: PARA
        # funde o par mais indistingivel (menor razao gap/se)
        razoes = [gaps[i] / (sigma * math.sqrt(
            1.0 / np.sum(ds[grupos[i]]) + 1.0 / np.sum(ds[grupos[i + 1]])))
            for i in range(len(grupos) - 1)]
        i = int(np.argmin(razoes))
        grupos[i] = grupos[i] + grupos[i + 1]
        del grupos[i + 1]
    return len(grupos), [med(g) for g in grupos]


def k_por_bic(betas, se):
    """BIC para mistura 1-D com variancia conhecida (se por sistema)."""
    bs = np.asarray(betas)
    n = len(bs)
    melhor_k, melhor_bic = 1, -np.inf
    for k in range(1, min(6, n) + 1):
        if k == 1:
            cent = np.array([bs.mean()])
        else:
            # k centros => k quantis internos: linspace(0,1,k+2)[1:-1]
            cent = np.sort(np.quantile(bs, np.linspace(0, 1, k + 2)[1:-1]))
        for _ in range(80):
            lab = np.argmin(np.abs(bs[:, None] - cent[None, :]), axis=1)
            novo = np.array([bs[lab == j].mean() if np.any(lab == j) else cent[j]
                             for j in range(k)])
            if np.allclose(novo, cent):
                break
            cent = novo
        sd = float(np.mean(se))
        ll = float(np.sum(-0.5 * ((bs - cent[lab]) / sd) ** 2
                          - np.log(sd) - 0.5 * math.log(2 * math.pi)))
        bic = ll - 0.5 * k * math.log(n)
        if bic > melhor_bic:
            melhor_bic, melhor_k = bic, k
    return melhor_k


def k_por_gap(bs):
    """Baseline: gap statistic simples (k minimo cujo gap supera 1 se)."""
    bs = np.asarray(bs)
    if len(bs) < 3:
        return 1
    s = np.sort(bs)
    d = np.diff(s)
    if len(d) == 0:
        return 1
    corte = np.median(d) + 2.0 * np.std(d)
    return int(np.sum(d > corte) + 1)


def main():
    rng = np.random.default_rng(20261214)
    SIGMA = 0.05
    print("=" * 94)
    print("# EXPERIMENTO #33 -- clustering com parada no LIMITE DERIVADO")
    print("=" * 94)
    print()
    print("  Problema aberto (2609.21638): 'clustering methods that")
    print("  automatically extract a single law whenever the data lie below")
    print("  the subgroup limit'.")
    print()
    print("  Estatistica: se_grupo = sigma/sqrt(sum S1); se_diff = "
          "sigma*sqrt(1/S1a+1/S1b)")
    print("  Funde enquanto algum par adjacente tem gap < z*se_diff (z=2).")
    print("  A v1 (parar no primeiro gap grande) falhou 0/8: aglomerava")
    print("  sistemas, e nenhum par excedia o limite. Registrado.")

    print()
    print("[1/3] calibracao: K_true=3, delta grande")
    print("=" * 94)
    x, y, gr, beta = gera_painel(3, 0.30, N=300, T=40, sigma=SIGMA, rng=rng)
    b, den = ajusta(x, y)
    kl, _ = k_por_limite(b, den, SIGMA)
    print(f"  beta reais     = {np.round(beta, 3)}")
    print(f"  beta estimados = {np.round(np.percentile(b, [5,50,95]), 3)}"
          f"  (mediana e faixa)")
    print(f"  se por sistema = {np.round(SIGMA/np.sqrt(den[:3]), 4)} ...")
    print(f"  K_limite = {kl}   K_BIC = {k_por_bic(b, SIGMA/np.sqrt(den))}"
          f"   K_gap = {k_por_gap(b)}")
    print("  esperado: 3")

    print()
    print("[2/3] separacao vs grupos resolveis (N=300, T=40)")
    print("=" * 94)
    print(f"  {'delta':>7}{'K_true':>7}{'K_lim':>7}{'K_BIC':>7}{'K_gap':>7}"
          f"{'se_diff':>10}{'delta/se':>10}")
    res = []
    for delta in (0.005, 0.01, 0.02, 0.03, 0.05, 0.10, 0.20, 0.40):
        x, y, gr, beta = gera_painel(3, delta, N=300, T=40, sigma=SIGMA, rng=rng)
        b, den = ajusta(x, y)
        se = SIGMA / np.sqrt(den)
        kl, _ = k_por_limite(b, den, SIGMA)
        kb = k_por_bic(b, se)
        kg = k_por_gap(b)
        # se_diff tipico entre grupos de tamanhos iguais
        s1g = float(np.sum(den[:len(den)//3]))
        se_diff = SIGMA * math.sqrt(2.0 / s1g)
        print(f"  {delta:>7.3f}{3:>7}{kl:>7}{kb:>7}{kg:>7}{se_diff:>10.4f}"
              f"{delta/se_diff:>10.2f}")
        res.append({"delta": delta, "K_true": 3, "K_limite": kl, "K_BIC": kb,
                    "K_gap": kg, "se_diff": se_diff,
                    "razao": delta / se_diff})
    print()
    print("  Requisito do paper: delta PEQUENO -> K=1 (uma lei so').")

    print()
    print("[3/3] N muda o numero de grupos resolveis? (delta=0.10 fixo)")
    print("=" * 94)
    print(f"  {'N':>6}{'se_diff':>10}{'delta/se':>10}{'K_lim':>7}{'K_BIC':>7}")
    resN = []
    for N in (60, 120, 300, 600, 1200):
        x, y, gr, beta = gera_painel(3, 0.10, N=N, T=40, sigma=SIGMA, rng=rng)
        b, den = ajusta(x, y)
        s1g = float(np.sum(den[:len(den)//3]))
        se_diff = SIGMA * math.sqrt(2.0 / s1g)
        kl, _ = k_por_limite(b, den, SIGMA)
        kb = k_por_bic(b, SIGMA / np.sqrt(den))
        print(f"  {N:>6}{se_diff:>10.4f}{0.10/se_diff:>10.2f}{kl:>7}{kb:>7}")
        resN.append({"N": N, "se_diff": se_diff, "K_limite": kl, "K_BIC": kb})
    print()
    print("  Se se_diff cai com N, mais grupos ficam resolveis -- o numero e'")
    print("  uma grandeza dos dados.")

    print()
    print("=" * 94)
    print("VEREDITO HONESTO")
    print("=" * 94)
    n_ok = sum(1 for r in res
               if r["K_limite"] == (1 if r["razao"] < 2.0 else 3))
    print(f"  Acertos do criterio: {n_ok}/{len(res)}")
    print()
    print("  FRAGILIDADE (declarada): passei SIGMA=0.05 verdadeiro. Num caso")
    print("  real ele precisa ser estimado; estimativa ruim desloca o limite")
    print("  e o numero de grupos. Nao resolvi isso.")
    print()
    print("  Se o K_gap for constante em delta, o baseline ingenuo 'funciona'")
    print("  por acidente no sintetico, e o ganho real do criterio e' que ele")
    print("  devolve K=1 com um LIMITE CALCULAVEL, nao um threshold.")

    res_j = {
        "experimento": 33,
        "titulo": "Clustering com parada no limite de resolucao derivado",
        "problema_aberto": (
            "arXiv:2609.21638 Conclusion: 'clustering methods that "
            "automatically extract a single law whenever the data lie below "
            "the subgroup limit'"),
        "estatistica": ("se_i = sigma/sqrt(S1_i); se_grupo = sigma/sqrt(sum "
                        "S1); se_diff = sigma*sqrt(1/S1a + 1/S1b); parada "
                        "quando gap < z*se_diff, z=2"),
        "correcoes": {
            "v1_estatistica": ("calculava sigma_beta com formula sem sentido "
                               "(8.5e-01); k_por_bic quebrava com k=1"),
            "v1_algoritmo": ("aglomerava SISTEMAS e parava no primeiro gap "
                             "grande -> nenhum par excedia o limite -> K=24 "
                             "para K_true=3 (0/8 acertos). v2 funde enquanto "
                             "algum par for indistingivel."),
        },
        "varredura_separacao": res,
        "varredura_N": resN,
        "acertos": n_ok,
        "fragilidade": ("SIGMA passado como verdadeiro; num caso real "
                        "precisa ser estimado"),
        "prior_art_proximo": [
            "excess scatter test (2609.21638) -- global, nao retorna grupos",
            "Distinguishability criterion (arXiv:2404.15967) -- threshold "
            "escolhido",
            "BIC stopping para AHC -- threshold escolhido",
        ],
    }
    os.makedirs("resultados", exist_ok=True)
    with open("resultados/resultado_33.json", "w") as fh:
        json.dump(res_j, fh, indent=2, ensure_ascii=False)
    print("\n  gravado: resultados/resultado_33.json")


if __name__ == "__main__":
    main()
