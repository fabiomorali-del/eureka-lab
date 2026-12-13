"""
Experimento #05 — o teste que o #04 nao fez: extrapolacao para FORA e para DENTRO.

MOTIVO (parecer IAS)
--------------------
O #04 mostrou que uma familia de potencias de 1/r ajusta Hayward, Bardeen e
Simpson-Visser com chi2_red ~ 1 (75-100% de falso positivo). O parecer apontou
que chi2_reduzido e um teste de QUALIDADE DE AJUSTE, nao de SELECAO DE MODELO:
ele nao pergunta "qual geometria", so "esta perto o suficiente".

O mecanismo concreto proposto: validar por EXTRAPOLACAO em r. A familia e um
truncamento de serie de Laurent. Truncamento explode fora da faixa onde foi
ajustado, enquanto a geometria verdadeira nao. Treinar num intervalo e prever
fora dele e o teste que o chi2 nao faz.

Protocolo
---------
1. Treinar em uma JANELA INTERNA (ex.: r em [8, 20]) e prever para fora:
   r em [3.1, 7] (mais perto) e r em [25, 60] (mais longe).
2. Comparar o erro de extrapolacao de cada modelo contra o ruido.
3. Fazer o mesmo para o Schwarzschild (controle): deve extrapolar bem.

Se as geometrias exóticas extrapolam mal e Schwarzschild bem, o teste serve.
Se todas extrapolam igual, o teste nao serve e diremos isso.
"""
import json
import warnings

import numpy as np
from scipy.optimize import curve_fit

warnings.filterwarnings("ignore")

RS = 3.0
SIGMA = 0.0015
N_TREINO = 80
N_FORA = 60
SEEDS = [0, 1, 2, 3, 4]


def fam2(r, rs, alpha):
    r = np.asarray(r, float)
    return np.sqrt(np.clip(1.0 - rs / r + alpha / r**3, 0.0, None))


def fam3(r, rs, alpha, beta):
    r = np.asarray(r, float)
    return np.sqrt(np.clip(1.0 - rs / r + alpha / r**3 + beta / r**5, 0.0, None))


def phys_hayward(r, l=1.0):
    return np.sqrt(np.clip(1.0 - RS * r**2 / (r**3 + l**3), 0.0, None))


def phys_bardeen(r, l=1.0):
    return np.sqrt(np.clip(1.0 - RS * r**2 / (r**2 + l**2) ** 1.5, 0.0, None))


def phys_simpson_visser(r, l=1.0):
    return np.sqrt(np.clip(1.0 - RS / np.sqrt(r**2 + l**2), 0.0, None))


def phys_exponencial(r, l=0.6):
    return np.sqrt(np.clip(1.0 - (RS / r) * np.exp(-l / r), 0.0, None))


def phys_schwarzschild(r):
    return np.sqrt(np.clip(1.0 - RS / r, 0.0, None))


FISICAS = {
    "Hayward (regular BH)": phys_hayward,
    "Bardeen (nucleo de vacuo)": phys_bardeen,
    "Simpson-Visser (bounce)": phys_simpson_visser,
    "Exponencial (decaimento rapido)": phys_exponencial,
    "Schwarzschild (CONTROLE)": phys_schwarzschild,
}


def testar_extrapolacao(g, familia, p0):
    """Treina dentro, preve fora. Compara erro com o ruido."""
    r_tr = np.linspace(8.0, 20.0, N_TREINO)
    r_perto = np.linspace(3.1, 7.0, N_FORA)
    r_longe = np.linspace(25.0, 60.0, N_FORA)

    res = {"perto": [], "longe": [], "dentro": []}
    for s in SEEDS:
        rng = np.random.default_rng(s)
        y = g(r_tr) + rng.normal(0.0, SIGMA, r_tr.shape)
        try:
            p, _ = curve_fit(familia, r_tr, y, p0=p0,
                             sigma=np.full_like(r_tr, SIGMA), maxfev=80000)
        except Exception:
            continue
        # dentro (baseline: quao bem ajusta onde viu)
        res["dentro"].append(float(np.mean(np.abs(familia(r_tr, *p) - g(r_tr)))))
        # perto (extrapolacao para dentro)
        pred_p = familia(r_perto, *p)
        real_p = g(r_perto)
        res["perto"].append(float(np.mean(np.abs(pred_p - real_p))))
        # longe (extrapolacao para fora)
        pred_l = familia(r_longe, *p)
        real_l = g(r_longe)
        res["longe"].append(float(np.mean(np.abs(pred_l - real_l))))

    out = {}
    for k, v in res.items():
        v = np.array(v)
        v = v[np.isfinite(v)]
        out[k] = {"media": float(v.mean()) if len(v) else float("nan"),
                  "sd": float(v.std(ddof=1)) if len(v) > 1 else 0.0,
                  "em_sigmas": float(v.mean() / SIGMA) if len(v) else float("nan")}
    return out


def main():
    rel = {"protocolo": {
        "pergunta": "a familia extrapola, ou so ajusta dentro?",
        "treino": f"linspace(8,20,{N_TREINO})",
        "previsao_perto": f"linspace(3.1,7,{N_FORA})  (extrapolacao para dentro)",
        "previsao_longe": f"linspace(25,60,{N_FORA})  (extrapolacao para fora)",
        "sigma": SIGMA, "seeds": SEEDS,
    }}
    print("=" * 96)
    print("EXP #05 — O TESTE QUE O #04 NAO FEZ: extrapolacao fora da janela de ajuste")
    print("=" * 96)
    print(f"  treino em r=[8,20], previsao em r=[3.1,7] (perto) e r=[25,60] (longe)")
    print(f"  sigma={SIGMA}; erro reportado em unidades de sigma\n")

    for tag, familia, p0, nome in [
        ("2param", fam2, [3.0, 1.0], "FAMILIA 2p: rs + alpha/r^3"),
        ("3param", fam3, [3.0, 1.0, 0.0], "FAMILIA 3p: + beta/r^5"),
    ]:
        print("=" * 96)
        print(nome)
        print("=" * 96)
        print(f"  {'fisica':<34} {'DENTRO':>16} {'PERTO (r<8)':>16} {'LONGE (r>20)':>16}")
        print("-" * 96)
        blocos = []
        for nome_f, g in FISICAS.items():
            d = testar_extrapolacao(g, familia, p0)
            print(f"  {nome_f:<34} "
                  f"{d['dentro']['em_sigmas']:>9.1f}s      "
                  f"{d['perto']['em_sigmas']:>9.1f}s      "
                  f"{d['longe']['em_sigmas']:>9.1f}s")
            blocos.append({"nome": nome_f, **d})
        rel[tag] = blocos
        print()

    # ---- o teste discrimina? ----
    print("=" * 96)
    print("VEREDITO: o teste de extrapolacao separa as geometrias?")
    print("=" * 96)
    for tag in ["2param", "3param"]:
        blocos = rel[tag]
        ctrl = [b for b in blocos if "CONTROLE" in b["nome"]][0]
        fora = [b for b in blocos if "CONTROLE" not in b["nome"]]
        # criterio: a fisica exotica extrapola PIOR que o controle por fator >3?
        separa = []
        for b in fora:
            f_p = b["perto"]["em_sigmas"] / max(ctrl["perto"]["em_sigmas"], 1e-9)
            f_l = b["longe"]["em_sigmas"] / max(ctrl["longe"]["em_sigmas"], 1e-9)
            ok = (f_p > 3.0) or (f_l > 3.0)
            separa.append((b["nome"], f_p, f_l, ok))
        print(f"\n  {tag}: controle extrapola {ctrl['perto']['em_sigmas']:.1f}s (perto), "
              f"{ctrl['longe']['em_sigmas']:.1f}s (longe)")
        for nome_f, f_p, f_l, ok in separa:
            print(f"    {nome_f:<34} x{f_p:>7.1f} perto, x{f_l:>7.1f} longe  "
                  f"{'SEPARA' if ok else 'nao separa'}")
        n_ok = sum(1 for _, _, _, ok in separa if ok)
        rel[f"{tag}_separa"] = {"n_separa": n_ok, "n_total": len(separa),
                                 "detalhe": [{"nome": n, "fator_perto": fp, "fator_longe": fl, "separa": ok}
                                             for n, fp, fl, ok in separa]}
        print(f"    -> {n_ok} de {len(separa)} separadas por extrapolacao")

    with open("resultados/resultado_05.json", "w") as fh:
        json.dump(rel, fh, indent=2, ensure_ascii=False)
    print("\n-> resultados/resultado_05.json")

    print("\n" + "=" * 96)
    print("O QUE ISSO SIGNIFICA")
    print("=" * 96)
    print("  Se a fisica exotica extrapola muito PIOR que o controle, entao o")
    print("  teste de extrapolacao e o detector de modelo que o chi2 nao era.")
    print("  Se todas extrapolam parecido, a familia e um aproximador universal")
    print("  no intervalo e nenhum teste radial separa as geometrias.")
    return rel


if __name__ == "__main__":
    main()
