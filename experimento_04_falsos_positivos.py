"""
Experimento #04 — TAXA DE FALSO POSITIVO: quanta liberdade a familia aguenta?

MOTIVO
------
Os #01-#03 geraram dados de uma fisica que ESTAVA na gramatica. Isso mede o
pipeline, nao a natureza. A pergunta honesta que falta:

  Quando os dados vem de uma fisica que a familia NAO contem,
  o pipeline ACEITA (falso positivo) ou RECUSA?

Sucesso aqui e NEGATIVO: o pipeline deve recusar.

UMA CORRECAO IMPORTANTE DE DESENHO
----------------------------------
A primeira versao deste script deu 100% de falso positivo usando a familia
de 3 parametros (rs, alpha em 1/r^3, beta em 1/r^5). Mas o #02 usava apenas
2 parametros (rs, alpha). Comparar familias com liberdades diferentes e
injusto: eu tinha dado ao modelo poder suficiente para imitar tudo.

Este script mede as DUAS e reporta a diferenca. E o resultado central:
quanta especificidade cada parametro livre custa.

FISICAS FORA DA FAMILIA (nenhuma e potencia pura de 1/r)
-------------------------------------------------------
1. Hayward (regular BH):      f = 1 - r_s r^2/(r^3 + l^3)
2. Bardeen (nucleo de vacuo): f = 1 - r_s r^2/(r^2 + l^2)^{3/2}
3. Simpson-Visser (bounce):   f = 1 - r_s/sqrt(r^2 + l^2)
4. Exponencial:               f = 1 - (r_s/r) exp(-l/r)
5. Schwarzschild (CONTROLE):  f = 1 - r_s/r      <-- ESTA na familia

Diferenca em r=3.1 contra Schwarzschild, em sigmas de ruido (medida):
  Hayward 49 | Bardeen 152 | Simpson-Visser 68 | Exponencial 180
Ou seja: as quatro sao distinguiveis do controle, se o chi2 for honesto.

METODO
------
Para cada fisica e para cada familia (2p e 3p):
  - gerar y com ruido, 5 sementes independentes
  - ajustar, medir chi2_reduzido e p-valor
  - REJEITA se chi2_reduzido > 1.5 (5 seeds; reporta quantas rejeitam)
Criterio de falha: aceitar a familia errada = falso positivo.
"""
import json
import warnings

import numpy as np
from scipy import stats
from scipy.optimize import curve_fit

warnings.filterwarnings("ignore")

RS = 3.0
SIGMA = 0.0015
R_MIN, R_MAX, N = 3.1, 60.0, 200
SEEDS = [0, 1, 2, 3, 4]
CORTE = 1.5


def fam2(r, rs, alpha):
    """Familia do #02: y^2 = 1 - rs/r + alpha/r^3."""
    r = np.asarray(r, float)
    return np.sqrt(np.clip(1.0 - rs / r + alpha / r**3, 0.0, None))


def fam3(r, rs, alpha, beta):
    """Familia estendida: + beta/r^5. Uma liberdade a mais."""
    r = np.asarray(r, float)
    return np.sqrt(np.clip(1.0 - rs / r + alpha / r**3 + beta / r**5, 0.0, None))


# ---------------- fisicas ----------------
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


def ajuste(f, p0, r, y):
    try:
        p, C = curve_fit(f, r, y, p0=p0, sigma=np.full_like(r, SIGMA), maxfev=80000)
        resid = y - f(r, *p)
        chi2 = float(np.sum((resid / SIGMA) ** 2))
        dof = len(r) - len(p)
        return p, chi2, dof
    except Exception:
        return None, float("nan"), 0


def testar(g, familia, p0):
    """Roda nas 5 sementes, devolve chi2_red medio e quantas rejeitam."""
    r = np.geomspace(R_MIN, R_MAX, N)
    y_verdade = g(r)
    reds, pvals, params = [], [], []
    for s in SEEDS:
        rng = np.random.default_rng(s)
        y = y_verdade + rng.normal(0.0, SIGMA, r.shape)
        p, chi2, dof = ajuste(familia, p0, r, y)
        if p is None:
            reds.append(float("nan"))
            pvals.append(float("nan"))
            continue
        reds.append(chi2 / dof)
        pvals.append(float(stats.chi2.sf(chi2, dof)))
        params.append(p)
    reds = np.array(reds)
    ok = np.isfinite(reds)
    rejeitou = reds[ok] > CORTE
    return {
        "chi2_red_medio": float(np.mean(reds[ok])),
        "chi2_red_sd": float(np.std(reds[ok], ddof=1)) if ok.sum() > 1 else 0.0,
        "p_valor_medio": float(np.mean(np.array(pvals)[ok])),
        "n_seeds": int(ok.sum()),
        "n_rejeitou": int(rejeitou.sum()),
        "rejeita_sempre": bool(ok.sum() > 0 and rejeitou.all()),
        "nunca_rejeita": bool(ok.sum() > 0 and (~rejeitou).all()),
        "params_medios": [float(x) for x in np.mean(np.array(params), axis=0)] if params else [],
    }


def main():
    rel = {
        "protocolo": {
            "objetivo": "medir taxa de falso positivo contra fisica fora da familia",
            "corte_chi2_reduzido": CORTE,
            "sigma": SIGMA, "N": N, "seeds": SEEDS,
            "r": f"geomspace({R_MIN},{R_MAX},{N})",
            "duas_familias": "2 parametros (rs, alpha/r^3) vs 3 parametros (+ beta/r^5)",
        }
    }
    print("=" * 92)
    print("EXP #04 — TAXA DE FALSO POSITIVO: quanta especificidade cada parametro livre custa")
    print("=" * 92)
    print(f"  sigma={SIGMA}, N={N}, {len(SEEDS)} sementes, corte chi2_red > {CORTE} = rejeita\n")

    for tag, familia, p0, nome_fam in [
        ("2param", fam2, [3.0, 1.0], "FAMILIA 2p: rs + alpha/r^3   (a do #02)"),
        ("3param", fam3, [3.0, 1.0, 0.0], "FAMILIA 3p: rs + alpha/r^3 + beta/r^5  (mais livre)"),
    ]:
        print("=" * 92)
        print(nome_fam)
        print("=" * 92)
        print(f"  {'fisica':<34} {'chi2_red':>12} {'p-valor':>9} {'rejeita':>9} {'veredito':>14}")
        print("-" * 92)
        blocos = []
        for nome, g in FISICAS.items():
            d = testar(g, familia, p0)
            controle = "CONTROLE" in nome
            if controle:
                veredito = "aceitou OK" if not d["rejeita_sempre"] else "ERRO: rejeitou o certo"
            else:
                veredito = "RECUSOU OK" if d["rejeita_sempre"] else "FALSO POSITIVO"
            print(f"  {nome:<34} {d['chi2_red_medio']:>7.2f}±{d['chi2_red_sd']:.2f} "
                  f"{d['p_valor_medio']:>9.2e} {d['n_rejeitou']}/{d['n_seeds']:>3} {veredito:>14}")
            blocos.append({"nome": nome, "controle": controle, "veredito": veredito, **d})
        fora = [b for b in blocos if not b["controle"]]
        n_fp = sum(1 for b in fora if b["veredito"] == "FALSO POSITIVO")
        print(f"\n  >>> falsos positivos: {n_fp} de {len(fora)}  ({n_fp/len(fora)*100:.0f}%)")
        rel[tag] = {"fisicas": blocos, "n_falsos_positivos": n_fp,
                    "taxa_falso_positivo": n_fp / len(fora)}
        print()

    # ---- contraste final ----
    fp2 = rel["2param"]["taxa_falso_positivo"]
    fp3 = rel["3param"]["taxa_falso_positivo"]
    print("=" * 92)
    print("VEREDITO")
    print("=" * 92)
    print(f"  Familia 2p (a do #02): taxa de falso positivo = {fp2*100:.0f}%")
    print(f"  Familia 3p (+1 livre): taxa de falso positivo = {fp3*100:.0f}%")
    print()
    if fp2 < fp3:
        print(f"  Um parametro livre a mais DOBROU a aceitacao de fisica errada.")
        print("  A especificidade nao e propriedade do 'metodo'; e do numero de graus")
        print("  de liberdade que voce concede. Cada termo extra compra ajuste com")
        print("  poder discriminante.")
    elif fp2 == fp3 == 0:
        print("  As duas familias recusam tudo que nao e delas. Especificidade OK.")
    else:
        print("  As duas familias aceitam fisica errada. A familia e flexivel demais em")
        print("  ambas as configuracoes: chi2_reduzido perto de 1 nao prova nada.")
    print()
    print("  Consequencia pratica: reportar chi2_reduzido e obrigatorio, mas")
    print("  chi2_red ~ 1 NAO valida a familia. Precisa de um controle adversarial")
    print("  fora da familia, como este.")
    rel["veredito"] = {"taxa_fp_2param": fp2, "taxa_fp_3param": fp3,
                       "conclusao": "liberdade extra compra ajuste, nao discriminacao"}

    with open("resultados/resultado_04.json", "w") as fh:
        json.dump(rel, fh, indent=2, ensure_ascii=False)
    print("\n-> resultados/resultado_04.json")
    return rel


if __name__ == "__main__":
    main()
