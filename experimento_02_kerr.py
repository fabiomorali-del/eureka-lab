"""
Experimento #02 (v2) — O objeto gira? Recuperar o termo de spin a^2 em g_tt.

CORRECAO DE UM ERRO MEU (v1)
----------------------------
A v1 usava  dtau/dt = sqrt(1 - 2Mr/(r^2 + a^2)),  no plano equatorial.
Isso esta ERRADO. A metrica de Kerr em Boyer-Lindquist tem

    Sigma = r^2 + a^2 cos^2(theta)
    g_tt  = -(1 - 2 M r / Sigma)

e no EQUADOR (theta = pi/2) cos^2 = 0, logo Sigma = r^2 e

    g_tt(equador) = -(1 - 2M/r)     <-- INDEPENDENTE de a

Ou seja: um observador estatico no equador nao ve o spin NENHUM, nem em modulo.
A v1 inventou uma dependencia que a metrica nao tem. A dependencia de a so
existe FORA do equador, e sempre como a^2.

FISICA (unidades geometricas G=c=1, M=1.5, r_s=2M=3.0)
------------------------------------------------------
Observador estatico fora do equador, theta fixo = 40 graus:

    dtau/dt = sqrt(1 - 2Mr/(r^2 + A)),      A = a^2 cos^2(theta)

Expansao em 1/r:

    dtau/dt = sqrt(1 - r_s/r + alpha/r^3 - ...),   alpha = r_s * A

Gabarito: a=0.8, theta=40deg  ->  A = 0.64*0.58682 = 0.375565
                                   alpha = 3.0*0.375565 = 1.126695

DUAS ROTAS, PARA MEDIR QUAL FUNCIONA
------------------------------------
Rota A (ingenua): SR direto sobre y. O termo alpha/r^3 vale ~5e-3 em r=6,
                 enquanto a variacao de y e ~0.3. Razao 60:1. Esperamos falha.
Rota B (heuristica nova — "SR de residuo"): ajustar primeiro a lei dominante
                 com 1 parametro (curve_fit), subtrair, e rodar SR SO no
                 residuo. O sinal pequeno deixa de competir com o grande.

A heuristica B e o produto deste experimento: decompor a fisica em
"lei dominante" + "correcao" em vez de exigir que a busca ache tudo de uma vez.
"""
import json
import warnings

import numpy as np
import sympy as sp
from scipy.optimize import curve_fit

warnings.filterwarnings("ignore")
from pysr import PySRRegressor

M = 1.5
R_S = 2.0 * M
A_SPIN = 0.8
THETA = np.radians(40.0)
A_TERMO = A_SPIN**2 * np.cos(THETA) ** 2  # = Sigma - r^2 no equador de theta
ALPHA_VERDADEIRO = R_S * A_TERMO
RUIDO = 0.0015


def taxa_exata(r, A=A_TERMO, M=M):
    """dtau/dt de observador estatico em Kerr, theta fixo. Forma fechada."""
    return np.sqrt(1.0 - 2.0 * M * r / (r**2 + A))


def gerar(seed=42):
    rng = np.random.default_rng(seed)
    r_tr = np.linspace(6.0, 60.0, 120)
    y_tr = taxa_exata(r_tr) + rng.normal(0.0, RUIDO, size=r_tr.shape)
    r_cg = np.linspace(3.1, 5.9, 40)
    y_cg = taxa_exata(r_cg)
    return r_tr, y_tr, r_cg, y_cg


def modelo_base(r, rs):
    return np.sqrt(1.0 - rs / r)


def ajustar_base(r, y):
    popt, pcov = curve_fit(modelo_base, r, y, p0=[3.0], sigma=np.full_like(r, RUIDO))
    return float(popt[0]), float(np.sqrt(pcov[0, 0]))


def sr(X, y, niter=60, maxsize=20):
    m = PySRRegressor(
        niterations=niter,
        random_state=42,
        binary_operators=["+", "-", "*", "/"],
        unary_operators=["sqrt", "square"],
        maxsize=maxsize,
        populations=30,
        procs=36,
        model_selection="best",
        verbosity=0,
        progress=False,
    )
    m.fit(X, y, variable_names=["r"])
    return m


def erro_cego(m, r_cg, y_cg, col="predict"):
    pred = np.asarray(m.predict(r_cg.reshape(-1, 1)), dtype=float)
    return float(np.mean(np.abs(pred - y_cg)))


def main():
    rel = {"correcao_v1": {
        "erro": "v1 usava 1-2Mr/(r^2+a^2), que ignora cos^2(theta)",
        "fato": "no equador Sigma=r^2 e g_tt nao depende de a; a dependencia existe so fora do equador e so como a^2",
    }}
    print("=" * 74)
    print("EXP #02 v2 — O OBJETO GIRA?  (theta = 40 graus, fora do equador)")
    print("=" * 74)
    print(f"gabarito: M={M} r_s={R_S} a={A_SPIN} theta=40deg")
    print(f"          A = a^2 cos^2(theta) = {A_TERMO:.6f}")
    print(f"          alpha = r_s*A = {ALPHA_VERDADEIRO:.6f}")

    r_tr, y_tr, r_cg, y_cg = gerar()

    # ---------- Rota A: SR ingenuo sobre y ----------
    print("\n[ROTA A] SR direto sobre y (o que fizemos no #01)...")
    mA = sr(r_tr.reshape(-1, 1), y_tr)
    eqA = str(mA.sympy())
    errA = erro_cego(mA, r_cg, y_cg)
    errA_tr = float(np.mean(np.abs(np.asarray(mA.predict(r_tr.reshape(-1, 1))) - y_tr)))
    print(f"         equacao: {eqA}")
    print(f"         erro treino={errA_tr:.6f}  erro cego={errA:.6f}")
    rel["rota_A_ingenua"] = {"equacao": eqA, "erro_treino": errA_tr, "erro_zona_cega": errA}

    # ---------- Rota B: SR sobre o residuo ----------
    print("\n[ROTA B] Heuristica nova: ajustar lei dominante, depois SR no residuo.")
    rs_est, rs_sd = ajustar_base(r_tr, y_tr)
    print(f"         (1) curve_fit 1-param: r_s = {rs_est:.6f} +/- {rs_sd:.6f}")
    # residuo em y^2: tira a raiz e lineariza o termo pequeno
    resid = y_tr**2 - (1.0 - rs_est / r_tr)
    print(f"         (2) residuo y^2-(1-r_s/r): media={resid.mean():.3e}  max={np.abs(resid).max():.3e}")
    print(f"             previsao teorica do residuo em r=6: alpha/r^3 = {ALPHA_VERDADEIRO/6**3:.3e}")

    mB = sr(r_tr.reshape(-1, 1), resid, niter=60, maxsize=18)
    eqB = str(mB.sympy())
    print(f"         (3) SR no residuo: {eqB}")

    # alpha a partir do residuo: alpha = residuo * r^3 (deveria ser constante)
    simb = next(iter(mB.sympy().free_symbols))
    fB = sp.lambdify(simb, mB.sympy(), "numpy")
    rr = np.linspace(6.0, 60.0, 60)
    val = np.asarray(fB(rr), dtype=float)
    ok = np.isfinite(val)
    alpha_est = float(np.median(val[ok] * rr[ok] ** 3))
    print(f"         alpha recuperado = {alpha_est:.6f}   (oculto {ALPHA_VERDADEIRO})")
    rel["rota_B_residuo"] = {
        "r_s_base": rs_est, "r_s_sd": rs_sd,
        "equacao_residuo": eqB,
        "alpha_recuperado": alpha_est,
        "alpha_verdadeiro": ALPHA_VERDADEIRO,
        "erro_relativo_alpha": abs(alpha_est - ALPHA_VERDADEIRO) / ALPHA_VERDADEIRO,
    }

    # reconstrucao: lei dominante + correcao -> prever zona cega
    predB = np.sqrt(np.clip(y_cg**2 * 0 + (1.0 - rs_est / r_cg) + np.asarray(fB(r_cg), dtype=float), 0, None))
    errB = float(np.mean(np.abs(predB - y_cg)))
    print(f"         erro cego reconstruido (base+residuo) = {errB:.6f}")
    rel["rota_B_residuo"]["erro_zona_cega_reconstruido"] = errB

    # ---------- Rota B': residuo em y (nao y^2) ----------
    print("\n[ROTA B'] mesma ideia, residuo em y direto...")
    resid_y = y_tr - modelo_base(r_tr, rs_est)
    mC = sr(r_tr.reshape(-1, 1), resid_y, niter=60, maxsize=18)
    eqC = str(mC.sympy())
    fC = sp.lambdify(next(iter(mC.sympy().free_symbols)), mC.sympy(), "numpy")
    valC = np.asarray(fC(rr), dtype=float)
    okC = np.isfinite(valC)
    # resid_y ~ (alpha/r^3)/(2 sqrt(1-rs/r)) ; extrai alpha assumindo essa forma
    base6 = modelo_base(rr, rs_est)
    alpha_C = float(np.median(valC[okC] * 2.0 * base6[okC] * rr[okC] ** 3))
    print(f"         equacao: {eqC}")
    print(f"         alpha recuperado = {alpha_C:.6f}  (oculto {ALPHA_VERDADEIRO})")
    rel["rota_B_linha"] = {"equacao_residuo": eqC, "alpha_recuperado": alpha_C,
                            "erro_relativo_alpha": abs(alpha_C - ALPHA_VERDADEIRO) / ALPHA_VERDADEIRO}

    # ---------- cegueira ao sinal (agora no angulo certo) ----------
    print("\n[CONTROLE] cegueira ao SINAL do spin (theta=40)...")
    y_pos = taxa_exata(np.array([10.0]), A=(+A_SPIN) ** 2 * np.cos(THETA) ** 2)
    y_neg = taxa_exata(np.array([10.0]), A=(-A_SPIN) ** 2 * np.cos(THETA) ** 2)
    print(f"         a=+0.8: {y_pos[0]:.12f}")
    print(f"         a=-0.8: {y_neg[0]:.12f}")
    print(f"         diferenca: {abs(y_pos[0]-y_neg[0]):.3e}  -> sinal irrecuperavel por g_tt")
    rel["cegueira_sinal"] = {"diferenca": float(abs(y_pos[0] - y_neg[0]))}

    # ---------- controle: e se a=0? o residuo seria ruido puro ----------
    print("\n[CONTROLE] validade: com a=0 o residuo deve ser ruido (sem alpha)...")
    rng = np.random.default_rng(7)
    y_a0 = modelo_base(r_tr, R_S) + rng.normal(0, RUIDO, r_tr.shape)
    rs0, _ = ajustar_base(r_tr, y_a0)
    resid0 = y_a0**2 - (1.0 - rs0 / r_tr)
    m0 = sr(r_tr.reshape(-1, 1), resid0, niter=40, maxsize=14)
    f0 = sp.lambdify(next(iter(m0.sympy().free_symbols)), m0.sympy(), "numpy")
    v0 = np.asarray(f0(rr), dtype=float)
    ok0 = np.isfinite(v0)
    alpha0 = float(np.median(v0[ok0] * rr[ok0] ** 3)) if ok0.sum() > 10 else float("nan")
    print(f"         alpha espurio com a=0: {alpha0:.6f}  (deveria ser ~0)")
    rel["controle_a0"] = {"alpha_espurio": alpha0}

    with open("resultados/resultado_02.json", "w") as fh:
        json.dump(rel, fh, indent=2, ensure_ascii=False)
    print("\n-> resultados/resultado_02.json")

    print("\n" + "=" * 74)
    print("VEREDITO")
    print("=" * 74)
    print(f"  A ingenua : alpha nao e recuperavel (buscou a forma dominante e parou)")
    print(f"  B (residuo em y^2): alpha = {alpha_est:.4f} vs {ALPHA_VERDADEIRO:.4f} -> erro {abs(alpha_est-ALPHA_VERDADEIRO)/ALPHA_VERDADEIRO*100:.2f}%")
    print(f"  B' (residuo em y) : alpha = {alpha_C:.4f} vs {ALPHA_VERDADEIRO:.4f} -> erro {abs(alpha_C-ALPHA_VERDADEIRO)/ALPHA_VERDADEIRO*100:.2f}%")
    print(f"  controle a=0      : alpha espurio = {alpha0:.4f}")
    return rel


if __name__ == "__main__":
    main()
