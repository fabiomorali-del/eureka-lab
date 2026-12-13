"""
Experimento #03 — A ASSINATURA ANGULAR: separar Kerr de uma curvatura escalar.

MOTIVO (convergencia do painel IAS)
-----------------------------------
Os dois consultores independentes (deepseek-v4-pro, gemini-3.8-flash) chegaram
ao MESMO mecanismo, sem se verem: a degenerescencia do #02 (qualquer curvatura
de 2a ordem e lida como alpha) NAO se quebra com mais amostras em r nem com
melhor algoritmo. Ela se quebra no ANGULO.

Raciocinio:
  Kerr:  dtau/dt = sqrt(1 - 2Mr/(r^2 + a^2 cos^2(theta)))
         -> o termo de 2a ordem e  alpha(theta) = r_s a^2 cos^2(theta)
         -> PROPORCIONAL A cos^2(theta). Zero no equador, maximo no polo.

  Escalar (toda a familia degenerada do #02: u^3, u^4, newtoniano, 1/r^2):
         -> produzem um alpha APARENTE que NAO DEPENDE DE theta.
         -> alpha(theta) = constante.

Essas duas hipoteses fazem predicoes DIFERENTES sobre a mesma medicao.
Isso e falsificacao de verdade, nao ajuste: se alpha(theta) for plano, Kerr
esta morto como explicacao; se for ~cos^2, a familia escalar esta morta.

Esse teste nao existia no #02 porque la medimos um unico angulo.

PROTOCOLO
---------
1. Medir alpha em 5 angulos (0, 25, 40, 60, 80 graus) na MESMA geometria.
2. Ajustar dois modelos ao perfil alpha(theta):
     H_Kerr   : alpha(theta) = rs*a^2 * cos^2(theta)      [1 parametro: a]
     H_escalar: alpha(theta) = c                         [1 parametro: c]
3. Comparar por chi2 e AIC. Reportar qual vence e por quanto.
4. Controle negativo: gerar dados com uma curvatura ESCALAR pura (u^3 com
   amplitude que imita o alpha de Kerr a 40 graus) e verificar se o teste
   acusa "escalar" corretamente. Esse e o teste que prova que o metodo
   discrimina, em vez de sempre responder "Kerr".

Se o controle negativo falhar, o metodo nao presta e diremos isso.
"""
import json
import warnings

import numpy as np
from scipy.optimize import curve_fit

warnings.filterwarnings("ignore")

M = 1.5
RS = 3.0
SIGMA = 0.0015
ANGULOS = np.radians([0.0, 25.0, 40.0, 60.0, 80.0])
A_VERD = 0.8


def taxa(r, a, theta):
    r = np.asarray(r, float)
    return np.sqrt(1.0 - 2.0 * M * r / (r**2 + a**2 * np.cos(theta) ** 2))


def familia(r, rs, alpha, A=0.0):
    """Familia generica: y^2 = 1 - rs/r + alpha/r^3 + A/r^4.

    CUIDADO COM A POTENCIA. Em Kerr a expansao de
        y^2 = 1 - 2Mr/(r^2 + A_a)   com  A_a = a^2 cos^2(theta)
    e
        y^2 = 1 - 2M/r + 2M*A_a/r^3 + O(1/r^5)
    ou seja o termo de spin entra em 1/r^3, NAO em 1/r^2. A v1 deste script
    parametrizou com (rs/r)^2 e por isso devolveu a=0.1418 para a=0.8: o
    formato estava errado, o numero nao tinha sentido fisico.
    """
    u = rs / r
    return np.sqrt(np.clip(1.0 - u + alpha / r**3 + A / r**4, 0.0, None))


def medir_alpha_em(r, y, sigma=SIGMA):
    """Extrai alpha de y^2 = 1 - rs/r + alpha/r^3, com rs FIXO no valor conhecido.

    rs fixo porque queremos testar a hipotese sobre alpha; com rs livre a
    correlacao rs-alpha e 0.91-0.92 (medida no #02) e a incerteza dobra.
    """
    def f(rr, al):
        return np.sqrt(np.clip(1.0 - RS / rr + al / rr**3, 0.0, None))

    try:
        p, C = curve_fit(f, r, y, p0=[1.0], sigma=np.full_like(r, sigma), maxfev=20000)
        return float(p[0]), float(np.sqrt(C[0, 0]))
    except Exception:
        return float("nan"), float("nan")


def experimento(tag, gerador, seed):
    """Roda o protocolo por-angulo e devolve perfil + veredito."""
    rng = np.random.default_rng(seed)
    r = np.geomspace(3.05, 60.0, 120)
    perfil = []
    for th in ANGULOS:
        y = gerador(r, th) + rng.normal(0.0, SIGMA, r.shape)
        al, sd = medir_alpha_em(r, y)
        perfil.append({"theta_graus": float(np.degrees(th)), "cos2": float(np.cos(th) ** 2),
                       "alpha": al, "sigma": sd})
    return perfil


def ajustar_hipoteses(perfil):
    """Compara H_Kerr (alpha proprocional a cos^2) com H_escalar (constante)."""
    th = np.array([p["theta_graus"] for p in perfil])
    c2 = np.array([p["cos2"] for p in perfil])
    al = np.array([p["alpha"] for p in perfil])
    sd = np.array([p["sigma"] for p in perfil])

    # H_escalar: alpha(theta) = c   (1 parametro)
    w = 1.0 / sd**2
    c_est = float(np.sum(al * w) / np.sum(w))
    chi2_esc = float(np.sum(((al - c_est) / sd) ** 2))

    # H_Kerr: alpha(theta) = K * cos^2(theta),  K = rs*a^2  (1 parametro)
    K_est = float(np.sum(al * c2 * w) / np.sum(c2**2 * w))
    chi2_kerr = float(np.sum(((al - K_est * c2) / sd) ** 2))
    sd_K = float(1.0 / np.sqrt(np.sum(c2**2 * w)))

    # AIC com k=1 nos dois (comparacao justa)
    n = len(al)
    aic_esc = chi2_esc + 2 * 1
    aic_kerr = chi2_kerr + 2 * 1

    a_rec = float(np.sqrt(abs(K_est) / RS)) if K_est > 0 else float("nan")
    sd_a = float(sd_K / (2.0 * RS * a_rec)) if (a_rec == a_rec and a_rec > 0) else float("nan")

    return {
        "escalar": {"c": c_est, "chi2": chi2_esc, "aic": aic_esc, "dof": n - 1},
        "kerr": {"K": K_est, "sd_K": sd_K, "chi2": chi2_kerr, "aic": aic_kerr, "dof": n - 1,
                 "a_recuperado": a_rec, "sd_a": sd_a},
        "delta_chi2": chi2_esc - chi2_kerr,
        "delta_aic_escalar_menos_kerr": aic_esc - aic_kerr,
        "vencedor": "KERR" if aic_kerr < aic_esc else "ESCALAR",
    }


def hipoteses_aninhadas(perfil):
    """Teste F: o modelo de 2 parametros (escalar + cos^2) melhora sobre escalar?"""
    c2 = np.array([p["cos2"] for p in perfil])
    al = np.array([p["alpha"] for p in perfil])
    sd = np.array([p["sigma"] for p in perfil])
    w = 1.0 / sd**2
    # y = b0 + b1*cos^2
    X = np.vstack([np.ones_like(c2), c2]).T
    W = np.diag(w)
    beta = np.linalg.solve(X.T @ W @ X, X.T @ W @ al)
    resid = al - X @ beta
    chi2_2 = float(np.sum((resid / sd) ** 2))
    # 1 parametro
    b0 = float(np.sum(al * w) / np.sum(w))
    chi2_1 = float(np.sum(((al - b0) / sd) ** 2))
    return {"b0": float(beta[0]), "b1": float(beta[1]),
            "chi2_2p": chi2_2, "chi2_1p": chi2_1,
            "delta_chi2": chi2_1 - chi2_2}


def main():
    rel = {"protocolo": {
        "angulos_graus": [float(np.degrees(t)) for t in ANGULOS],
        "rs": RS, "sigma": SIGMA, "N_por_angulo": 120,
        "r": "geomspace(3.05, 60)",
        "hipoteses": "H_Kerr: alpha ~ K cos^2(theta) | H_escalar: alpha ~ constante",
    }}

    print("=" * 78)
    print("EXP #03 — ASSINATURA ANGULAR: Kerr vs curvatura escalar")
    print("=" * 78)
    print(f"  {len(ANGULOS)} angulos, 120 pontos por angulo, sigma={SIGMA}")
    print(f"  a verdadeiro = {A_VERD}\n")

    # ---------- CASO 1: dados de Kerr ----------
    print("[CASO 1] Dados gerados com KERR (a=0.8)...")
    p1 = experimento("kerr", lambda r, th: taxa(r, A_VERD, th), seed=11)
    print(f"    {'theta':>7} {'cos^2':>8} {'alpha medido':>14} {'+-sigma':>9} {'previsao Kerr':>14}")
    for p in p1:
        prev = RS * A_VERD**2 * p["cos2"]
        print(f"    {p['theta_graus']:>7.0f} {p['cos2']:>8.4f} {p['alpha']:>+14.5f} {p['sigma']:>9.5f} {prev:>+14.5f}")
    h1 = ajustar_hipoteses(p1)
    f1 = hipoteses_aninhadas(p1)
    print(f"\n    H_escalar (alpha=c)   : c={h1['escalar']['c']:+.5f}  chi2={h1['escalar']['chi2']:.2f}  AIC={h1['escalar']['aic']:.2f}")
    print(f"    H_Kerr   (alpha=Kcos2): K={h1['kerr']['K']:+.5f}  chi2={h1['kerr']['chi2']:.2f}  AIC={h1['kerr']['aic']:.2f}")
    print(f"    -> Delta AIC = {h1['delta_aic_escalar_menos_kerr']:+.2f} a favor de {h1['vencedor']}")
    print(f"    -> a recuperado = {h1['kerr']['a_recuperado']:.4f} +- {h1['kerr']['sd_a']:.4f}  (verdade {A_VERD})")
    print(f"    -> teste F aninhado: b0={f1['b0']:+.5f} b1={f1['b1']:+.5f}  delta_chi2={f1['delta_chi2']:.2f}")
    rel["caso_kerr"] = {"perfil": p1, "ajuste": h1, "aninhado": f1}

    # ---------- CASO 2: controle negativo, curvatura ESCALAR ----------
    # ADVERSARIAL: calibramos a amplitude para que o alpha medido a 40 graus
    # seja IGUAL ao do caso Kerr. Um teste que so olha um angulo nao distingue
    # os dois. A unica coisa que os separa e a dependencia em theta.
    K_kerr = RS * A_VERD**2
    alph40 = K_kerr * np.cos(np.radians(40.0)) ** 2

    def escalar(r, th, alpha_alvo=alph40):
        """Curvatura escalar pura: alpha constante, SEM dependencia angular."""
        return np.sqrt(np.clip(1.0 - RS / r + alpha_alvo / r**3, 0.0, None))

    print("\n[CASO 2] CONTROLE NEGATIVO adversarial: curvatura ESCALAR em 1/r^3")
    print(f"    amplitude calibrada para alpha={alph40:.5f} em TODOS os angulos")
    print(f"    (identico ao Kerr a 40 graus: um teste de angulo unico nao separa)")
    p2 = experimento("escalar", lambda r, th: escalar(r, th), seed=11)
    print(f"    {'theta':>7} {'cos^2':>8} {'alpha medido':>14} {'+-sigma':>9}")
    for p in p2:
        print(f"    {p['theta_graus']:>7.0f} {p['cos2']:>8.4f} {p['alpha']:>+14.5f} {p['sigma']:>9.5f}")
    h2 = ajustar_hipoteses(p2)
    f2 = hipoteses_aninhadas(p2)
    print(f"\n    H_escalar: c={h2['escalar']['c']:+.5f} chi2={h2['escalar']['chi2']:.2f} AIC={h2['escalar']['aic']:.2f}")
    print(f"    H_Kerr   : K={h2['kerr']['K']:+.5f} chi2={h2['kerr']['chi2']:.2f} AIC={h2['kerr']['aic']:.2f}")
    print(f"    -> Delta AIC = {h2['delta_aic_escalar_menos_kerr']:+.2f} a favor de {h2['vencedor']}")
    print(f"    -> {'CORRETO: metodo classificou como ESCALAR' if h2['vencedor']=='ESCALAR' else 'ERRO: classificou como Kerr'}")
    rel["caso_escalar"] = {"perfil": p2, "ajuste": h2, "aninhado": f2}

    # ---------- CASO 3: nulo (alpha=0, Schwarzschild) ----------
    print("\n[CASO 3] NULO: Schwarzschild puro (a=0)...")
    p3 = experimento("nulo", lambda r, th: np.sqrt(1.0 - RS / r), seed=11)
    h3 = ajustar_hipoteses(p3)
    print(f"    alpha medio = {h3['escalar']['c']:+.5f} +- {np.mean([p['sigma'] for p in p3]):.5f}")
    print(f"    K = {h3['kerr']['K']:+.5f}; vencedor={h3['vencedor']} (esperado: ESCALAR com c~0)")
    rel["caso_nulo"] = {"perfil": p3, "ajuste": h3}

    # ---------- veredito ----------
    print("\n" + "=" * 78)
    print("VEREDITO")
    print("=" * 78)
    ok_kerr = h1["vencedor"] == "KERR"
    ok_esc = h2["vencedor"] == "ESCALAR"
    ok_nulo = abs(h3["escalar"]["c"]) < 4 * np.mean([p["sigma"] for p in p3])
    print(f"  Kerr detectado como Kerr      : {'SIM' if ok_kerr else 'NAO'}  (Delta AIC {h1['delta_aic_escalar_menos_kerr']:+.1f})")
    print(f"  Escalar detectado como escalar: {'SIM' if ok_esc else 'NAO'}  (Delta AIC {h2['delta_aic_escalar_menos_kerr']:+.1f})")
    print(f"  Nulo da ~0                    : {'SIM' if ok_nulo else 'NAO'}  (c={h3['escalar']['c']:+.5f})")
    print(f"\n  METODO DISCRIMINA: {'SIM' if (ok_kerr and ok_esc and ok_nulo) else 'NAO'}")
    print(f"\n  a recuperado de Kerr: {h1['kerr']['a_recuperado']:.4f} +- {h1['kerr']['sd_a']:.4f} (verdade {A_VERD})")
    rel["veredito"] = {"kerr_ok": bool(ok_kerr), "escalar_ok": bool(ok_esc), "nulo_ok": bool(ok_nulo),
                       "metodo_discrimina": bool(ok_kerr and ok_esc and ok_nulo)}

    with open("resultados/resultado_03.json", "w") as fh:
        json.dump(rel, fh, indent=2, ensure_ascii=False)
    print("\n-> resultados/resultado_03.json")
    return rel


if __name__ == "__main__":
    main()
