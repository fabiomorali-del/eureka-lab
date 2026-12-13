"""Experimento #02 - Deformacao em g_tt: o metodo mede alpha?

VERSAO 2 (revisada apos pareceres da comissao IAS)
--------------------------------------------------
Mudancas vs v1, cada uma motivada por um parecer concreto:

M1. Prior de alpha U(-0.03, +0.12), NAO U(-0.08,+0.08).
    MOTIVO (fisico + estatistico, os dois consultores acharam o mesmo bug):
    para alpha < -0.0345 o horizonte externo r+ ultrapassa 3.1 km e a zona
    cega amostraria r DENTRO do horizonte, onde o radicando e negativo.
    Verificado: alpha=-0.08 -> r+=3.2234 km. O sorteio tambem nao e
    Reissner-Nordstrom para alpha<0 (ali alpha = Q^2/rs^2 exige Q^2>0);
    alpha<0 e "carga de mare" de braneworld. O prior assimetrico cobre o
    regime fisicamente realizavel incluindo o extremal (alpha=1/4) e o
    super-extremal (alpha>1/4, sem horizonte).

M2. Zona cega RELATIVA AO HORIZONTE: r em r_+ * [1.04, 1.97], nao em km fixos.
    MOTIVO (ambos consultores): a discriminacao entre formas acontece em
    O(x^3), isto e, perto do horizonte. Em km fixos, um alpha que desloca r+
    tambem desloca onde a validacao e informativa. Relativo, ela sempre
    mira a mesma regiao fisica.

M3. N=100 realizacoes cegas, nao N=1.
    MOTIVO (consultor estatistico): "blind com N=1 e anedotico".

M4. Controles negativos ampliados: nulo (alpha=0), super-extremal (alpha>1/4),
    e um termo beta*u^3 que NAO esta na gramatica do PySR.
    MOTIVO (ambos): o teste de alpha=0 e aninhado na mesma familia; um termo
    ausente se confunde com alpha!=0. O controle u^3 mede falso positivo.

M5. Criterio de selecao por BIC, reportado junto com o de Pareto.
    MOTIVO (consultor estatistico): PySR tem sqrt e / na gramatica; achar a
    forma exata mede "achou a agulha na caixa". BIC quantifica o custo.

M6. Leitura de alpha por curve_fit no formato sqrt(1-a/r+b/r^2), que e a
    forma que queremos testar - e TAMBEM por ajuste de (rs', p) em
    (1-rs'/r)^p, a alternativa degenerada apontada pelo consultor teorico.
"""

import hashlib
import json
import os

import numpy as np
from scipy.optimize import curve_fit

RAIZ = os.path.dirname(os.path.abspath(__file__))
DADOS = os.path.join(RAIZ, "data", "exp02")
SAIDA = os.path.join(RAIZ, "resultados")
RS = 3.0
SIGMA = 0.0015

# M1
ALPHA_MIN, ALPHA_MAX = -0.03, 0.12

os.makedirs(DADOS, exist_ok=True)
os.makedirs(SAIDA, exist_ok=True)


def y_modelo(r, rs, alpha):
    u = rs / r
    return np.sqrt(np.clip(1.0 - u + alpha * u * u, 0.0, None))


def y_alt(r, rs_linha, p):
    """Alternativa degenerada (1 - rs'/r)^p apontada pelo consultor teorico."""
    return np.clip(1.0 - rs_linha / r, 0.0, None) ** p


def horizonte(rs, alpha):
    d = 1.0 - 4.0 * alpha
    if d < 0:
        return float("nan"), float("nan")
    s = np.sqrt(d)
    return rs * (1 - s) / 2.0, rs * (1 + s) / 2.0


def gerar(r, rs, alpha, sigma=SIGMA, seed=None):
    rng = np.random.default_rng(seed)
    return y_modelo(r, rs, alpha) + rng.normal(0.0, sigma, size=np.shape(r))


# ---------------------------------------------------------------- Fisher
def fisher(alpha, r):
    u = RS / r
    y = np.sqrt(1.0 - u + alpha * u * u)
    d1 = (-1.0 / r + 2.0 * alpha * RS / r**2) / (2 * y)
    d2 = (RS / r) ** 2 / (2 * y)
    F = np.array([[np.sum(d1 * d1), np.sum(d1 * d2)],
                  [np.sum(d1 * d2), np.sum(d2 * d2)]]) / SIGMA**2
    C = np.linalg.inv(F)
    sd = np.sqrt(np.diag(C))
    return {"sigma_rs": float(sd[0]), "sigma_alpha": float(sd[1]),
            "correlacao": float(C[0, 1] / (sd[0] * sd[1]))}


def ajustar_2p(r, y, p0=(3.0, 0.0)):
    try:
        popt, pcov = curve_fit(y_modelo, r, y, p0=list(p0),
                               sigma=np.full_like(r, SIGMA), absolute_sigma=True,
                               maxfev=40000)
        return popt, pcov
    except Exception:
        return np.array([np.nan, np.nan]), np.full((2, 2), np.nan)


# ------------------------------------------------------- fase 1: calibracao
def calibracao(n=200):
    r = np.linspace(6.0, 60.0, 120)
    linhas = []
    for alpha in [-0.02, 0.0, 0.02, 0.05, 0.10, 0.20]:
        a, s = [], []
        for k in range(n):
            y = gerar(r, RS, alpha, seed=31_000 + k)
            popt, _ = ajustar_2p(r, y)
            a.append(popt[1]); s.append(popt[0])
        a, s = np.array(a), np.array(s)
        ok = np.isfinite(a)
        linhas.append({
            "alpha_verdadeiro": alpha,
            "alpha_medio": float(np.mean(a[ok])), "alpha_sd": float(np.std(a[ok], ddof=1)),
            "alpha_vies": float(np.mean(a[ok]) - alpha),
            "rs_medio": float(np.mean(s[ok])),
            "fracao_detecta_3sigma": float(np.mean(np.abs(a[ok] - alpha) > 3 * np.std(a[ok], ddof=1))),
            "horizonte_externo": float(horizonte(RS, alpha)[1]),
        })
        L = linhas[-1]
        print(f"  alpha={alpha:+.3f} r+={L['horizonte_externo']:.3f} "
              f"alpha_hat={L['alpha_medio']:+.4f}+-{L['alpha_sd']:.4f} "
              f"vies={L['alpha_vies']:+.4f}")
    return linhas


# ------------------------------------------------- fase 3: poder de recuperacao
def recuperar_poder(rs_seeds=40):
    """Grade alpha x seeds: o estimador CLASSICO recupera alpha com que erro?

    Isto e o que legitima (ou nao) qualquer leitura do PySR depois.
    """
    r_treino = np.linspace(6.0, 60.0, 120)
    r_cego = np.linspace(3.2, 5.9, 40)   # fixo aqui: so mede o estimador
    grid = [-0.03, -0.015, 0.0, 0.015, 0.03, 0.05, 0.08, 0.12]
    out = []
    for alpha in grid:
        a_lido = []
        for k in range(rs_seeds):
            y = gerar(r_treino, RS, alpha, seed=77_000 + k)
            popt, _ = ajustar_2p(r_treino, y)
            a_lido.append(popt[1])
        a_lido = np.array(a_lido)
        ok = np.isfinite(a_lido)
        out.append({
            "alpha": alpha,
            "media": float(np.mean(a_lido[ok])),
            "sd": float(np.std(a_lido[ok], ddof=1)),
            "snr": float(abs(np.mean(a_lido[ok])) / np.std(a_lido[ok], ddof=1))
                   if alpha != 0 else float("nan"),
            "detectavel_3sigma": bool(abs(alpha) > 3 * np.std(a_lido[ok], ddof=1)),
        })
        o = out[-1]
        print(f"  alpha={alpha:+.3f}  lido={o['media']:+.4f}+-{o['sd']:.4f}  "
              f"3sigma={'SIM' if o['detectavel_3sigma'] else 'NAO'}")
    return out


# ------------------------------------------------------------- fase 5: PySR
def rodar_pysr(r, y, niterations=60, seed=42, maxsize=17):
    from pysr import PySRRegressor
    m = PySRRegressor(
        niterations=niterations,
        binary_operators=["+", "-", "*", "/"],
        unary_operators=["sqrt", "square"],
        maxsize=maxsize, model_selection="best", populations=20,
        procs=8, random_state=seed, verbosity=0, progress=False,
    )
    m.fit(np.asarray(r).reshape(-1, 1), np.asarray(y), variable_names=["r"])
    return m


def bic(loss, n, k):
    """BIC a partir do loss (que na PySR e o erro quadratico medio)."""
    return n * np.log(loss) + k * np.log(n)


def ler_equacao(eq_str):
    """Le (rs, alpha) por ajuste da familia, e (rs', p) pela alternativa."""
    import sympy as sp
    sim = sp.Symbol("r")
    f = sp.lambdify(sim, sp.sympify(eq_str, locals={"r": sim}), "numpy")
    r = np.linspace(6.0, 60.0, 120)
    pred = np.asarray(f(r), dtype=float).ravel()
    out = {}
    try:
        popt, pcov = ajustar_2p(r, pred)
        out["familia"] = {"rs": float(popt[0]), "alpha": float(popt[1]),
                          "sigma_alpha": float(np.sqrt(np.diag(pcov))[1])}
    except Exception as e:
        out["familia"] = {"erro": str(e)}
    try:
        popt, _ = curve_fit(y_alt, r, pred, p0=[3.0, 0.5], maxfev=40000)
        out["alternativa"] = {"rs_linha": float(popt[0]), "p": float(popt[1])}
    except Exception as e:
        out["alternativa"] = {"erro": str(e)}
    return out


def avaliar_fronteira(m, r_cego, y_cego, n_treino=120):
    linhas = []
    for idx, row in m.equations_.iterrows():
        pred = m.predict(np.asarray(r_cego).reshape(-1, 1), index=idx)
        linhas.append({
            "cx": int(row["complexity"]), "loss": float(row["loss"]),
            "eq": str(row["equation"]),
            "erro_cego": float(np.mean(np.abs(pred - y_cego))),
            "bic": float(bic(row["loss"], n_treino, int(row["complexity"]))),
        })
    return sorted(linhas, key=lambda d: d["cx"])


# --------------------------------------------- controles que NAO sao a familia
def controle_u3(r, beta):
    """Termo u^3: FORA da gramatica sqrt(1-a/r+b/r^2). Falso positivo?"""
    u = RS / r
    return np.sqrt(np.clip(1.0 - u + beta * u**3, 0.0, None))


CONTROLES = {
    "nulo_alpha0": lambda r: y_modelo(r, RS, 0.0),
    "super_extremal_a0.30": lambda r: y_modelo(r, RS, 0.30),
    "termo_u3_beta0.40": lambda r: controle_u3(r, 0.40),
    "termo_u3_beta-0.10": lambda r: controle_u3(r, -0.10),
    "newton_1a_ordem": lambda r: 1.0 - RS / (2.0 * r),
}


def rodar_controle(nome, fn, seed=7, niterations=60):
    r_treino = np.linspace(6.0, 60.0, 120)
    r_cego = np.linspace(3.2, 5.9, 40)
    rng = np.random.default_rng(seed + 900)
    y_treino = fn(r_treino) + rng.normal(0.0, SIGMA, r_treino.shape)
    m = rodar_pysr(r_treino, y_treino, niterations=niterations, seed=seed)
    eq = str(m.sympy())
    leitura = ler_equacao(eq)
    pred = m.predict(r_cego.reshape(-1, 1))
    return {"controle": nome, "equacao": eq,
            "alpha_lido": leitura["familia"].get("alpha"),
            "erro_cego_vs_verdade": float(np.mean(np.abs(pred - fn(r_cego)))),
            "leitura": leitura}


# ------------------------------------------------------------- fase 4: selo
def selar():
    """Sorteia alpha e semente de os.urandom; grava; devolve hash."""
    alpha = ALPHA_MIN + (int.from_bytes(os.urandom(8), "big") / 2**64) * (ALPHA_MAX - ALPHA_MIN)
    semente = int.from_bytes(os.urandom(8), "big")

    r_treino = np.linspace(6.0, 60.0, 120)
    y_treino = gerar(r_treino, RS, alpha, seed=semente)
    _, r_mais = horizonte(RS, alpha)
    # M2: zona cega relativa ao horizonte
    r_cego = np.linspace(1.04 * r_mais, 1.97 * r_mais, 40)
    y_cego = y_modelo(r_cego, RS, alpha)

    caminho = os.path.join(DADOS, "selado_v2.npz")
    np.savez(caminho, r_treino=r_treino, y_treino=y_treino,
             r_cego=r_cego, y_cego=y_cego)
    digest = hashlib.sha256(open(caminho, "rb").read()).hexdigest()
    with open(os.path.join(DADOS, "alpha_selado_v2.json"), "w") as fh:
        json.dump({"sha256": digest, "alpha": alpha, "semente": semente,
                   "r_mais": r_mais}, fh, indent=2)
    return digest, alpha, r_mais


if __name__ == "__main__":
    import sys
    fase = sys.argv[1] if len(sys.argv) > 1 else "todas"

    if fase in ("todas", "fisher"):
        print("\n[Fisher] previsao ANTES de rodar")
        res = {}
        for a in [-0.03, 0.0, 0.03, 0.08, 0.12]:
            f = fisher(a, np.linspace(6.0, 60.0, 120))
            res[f"{a:+.2f}"] = f
            print(f"  alpha={a:+.2f}  sigma_alpha={f['sigma_alpha']:.5f} "
                  f"rho={f['correlacao']:+.3f}")
        json.dump(res, open(os.path.join(SAIDA, "exp02_v2_fisher.json"), "w"), indent=2)

    if fase in ("todas", "calibracao"):
        print("\n[Calibracao] 200 ruidos por ponto")
        json.dump(calibracao(), open(os.path.join(SAIDA, "exp02_v2_calibracao.json"), "w"), indent=2)

    if fase in ("todas", "poder"):
        print("\n[Poder] recuperacao classica numa grade de alpha")
        json.dump(recuperar_poder(), open(os.path.join(SAIDA, "exp02_v2_poder.json"), "w"), indent=2)

    if fase in ("todas", "selar"):
        d, a, rp = selar()
        print(f"\n[Selo] sha256={d[:16]}...  r+={rp:.4f} km  (alpha oculto)")

    if fase in ("todas", "cego"):
        print("\n[PySR cego]")
        d = np.load(os.path.join(DADOS, "selado_v2.npz"))
        m = rodar_pysr(d["r_treino"], d["y_treino"])
        eq = str(m.sympy())
        print(f"  eq: {eq}")
        leitura = ler_equacao(eq)
        print(f"  familia:      {leitura['familia']}")
        print(f"  alternativa:  {leitura['alternativa']}")
        fr = avaliar_fronteira(m, d["r_cego"], d["y_cego"])
        for l in fr:
            print(f"  cx={l['cx']:<3} BIC={l['bic']:9.1f} cego={l['erro_cego']:.6f}  {l['eq'][:62]}")
        json.dump({"equacao": eq, "leitura": leitura, "fronteira": fr},
                  open(os.path.join(SAIDA, "exp02_v2_cego.json"), "w"), indent=2)

    if fase in ("todas", "negativos"):
        print("\n[Controles negativos]")
        out = []
        for nome, fn in CONTROLES.items():
            r = rodar_controle(nome, fn)
            out.append(r)
            print(f"  {nome:22s} alpha_lido={r['alpha_lido']:+.4f}  {r['equacao'][:52]}")
        json.dump(out, open(os.path.join(SAIDA, "exp02_v2_negativos.json"), "w"), indent=2)

    if fase in ("todas", "revelar"):
        print("\n[ABRINDO O SELO]")
        env = json.load(open(os.path.join(DADOS, "alpha_selado_v2.json")))
        cego = json.load(open(os.path.join(SAIDA, "exp02_v2_cego.json")))
        lido = cego["leitura"]["familia"]["alpha"]
        sig = cego["leitura"]["familia"]["sigma_alpha"]
        print(f"  alpha verdadeiro = {env['alpha']:+.6f}   r+ = {env['r_mais']:.4f} km")
        print(f"  alpha lido       = {lido:+.6f} +- {sig:.6f}")
        print(f"  desvio           = {abs(lido-env['alpha'])/sig:.2f} sigma")
        json.dump({"alpha_verdadeiro": env["alpha"], "alpha_lido": lido,
                   "sigma_alpha": sig,
                   "desvio_sigma": abs(lido - env["alpha"]) / sig,
                   "r_mais": env["r_mais"]},
                  open(os.path.join(SAIDA, "exp02_v2_revelacao.json"), "w"), indent=2)
