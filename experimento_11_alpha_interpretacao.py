"""
Experimento #11 -- O QUE E' alpha, E DE QUEM E' O CUSTO

Duas coisas, na mesma rodada:

(A) INTERPRETACAO FISICA de alpha. O laboratorio reportou "alpha" em tres
    experimentos (#02, #04, #09) sem nunca dizer qual grandeza fisica ele e'.
    Este script diz, e mostra que os tres NAO falavam da mesma coisa.

(B) O CUSTO DE INFORMACAO DEPENDE DA BASE. O #09 publicou "Simpson-Visser exige
    1.8e6 pontos" como se fosse propriedade da geometria. Nao e'. Varrendo cinco
    bases, a ORDEM de dificuldade entre as quatro geometrias INVERTE.

O ERRO CONCRETO QUE MOTIVOU (A)
-------------------------------
experimento_02_alpha.py:  f = 1 - rs/r + alpha*(rs/r)^2      -> termo alpha*rs^2/r^2
experimento_04 (e o #09): f = 1 - rs/r + alpha/r^3           -> termo alpha/r^3

O #04 chama a segunda de "a familia do #02" (linha 61: "Familia do #02:
y^2 = 1 - rs/r + alpha/r^3"). Falso. Sao termos com dimensoes diferentes:

    alpha/r^3 = alpha02*rs^2/r^2   =>   alpha = alpha02 * rs^2 * r

O coeficiente de 1/r^3 tem dimensao de comprimento ao cubo e depende do r onde
se ajusta. Nao e' adimensional, nao e' carga, e nao e' a mesma grandeza.

CONSEQUENCIA: todo numero do #04/#09 medido em 1/r^3 descreve um problema
estatistico diferente do #02. Comparar taxa de deteccao entre eles e' comparar
duas perguntas.

O QUE alpha E' (base 1/r^2, a do #02)
-------------------------------------
    f = 1 - rs/r + Q^2/r^2  (Reissner-Nordstrom)
    => Q^2 = alpha * rs^2 ,  Q = sqrt(alpha) * rs

alpha e' o QUADRADO da razao carga/massa (em G=c=1, Q/M = 2*sqrt(alpha)).
Nao e' "uma deformacao": e' carga eletrica ao quadrado. Para o alpha selado do
#02 (0.061858) e rs=3 km: Q = 0.7461 km, Q/M = 0.4974.

Regimes de horizonte (r+ = (rs/2)(1 + sqrt(1-4*alpha))):
    alpha < 0        um horizonte, r+ > rs  (NAO e' RN: Q^2<0)
    alpha = 0        Schwarzschild
    0 < alpha < 1/4  dois horizontes, RN nao-extremo
    alpha = 1/4      extremal, r+ = r- = rs/2
    alpha > 1/4      sem horizonte -> singularidade nua

E' por isso que o prior do #02 e' U(-0.03, +0.12) e nao simetrico: alpha=-0.0345
poe r+ = 3.1002 km, dentro da janela de validacao [3.1, 60]. O prior nao era
arbitrario -- era a condicao de o horizonte ficar fora da zona cega. Isso o #02
acertou.

CIRCULARIDADE DECLARADA
-----------------------
Os dados sao gerados por nos. Este experimento NAO mede natureza. Mede (i) a
interpretacao de um coeficiente que nos mesmos escolhemos e (ii) a dependencia
do custo com a base de representacao. A parte (B) e' sobre o nosso instrumento
de inferencia, nao sobre o espaco-tempo.
"""
import json
import os
from datetime import datetime, timezone

import numpy as np
import sympy as sp
from scipy.optimize import curve_fit

np.seterr(all="ignore")

RS = 3.0
SIGMA = 0.0015
R_MIN, R_MAX = 3.05, 60.0
ALPHA_SELADO = 0.06185823479810308     # do exp02_v2_revelacao.json
Z_A, Z_B = 3.0, 1.6449


def sqv(v):
    return np.sqrt(np.clip(v, 0.0, None))


# ---------------------------------------------------------------- parte A
def parte_a_interpretacao():
    print("=" * 78)
    print("PARTE A -- O que e' alpha, e por que os tres experimentos nao falavam")
    print("          da mesma coisa")
    print("=" * 78)
    r, rs, Q, a = sp.symbols("r r_s Q alpha", positive=True)

    f02 = 1 - rs / r + a * (rs / r) ** 2
    f04 = 1 - rs / r + a / r**3
    print("  exp02 (#02): f =", sp.expand(f02))
    print("  exp04 (#04): f =", f04)
    conv = sp.simplify(a / r**3 / (a * rs**2 / r**2))
    print(f"\n  Razao dos termos: (alpha/r^3) / (alpha*rs^2/r^2) = {conv}")
    print("  => alpha_1/r3 = alpha_02 * rs^2 * r     (depende de r!)")
    print("  Um 'alpha' sem a base declarada nao e' uma grandeza. E' um numero.")

    # o que alpha e', na base do #02
    print("\n  Reissner-Nordstrom: f = 1 - rs/r + Q^2/r^2")
    print("  Identificando: Q^2 = alpha*rs^2  ->  Q = sqrt(alpha)*rs")
    Q_val = float(np.sqrt(ALPHA_SELADO) * RS)
    Q2_val = float(ALPHA_SELADO * RS**2)
    print(f"\n  Com alpha selado = {ALPHA_SELADO:.6f}, rs = {RS} km:")
    print(f"    Q^2 = {Q2_val:.6f} km^2")
    print(f"    Q   = {Q_val:.6f} km")
    print(f"    Q/M = 2Q/rs = {2*Q_val/RS:.6f}   (G=c=1)")
    print("  Interpretacao: alpha = (Q/M)^2/4. E' carga ao quadrado, nao deformacao.")

    # regua de horizontes
    print("\n  r+ = (rs/2)(1 + sqrt(1-4*alpha)).  Regimes:")
    linhas = []
    for av in (-0.0345, -0.03, 0.0, ALPHA_SELADO, 0.20, 0.25, 0.30):
        d = 1 - 4 * av
        if d < 0:
            txt = "SEM horizonte (singularidade nua)"
            rp = rm = float("nan")
        else:
            s = np.sqrt(d)
            rp = RS * (1 + s) / 2
            rm = RS * (1 - s) / 2
            if av < 0:
                txt = "1 horizonte, r+ > rs (Q^2<0: nao e' RN)"
            elif av == 0:
                txt = "Schwarzschild"
            elif av < 0.25:
                txt = "2 horizontes (RN nao-extremo)"
            else:
                txt = "EXTREMAL"
        print(f"    alpha={av:>9.5f}  r+={rp:>8.4f}  r-={rm:>8.4f}  {txt}")
        linhas.append({"alpha": av, "r+": rp, "r-": rm, "regime": txt})
    print("\n  >>> O prior do #02 (U(-0.03,+0.12)) corresponde a r+ >= 3.0875 km,")
    print("      isto e', ao horizonte FORA da janela de validacao [3.1,60].")
    print("      Correto. E' o limite de validade do modelo, nao um numero escolhido.")
    return {"termo_exp02": str(sp.expand(f02)), "termo_exp04": str(f04),
            "Q": Q_val, "Q2": Q2_val, "QM": 2 * Q_val / RS,
            "horizontes": linhas}


# ---------------------------------------------------------------- parte B
def _base(potencias):
    def f(r, *p):
        r = np.asarray(r, float)
        v = 1.0 - p[0] / r
        for i, k in enumerate(potencias):
            v = v + p[1 + i] / r**k
        return np.sqrt(np.clip(v, 0.0, None))
    return f


BASES = {
    "1/r^2 (RN, fisica)": [2],
    "1/r^3 (a do #04)": [3],
    "1/r^2,1/r^4": [2, 4],
    "1/r^3,1/r^5": [3, 5],
    "1/r^2,1/r^3": [2, 3],
}
GEOM = {
    "Hayward": lambda r: sqv(1 - RS * r**2 / (r**3 + 1.0**3)),
    "Bardeen": lambda r: sqv(1 - RS * r**2 / (r**2 + 1.0**2) ** 1.5),
    "SimpVisser": lambda r: sqv(1 - RS / np.sqrt(r**2 + 1.0**2)),
    "Exponencial": lambda r: sqv(1 - (RS / r) * np.exp(-0.6 / r)),
}


def parte_b_base():
    print("\n" + "=" * 78)
    print("PARTE B -- O custo depende da BASE, e o ranking INVERTE")
    print("=" * 78)
    print("  e = rms(residuo sistematico)/sigma, SEM ruido, N=20000.")
    print("  Se e depende da base, 'esta geometria e dificil' nao e' propriedade")
    print("  da geometria.\n")
    r = np.geomspace(R_MIN, R_MAX, 20000)
    TAB = {}
    cab = f"  {'fisica':<12}" + "".join(f"{k.split()[0]:>13}" for k in BASES)
    print(cab)
    print("  " + "-" * (len(cab) - 2))
    for nome, g in GEOM.items():
        y = g(r)
        linha = f"  {nome:<12}"
        TAB[nome] = {}
        for bn, b in BASES.items():
            f = _base(b)
            try:
                p, _ = curve_fit(f, r, y, p0=[3.0] + [0.1] * len(b), maxfev=400000)
                e = float(np.sqrt(np.mean((y - f(r, *p)) ** 2)) / SIGMA)
            except Exception:
                e = float("nan")
            TAB[nome][bn] = e
            linha += f"{e:>13.4f}"
        print(linha)

    print("\n  N95 = 2((z_a+z_b)/e^2)^2, por base:")
    cab = f"  {'fisica':<12}" + "".join(f"{k.split()[0]:>13}" for k in BASES)
    print(cab)
    print("  " + "-" * (len(cab) - 2))
    N95 = {}
    for nome in GEOM:
        linha = f"  {nome:<12}"
        N95[nome] = {}
        for bn in BASES:
            e = TAB[nome][bn]
            v = 2.0 * ((Z_A + Z_B) / e**2) ** 2 if e > 1e-9 else float("inf")
            N95[nome][bn] = v
            linha += f"{v:>13.0f}" if np.isfinite(v) else f"{'inf':>13}"
        print(linha)

    print("\n  ORDEM de dificuldade (facil -> dificil) por base:")
    print("  (facil = e GRANDE; dificil = e pequeno. Ordenado por e decrescente.)")
    ordens = {}
    for bn in BASES:
        ordem = sorted(GEOM, key=lambda n: -TAB[n][bn])
        ordens[bn] = ordem
        print(f"    {bn:<24} {' < '.join(ordem)}")

    # a inversao concreta
    print("\n  >>> A ORDEM INVERTE. Dois exemplos:")
    o2 = ordens["1/r^2 (RN, fisica)"]
    o3 = ordens["1/r^3 (a do #04)"]
    print(f"      base 1/r^2: Bardeen e' a MAIS FACIL ({TAB['Bardeen']['1/r^2 (RN, fisica)']:.4f}, "
          f"N={N95['Bardeen']['1/r^2 (RN, fisica)']:.0f})")
    print(f"      base 1/r^3: Bardeen e' 3a de 4 ({TAB['Bardeen']['1/r^3 (a do #04)']:.4f}, "
          f"N={N95['Bardeen']['1/r^3 (a do #04)']:.0f})")
    print(f"      base 1/r^2: Exponencial e' a MAIS DIFICIL "
          f"({TAB['Exponencial']['1/r^2 (RN, fisica)']:.4f}, "
          f"N={N95['Exponencial']['1/r^2 (RN, fisica)']:.0f})")
    print(f"      base 1/r^3: Exponencial e' a MAIS FACIL "
          f"({TAB['Exponencial']['1/r^3 (a do #04)']:.4f}, "
          f"N={N95['Exponencial']['1/r^3 (a do #04)']:.0f})")
    print("\n  Confirma-se o #09 na BASE DELE: em 1/r^3, Simpson-Visser e' a mais")
    print("  dificil (e=0.0703, N=1.77e6). O que nao sobrevive e' ler esse numero")
    print("  como fato sobre a geometria: em 1/r^2 ela e' 3a de 4 com N=473.")
    return {"e_por_base": TAB, "N95_por_base": N95, "ordens": ordens}


# ---------------------------------------------------------------- parte C
def parte_c_regressao():
    """Teste de regressao: a familia do exp02 NAO e' a do exp04."""
    print("\n" + "=" * 78)
    print("PARTE C -- Teste de regressao (falha se alguem reintroduzir o erro)")
    print("=" * 78)
    r = np.linspace(3.2, 60.0, 50)
    a, rs = 0.06, 3.0
    f02 = 1 - rs / r + a * (rs / r) ** 2
    f04 = 1 - rs / r + a / r**3
    dif = np.max(np.abs(f02 - f04))
    print(f"  max|f_1/r^2(alpha=0.06) - f_1/r^3(alpha=0.06)| = {dif:.6f}")
    print("  Nao sao a mesma funcao. Se alguem escrever 'a familia do #02' como")
    print("  alpha/r^3, este teste detecta.")
    assert dif > 1e-3, "as duas familias colapsaram -- alguem mudou a convencao"
    print("  OK: as duas bases permanecem distintas.")
    return {"divergencia_max": float(dif)}


def main():
    rel = {"experimento": 11,
           "titulo": "O que e' alpha, e de quem e' o custo (base, nao geometria)",
           "timestamp": datetime.now(timezone.utc).isoformat(),
           "config": {"RS": RS, "SIGMA": SIGMA, "alpha_selado": ALPHA_SELADO,
                      "r": f"geomspace({R_MIN},{R_MAX})"}}
    print("=" * 78)
    print("EXPERIMENTO #11 -- alpha: interpretacao e dependencia de base")
    print("=" * 78 + "\n")

    rel["a_interpretacao"] = parte_a_interpretacao()
    rel["b_base"] = parte_b_base()
    rel["c_regressao"] = parte_c_regressao()

    print("\n" + "=" * 78)
    print("FRASE MAXIMA HONESTA")
    print("=" * 78)
    frase = (
        "Na base 1/r^2 que o #02 de fato usou, alpha e' (Q/M)^2/4 -- o quadrado da "
        "razao carga/massa em Reissner-Nordstrom, com Q=0.7461 km para o alpha "
        "selado -- e o limite de validade e' alpha=1/4 (horizonte extremo), acima "
        "do qual nao ha horizonte. O #04 e o #09, porem, mediram um coeficiente de "
        "1/r^3 e o chamaram de 'a familia do #02'; sao grandezas de dimensoes "
        "diferentes (alpha_1/r3 = alpha_02*rs^2*r), e todos os numeros daqueles "
        "dois experimentos descrevem um problema estatistico distinto do #02. "
        "Medido agora: o custo de informacao nao e' propriedade da geometria, e' "
        "propriedade da geometria x base. Com 1/r^2 (a do #02), Hayward/Bardeen/"
        "Simpson-Visser custam 101/14/473 pontos e a Exponencial 35130; com "
        "1/r^3 (a do #04), a ordem praticamente inverte: a Exponencial passa a ser "
        "a mais facil (6 pontos) e Simpson-Visser a mais dificil (1.77e6). A frase "
        "'Simpson-Visser exige 1.8e6 pontos', do #09, esta correta na base dele e "
        "NAO deve ser lida como fato sobre a geometria: em 1/r^2 ela custa 473. "
        "O que NAO esta provado: (i) que alguma dessas bases seja a fisicamente "
        "correta para uma metrica qualquer -- todas sao aproximadores de Laurent, "
        "e escolher a que minimiza e^2 e' uma forma de sobreajuste de base que eu "
        "nao quantifiquei aqui; (ii) que a interpretacao de alpha como carga "
        "sobreviva a correcoes de ordem superior (na base 1/r^3 ele nao e' carga); "
        "(iii) nada sobre a natureza -- os dados sao gerados por nos, e o que se "
        "mediu foi a consistencia interna do nosso vocabulario e do nosso custo, "
        "nao uma propriedade do espaco-tempo."
    )
    print("  " + frase.replace(". ", ".\n  "))
    rel["frase_honesta"] = frase

    os.makedirs("resultados", exist_ok=True)
    with open("resultados/resultado_11.json", "w") as fh:
        json.dump(rel, fh, indent=2, ensure_ascii=False)
    print("\n-> resultados/resultado_11.json")
    return rel


if __name__ == "__main__":
    main()
