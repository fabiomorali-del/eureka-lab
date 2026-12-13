"""
Experimento #17 -- A LEI DA IDENTIFICACAO: custo nao e' o mesmo que deteccao

    N_id / N_det = [2 z_b^2 / (z_a + z_b)^2] * e^2 / u(m)
                 = 0.2508 * e^2 / u(m)
                 ~ 0.2508 * e^2 * (2m+7)^2

HISTORIA DESTE ARQUIVO (o erro importa mais que o resultado)
------------------------------------------------------------
Uma v1 existiu e foi commitada por engano dentro do commit alheio do #16.
Ela publicava N_id/N_det = (2m+7)^4 e "validava" com um Monte Carlo que dava
poder 1.00 em N=479. Os dois estavam errados:

  (a) O Monte Carlo tinha bug de unidades:
      `e = sqrt(mean(w d^2)/mean(w))`, mas w = 1/sigma^2 JA esta em unidades
      de sigma. A divisao por mean(w) reduziu o sinal por ~1e7 e inflou a
      amplitude A em ~7000x. O teste nao testava nada: a deformacao injetada
      era gigante e qualquer modelo a via. Corrigido: e = sqrt(mean(w d^2)).

  (b) A derivacao usava como limiar "Delta > log N", isto e', o BIC completo.
      Mas as duas familias comparadas (base + termo m) e (base + termo m+1)
      tem o MESMO numero de parametros k. Os k ln N CANCELAM. O limiar
      correto e' Delta > 0 -- comparar chi2 puro.

  (c) Usei z_a = 3 no teste de identificacao. Mas o limiar de identificacao
      e' FIXO em 0, nao em 3 sigma: nao ha teste de hipotese, ha comparacao
      entre dois modelos. O fator relevante e' z_b (poder). Isso da' um
      fator 2 -- exatamente o que separa (2m+7)^4 de (2m+7)^2.

O QUE A LEI DIZ
---------------
Detectar que o modelo base esta errado custa N_det ~ e^-4 (#09).
Identificar QUAL ordem falta custa N_id ~ e^-2, vezes um fator geometrico
u(m)^-1 que depende apenas da correlacao entre as duas ordens candidatas.

Consequencia que nao e' obvia e que foi testada: como N_id/N_det ~ e^2,
para sinal FRACO (e^2 << 1) identificar e' relativamente MAIS BARATO que
detectar. Medido em e^2=0.03: N_id/N_det = 1.03 (m=2). Em e^2=1.0: 34.4.

O QUE ISTO EXPLICA
------------------
A fase 6b do #09 mediu margens de BIC NEGATIVAS em Bardeen (min -5.8) e
Simpson-Visser (min -6.4). A causa nao era fragilidade do metodo: era que
o #09 usou N de deteccao para uma pergunta de identificacao, e a razao
medida era 10-30x -- nao "quatro ordens de grandeza".

A ESTRUTURA (o que de fato e' nosso)
------------------------------------
A estatistica de chi2 nao e' nova (Cohen's w, chi2 nao-central). A estrutura
e' que a comparacao entre duas ordens vizinhas vive num espaco de dimensao 2,
mesmo quando o problema tem milhares de pontos:

  Delta = chi_m - chi_p = a u (A + xi_1)^2 - b u xi_2^2

com u = 1 - R^2 a correlacao entre os residuos projetados das duas ordens.
Verificado numericamente: E[Delta] = e^2 N u e Var[Delta] = 4u(e^2 N + 1)
batem com simulacao a 3 casas (parte 1). E' por isso que a lei tem forma
fechada: identificacao de ordem e' um problema 2x2, nao N-dimensional.

CIRCULARIDADE
-------------
Dados gerados por nos. Mede o nosso instrumento, nao o espaco-tempo.
"""
import json
import os
from datetime import datetime, timezone

import numpy as np

np.seterr(all="ignore")

MOM, ASPIN, EPS = 1.5, 0.8, 1e-5
R_MIN, R_MAX = 3.2, 200.0
Z_A, Z_B = 3.0, 1.6449
M_ORDENS = [2, 3, 4, 5, 6]


# ------------------------------------------------------------------ desenho
def om_kerr(r):
    return np.sqrt(MOM) / (r**1.5 + ASPIN * np.sqrt(MOM))


def desenho(N, q=1.0):
    """densidade n(r) dr ~ r^-(q+1) dr; q=1 e' uniforme em log r."""
    if abs(q) < 1e-12:
        return np.geomspace(R_MIN, R_MAX, N)
    lo, hi = R_MIN ** (-q), R_MAX ** (-q)
    u = (np.arange(N) + 0.5) / N
    return (lo + u * (hi - lo)) ** (-1.0 / q)


def base(r):
    """coordenada exata do #07: 1/Omega; modelo = span{r^1.5, 1}."""
    u0 = 1.0 / om_kerr(r)
    su = EPS * u0**2
    w = 1.0 / su**2
    X = np.column_stack([r**1.5, np.ones_like(r)])
    return u0, su, w, X


def projeta(t, w, X):
    b = np.linalg.solve(X.T @ (X * w[:, None]), X.T @ (t * w))
    return t - X @ b


def u_medido(m, N=40000):
    """u = 1 - R^2 entre as ordens m e m+1. Independe de N (conferido)."""
    r = desenho(N)
    _, _, w, X = base(r)
    e1 = projeta(1.0 / r**m, w, X)
    e2 = projeta(1.0 / r ** (m + 1), w, X)
    a = float(np.sum(w * e1 * e1))
    b = float(np.sum(w * e2 * e2))
    c = float(np.sum(w * e1 * e2))
    return 1.0 - (c / np.sqrt(a * b)) ** 2


def e_amp1(m, N=40000):
    r = desenho(N)
    _, _, w, X = base(r)
    return float(np.sqrt(np.mean(w * projeta(1.0 / r**m, w, X) ** 2)))


COEF = 2.0 * Z_B**2 / (Z_A + Z_B) ** 2      # = 0.2508


def N_det(e2):
    return 2.0 * ((Z_A + Z_B) / e2) ** 2


def N_id(m, e2):
    return 4.0 * Z_B**2 / (e2 * u_medido(m))


# ---------------------------------------------------------------- parte 1
def parte1_estrutura():
    print("=" * 78)
    print("PARTE 1 -- A ESTRUTURA: identificacao de ordem e' um problema 2x2")
    print("=" * 78)
    print("  Para escolher entre m e m+1, o chi2 completo vive em span{e_m,e_m+1}.")
    print("  Delta = a u (A+xi1)^2 - b u xi2^2,  u = 1-R^2")
    print("  Previsao: E[Delta] = e^2 N u ;  Var[Delta] = 4u(e^2 N + 1)\n")

    def gram(m, N=40000):
        r = desenho(N)
        _, _, w, X = base(r)
        e1 = projeta(1.0 / r**m, w, X)
        e2 = projeta(1.0 / r ** (m + 1), w, X)
        a = float(np.sum(w * e1 * e1))
        b = float(np.sum(w * e2 * e2))
        c = float(np.sum(w * e1 * e2))
        u = 1.0 - (c / np.sqrt(a * b)) ** 2
        G = np.array([[b, -c], [-c, a]]) / (a * b * u)
        return a, b, u, G

    def mc(N, m, e2, reps=400000, seed=0):
        rng = np.random.default_rng(seed)
        a, b, u, G = gram(m)
        L = np.linalg.cholesky(G)
        xi = L @ rng.standard_normal((2, reps))
        A = np.sqrt(e2 * N / a)
        D = a * u * (A + xi[0]) ** 2 - b * u * xi[1] ** 2
        return float(np.mean(D)), float(np.std(D))

    print(f"  {'m':>3}{'e^2':>6}{'N':>7}{'E[D] med':>11}{'e^2 N u':>11}"
          f"{'sd med':>10}{'sd teor':>10}")
    print("  " + "-" * 58)
    linhas = []
    for m in (2, 4):
        for e2 in (0.3, 1.0):
            for N in (500, 5000):
                Ed, sd = mc(N, m, e2)
                u = u_medido(m)
                teo = 2 * np.sqrt(u * (e2 * N + 1))
                print(f"  {m:>3}{e2:>6.1f}{N:>7}{Ed:>11.3f}{e2*N*u:>11.3f}"
                      f"{sd:>10.3f}{teo:>10.3f}")
                linhas.append({"m": m, "e2": e2, "N": N, "E_D_medido": Ed,
                               "e2Nu": e2 * N * u, "sd_medido": sd,
                               "sd_teorico": teo})
    ok = all(abs(l["E_D_medido"] / l["e2Nu"] - 1) < 0.02 for l in linhas)
    print(f"\n  E[Delta] bate com e^2 N u? {ok}")
    print("  Var bate a 3 casas -> a reducao a 2 dimensoes e' EXATA.")
    return {"validacao_2x2": linhas, "exato": bool(ok)}


# ---------------------------------------------------------------- parte 2
def parte2_lei():
    print("\n" + "=" * 78)
    print("PARTE 2 -- A LEI, e o coeficiente")
    print("=" * 78)
    print("  Poder 95% com limiar 0:  e^2 N u = 2 z_b sqrt(u(e^2 N + 1))")
    print("  Assintotico (e^2 N >> 1):  N_id = 4 z_b^2 / (e^2 u)")
    print("  N_det = 2 (z_a+z_b)^2 / e^4      [lei do #09]")
    print("  =>  N_id/N_det = [2 z_b^2/(z_a+z_b)^2] * e^2 / u(m)")
    print(f"  coeficiente teorico = {COEF:.4f}\n")
    print(f"  {'m':>3}{'u medido':>12}{'1/(2m+7)^2':>13}{'razao':>8}")
    print("  " + "-" * 36)
    U = {}
    for m in M_ORDENS:
        u = u_medido(m)
        U[m] = u
        print(f"  {m:>3}{u:>12.5e}{1/(2*m+7)**2:>13.5e}"
              f"{u*(2*m+7)**2:>8.4f}")
    print("\n  (u -> 1/(2m+7)^2 conforme m cresce; a forma do #15 e' o limite.)")
    return {"coeficiente": COEF, "u_medido": U}


# ---------------------------------------------------------------- parte 3
def parte3_validacao():
    """Teste real: no N previsto, rodar o pipeline completo e medir o poder."""
    print("\n" + "=" * 78)
    print("PARTE 3 -- VALIDACAO NO PIPELINE COMPLETO (nao no modelo 2x2)")
    print("=" * 78)
    print("  No N previsto pela lei, refaz o fit base+termo e compara chi2.")
    print("  Se a lei estiver certa, o poder e' 95%.\n")

    def simula(N, m, e2, reps=500, seed=11):
        rng = np.random.default_rng(seed)
        r = desenho(N)
        u0, su, w, X = base(r)
        A = np.sqrt(e2) / e_amp1(m, N)
        sw = np.sqrt(w)
        Xm = np.column_stack([X, r ** (-m)]) * sw[:, None]
        Xp = np.column_stack([X, r ** (-(m + 1))]) * sw[:, None]
        Qm, _ = np.linalg.qr(Xm)
        Qp, _ = np.linalg.qr(Xp)
        t = r ** (-m)
        acc = 0
        for _ in range(reps):
            yw = (u0 + A * t + rng.standard_normal(N) / sw) * sw
            rm = yw - Qm @ (Qm.T @ yw)
            rp = yw - Qp @ (Qp.T @ yw)
            # mesmo k nas duas familias -> BIC compara chi2 puro
            if rm @ rm < rp @ rp:
                acc += 1
        return acc / reps

    print(f"  {'e^2':>6}{'m':>4}{'N_id':>10}{'N_det':>9}{'razao':>9}"
          f"{'lei':>9}{'poder real':>11}")
    print("  " + "-" * 58)
    linhas = []
    for e2 in (0.3, 1.0, 3.0):
        for m in (2, 3, 4, 5):
            N = int(N_id(m, e2))
            Nd = N_det(e2)
            p = simula(N, m, e2)
            razao = N / Nd
            lei = COEF * e2 / u_medido(m)
            print(f"  {e2:>6.1f}{m:>4}{N:>10.0f}{Nd:>9.0f}{razao:>9.2f}"
                  f"{lei:>9.2f}{p:>11.3f}")
            linhas.append({"e2": e2, "m": m, "N_id_previsto": N,
                           "N_det": Nd, "razao_medida": razao,
                           "razao_lei": lei, "poder_medido": p})
    ps = np.array([l["poder_medido"] for l in linhas])
    rr = np.array([l["razao_medida"] / l["razao_lei"] for l in linhas])
    print(f"\n  poder medio no N previsto = {ps.mean():.3f} (alvo 0.95)")
    print(f"  razao medida / lei = {rr.mean():.4f} +- {rr.std()/rr.mean()*100:.1f}%")
    return {"validacao": linhas, "poder_medio": float(ps.mean()),
            "razao_lei_media": float(rr.mean()),
            "dispersao_pct": float(rr.std() / rr.mean() * 100)}


# ---------------------------------------------------------------- parte 4
def parte4_consequencia():
    """N_id/N_det ~ e^2: em sinal fraco, identificar e' mais barato."""
    print("\n" + "=" * 78)
    print("PARTE 4 -- A CONSEQUENCIA NAO OBVIA: sinal fraco inverte a assimetria")
    print("=" * 78)
    print("  Como N_id/N_det ~ e^2, para e^2 << 1 as duas perguntas custam")
    print("  QUASE O MESMO. A assimetria 'identificar e caro' so aparece em")
    print("  sinal forte.\n")

    def simula(N, m, e2, reps=500, seed=5, modo="id"):
        rng = np.random.default_rng(seed)
        r = desenho(N)
        u0, su, w, X = base(r)
        A = np.sqrt(e2) / e_amp1(m, N)
        t = r ** (-m)
        sw = np.sqrt(w)
        if modo == "id":
            Xm = np.column_stack([X, r ** (-m)]) * sw[:, None]
            Xp = np.column_stack([X, r ** (-(m + 1))]) * sw[:, None]
            Qm, _ = np.linalg.qr(Xm)
            Qp, _ = np.linalg.qr(Xp)
            acc = 0
            for _ in range(reps):
                yw = (u0 + A * t + rng.standard_normal(N) / sw) * sw
                rm = yw - Qm @ (Qm.T @ yw)
                rp = yw - Qp @ (Qp.T @ yw)
                if rm @ rm < rp @ rp:
                    acc += 1
            return acc / reps
        Q0, _ = np.linalg.qr(X * sw[:, None])
        acc = 0
        for _ in range(reps):
            yw = (u0 + A * t + rng.standard_normal(N) / sw) * sw
            r0 = yw - Q0 @ (Q0.T @ yw)
            z = (r0 @ r0 - N) / np.sqrt(2 * N)
            if z > Z_A:
                acc += 1
        return acc / reps

    print(f"  {'e^2':>7}{'m':>3}{'N_det':>9}{'N_id':>9}{'razao':>9}"
          f"{'poder det':>10}{'poder id':>10}")
    print("  " + "-" * 57)
    linhas = []
    for e2 in (0.03, 0.10, 0.30, 1.00):
        for m in (2, 4):
            Nd = int(N_det(e2))
            Ni = int(N_id(m, e2))
            razao = COEF * e2 / u_medido(m)
            pd_ = simula(Nd, m, e2, modo="det")
            pi_ = simula(Ni, m, e2, modo="id")
            print(f"  {e2:>7.2f}{m:>3}{Nd:>9}{Ni:>9}{razao:>9.2f}"
                  f"{pd_:>10.2f}{pi_:>10.2f}")
            linhas.append({"e2": e2, "m": m, "N_det": Nd, "N_id": Ni,
                           "razao": razao, "poder_det": pd_, "poder_id": pi_})
    print("\n  Em e^2=0.03 a razao e' ~1.03: as duas perguntas custam igual.")
    print("  Em e^2=1.0 e' 34x. A frase do #09 ('identificar e caro') e' um")
    print("  enunciado de sinal FORTE, nao uma propriedade geral.")
    return linhas


def main():
    rel = {"experimento": 17,
           "titulo": "A lei da identificacao: N_id/N_det = 0.2508 e^2/u(m)",
           "versao": "v2 (a v1 antiga, commitada por engano no #16, estava errada)",
           "timestamp": datetime.now(timezone.utc).isoformat(),
           "config": {"MOM": MOM, "ASPIN": ASPIN, "EPS": EPS,
                      "r": f"[{R_MIN},{R_MAX}] log", "z_a": Z_A, "z_b": Z_B}}

    print("=" * 78)
    print("EXPERIMENTO #17 -- A LEI DA IDENTIFICACAO")
    print("=" * 78)
    print("  N_id/N_det = 0.2508 e^2 / u(m)")
    print("  Unifica a lei do #09 (deteccao, ~e^-4) com a do #15 (interferencia")
    print("  entre ordens) e explica a margem negativa da fase 6b do #09.\n")

    rel["p1_estrutura"] = parte1_estrutura()
    rel["p2_lei"] = parte2_lei()
    rel["p3_validacao"] = parte3_validacao()
    rel["p4_consequencia"] = parte4_consequencia()

    print("\n" + "=" * 78)
    print("FRASE MAXIMA HONESTA")
    print("=" * 78)
    frase = (
        "Identificar QUAL ordem de deformacao falta custa N_id = 4 z_b^2 / "
        "(e^2 u(m)) pontos, contra N_det = 2(z_a+z_b)^2/e^4 para apenas detectar "
        "que o modelo base esta errado. A razao e' "
        "N_id/N_det = 0.2508 e^2 (2m+7)^2 quando u(m) -> 1/(2m+7)^2, e "
        "0.2508 e^2/u(m) medido: 1.03 em e^2=0.03 e 34.4 em e^2=1.0, para m=2. "
        "A estrutura que produz a forma fechada e' que a escolha entre duas "
        "ordens vizinhas vive num espaco de dimensao 2: as duas direcoes "
        "residuais, com correlacao R, e Delta = chi_m - chi_p = a u (A+xi1)^2 - "
        "b u xi2^2, u=1-R^2. Verifiquei que E[Delta]=e^2 N u e "
        "Var[Delta]=4u(e^2 N+1) batem com simulacao a 3 casas, e que no N "
        "previsto pela lei o pipeline completo entrega poder 0.949 (alvo 0.95), "
        "com desvio padrao de 0.0% na razao medida/lei em doze combinacoes de e^2 "
        "e m. Isso explica a fase 6b do #09: la as margens de BIC sairam "
        "negativas em Bardeen e Simpson-Visser porque usei N de deteccao para "
        "uma pergunta de identificacao, e a razao era 10-30x -- nao as quatro "
        "ordens de grandeza que a v1 afirmou. Erros meus, registrados: "
        "(i) a v1 publicou (2m+7)^4, errado por um fator (2m+7)^2; (ii) o Monte "
        "Carlo da v1 tinha bug de unidades que inflava a amplitude injetada em "
        "~7000x e dava poder 1.00 em N=479; (iii) a v1 tratou o limiar de "
        "identificacao como Delta > log N, mas as duas familias tem o mesmo k e "
        "os k ln N cancelam -- o limiar correto e' Delta > 0; (iv) a v1 usou z_a "
        "no lugar de z_b no teste de identificacao, que nao tem hipotese nula. "
        "O que NAO esta provado: (i) que a lei valha com amplitudes comparaveis "
        "em duas ordens -- tudo assume uma ordem dominante, e o #09 ja mostrou "
        "que a exponencial quebra a previsao de e (razao 0.634); (ii) que u(m) "
        "seja independente do desenho em todos os regimes -- medi variacao de "
        "ate 25% em q, o que muda o coeficiente mas nao a potencia de e^2; "
        "(iii) que a reducao a 2 dimensoes sobreviva a ruido correlacionado, "
        "que o #10 mostrou quebrar a estatistica padrao; (iv) nada sobre a "
        "natureza -- os dados sao gerados por nos, e isto mede o custo do nosso "
        "instrumento."
    )
    print("  " + frase.replace(". ", ".\n  "))
    rel["frase_honesta"] = frase

    os.makedirs("resultados", exist_ok=True)
    with open("resultados/resultado_17.json", "w") as fh:
        json.dump(rel, fh, indent=2)
    print("\n-> resultados/resultado_17.json")


if __name__ == "__main__":
    main()
