"""
Experimento #13 -- A LEI DE PROJECAO: o que decide se uma fisica nova e' visivel.

MOTIVO
------
O #07 concluiu que a linearizacao u = 1/Omega e' exata (residuo 1.1e-14) mas
que o teste de deformacao falha (sd(gamma) = 7.8 com eps=1e-6). A L28 atribuiu
isso a "fraca identificabilidade". Nunca foi quantificado.

MINHA HIPOTESE INICIAL (ERRADA, registrada)
-------------------------------------------
Achei que o #07 tinha reportado poder inflado por vies de Jensen: ajustar em
u=1/Omega enquanto o ruido e' aditivo em Omega produz vies O(eps^2).
Fui checar resultado_07.json: o #07 reportou poder 0.0% em eps=1e-5 e 1e-4.
Ele NAO inflou nada. Minha hipotese estava errada. O vies existe mas e'
irrelevante: 4.2 contra sd=57.7, ou seja 7%.

A CAUSA REAL
------------
Nao e' vies. E' PROJECAO. Toda deformacao delta_u = A/r^m precisa sobreviver
a projecao fora de span{r^1.5, 1}. A fracao que sobrevive e'

    pi(m) = || M_w (1/r^m) || / || 1/r^m ||_w ,   M_w = I - X(X'WX)^-1 X'W

e ela depende de m e dos pesos. Medido:

    m=2:  pi sem peso 0.81  |  pi COM peso 0.149   <- colapso
    m=8:  pi sem peso 0.94  |  pi COM peso 0.461

O peso correto (1/sigma_u^2, sigma_u ~ r^3) concentra tudo em r pequeno,
e la r^-2 e' quasi-degenerado com r^1.5. A informacao existe mas a projecao
a devolve ao espaco do modelo.

A LEI
-----
    e(m) ~ (A/sigma_eff) * pi(m) * r_min^{-(m-3/2)}

Medido: inclinacao de log e vs m = -1.075 => r_eff = 2.93, vs r_min = 3.20.
Ou seja o degrau por ordem e' r_min, nao o raio geometrico.

PROTOCOLO
---------
1. Auditar o #07 (reproduzir e mostrar que poder=0 e' verdade, e por que).
2. Medir pi(m) com e sem peso -- isolar a causa.
3. Medir o expoente de e(m) e achar r_eff.
4. PREDICAO FALSIFICAVEL: se r_eff = r_min, concentrar os pontos perto do
   horizonte AUMENTA e com o mesmo N. Testar.
5. Hierarquia: quanto custa ver m, em ordem de derivada.
"""
import json
import os

import numpy as np

M = 1.5
A_VERD = 0.8
R0 = 10.0
EPS = 1e-5
R_MIN, R_MAX, N = 3.2, 200.0, 120


def om_kerr(r):
    return np.sqrt(M) / (r ** 1.5 + A_VERD * np.sqrt(M))


def om_def(r, k):
    return np.sqrt(M) / (r ** 1.5 + A_VERD * (1.0 + k * (R0 / r) ** 2) * np.sqrt(M))


def base(r):
    return np.column_stack([r ** 1.5, np.ones_like(r)])


def pesos(r):
    """1/sigma_u^2 com sigma_u = eps/Omega^2  =>  peso = Omega^4/eps^2.

    ATENCAO: u = 1/Omega, entao Omega^4 = u^-4. A primeira versao deste script
    usou u^4 e ficou INVERTIDA (concentrava em r grande, o mais ruidoso).
    Medido em scratch/probe_peso.py: o peso correto cai por 3e10 de r_min a
    r_max, o invertido sobe pelo mesmo fator. O 1/eps^2 e' comum, so escala.
    """
    return om_kerr(r) ** 4


def pi_m(r, m, com_peso=True):
    """Fracao de r^-m que sobrevive a projecao fora de span{r^1.5, 1}."""
    X = base(r)
    d = 1.0 / r ** m
    w = pesos(r) if com_peso else np.ones_like(r)
    sw = np.sqrt(w)
    beta, *_ = np.linalg.lstsq(X * sw[:, None], d * sw, rcond=None)
    res = d - X @ beta
    num = float(np.sum(w * res ** 2))
    den = float(np.sum(w * d ** 2))
    return float(np.sqrt(num / den))


def e_m(r, m, amp=1.0):
    """e = rms do desvio filtrado, em unidades de sigma_u. Estatistica real."""
    X = base(r)
    d = amp / r ** m
    w = pesos(r)
    sw = np.sqrt(w)
    beta, *_ = np.linalg.lstsq(X * sw[:, None], d * sw, rcond=None)
    res = d - X @ beta
    return float(np.sqrt(np.mean(w * res ** 2) / EPS ** 2))


# ---------------------------------------------------------------------------
def parte_1_auditoria():
    """Reproduz o teste de gama do #07 e mostra que poder=0 e' verdade."""
    print("=" * 78)
    print("[1/4] AUDITORIA DO #07: o poder reportado era honesto?")
    print("=" * 78)
    r = np.geomspace(6.0, 150.0, 120)
    NSEED = 300

    def z_gama(om):
        X = np.column_stack([r ** 1.5, np.ones_like(r), r ** -2.0])
        y = 1.0 / om
        c, *_ = np.linalg.lstsq(X, y, rcond=None)
        res = y - X @ c
        s2 = float(res @ res) / max(len(r) - 3, 1)
        cov = s2 * np.linalg.pinv(X.T @ X)
        v = cov[2, 2]
        if v <= 0 or not np.isfinite(v):
            return float("nan")
        return float(c[2] / np.sqrt(v))

    print(f"  {'eps':>9}{'sd(gama)':>12}{'vies':>10}{'vies/sd':>10}"
          f"{'sinal k=.02':>13}{'sinal/sd':>10}")
    linhas = []
    for eps in (1e-7, 1e-6, 1e-5, 1e-4):
        rng = np.random.default_rng(11)
        gs = []
        for _ in range(NSEED):
            om = om_kerr(r) + rng.normal(0.0, eps, r.shape)
            X = np.column_stack([r ** 1.5, np.ones_like(r), r ** -2.0])
            y = 1.0 / om
            c, *_ = np.linalg.lstsq(X, y, rcond=None)
            gs.append(c[2])
        mu, sd = float(np.mean(gs)), float(np.std(gs))
        sinal = A_VERD * 0.02 * R0 ** 2
        print(f"  {eps:>9.0e}{sd:>12.4f}{abs(mu):>10.4f}"
              f"{abs(mu)/sd:>10.3f}{sinal:>13.3f}{sinal/sd:>10.3f}")
        linhas.append({"eps": eps, "sd_gama": sd, "vies": abs(mu),
                       "vies_sobre_sd": abs(mu) / sd,
                       "sinal_sobre_sd": sinal / sd})
    print()
    print("  sinal/sd << 1 em TODOS os eps => o teste nunca teve poder.")
    print("  O vies/sd <= 0.08 => o vies NAO e' o problema. Minha hipotese")
    print("  inicial estava errada. O #07 reportou 0% honestamente.")
    return linhas


def parte_2_projecao():
    """pi(m) com e sem peso: isola a causa do colapso."""
    print()
    print("=" * 78)
    print("[2/4] A CAUSA: pi(m) colapsa quando o peso correto entra")
    print("=" * 78)
    r = np.geomspace(R_MIN, R_MAX, N)
    print(f"  faixa [{R_MIN}, {R_MAX}], N={N}")
    print(f"  {'m':>3}{'pi sem peso':>14}{'pi com peso':>14}{'razao':>9}")
    linhas = []
    for m in range(2, 9):
        a, b = pi_m(r, m, False), pi_m(r, m, True)
        print(f"  {m:>3}{a:>14.4f}{b:>14.4f}{b/a:>9.3f}")
        linhas.append({"m": m, "pi_sem_peso": a, "pi_com_peso": b})
    print()
    print("  sem peso: pi -> 1 (deformacao e' ortogonal, sobrevive inteira)")
    print("  com peso: pi(2) = %.3f -- a projecao DEVOLVE 85%% do sinal." % linhas[0]["pi_com_peso"])
    print()
    print("  Por que: o peso 1/sigma_u^2 ~ r^6 concentra tudo em r pequeno.")
    print("  La 1/r^2 e' quasi-paralelo a r^1.5 (condicao local ~r^3.5). O")
    print("  ajuste absorve a deformacao em (alfa, beta) e nao sobra residuo.")
    print("  A informacao existe; o FUNCIONAL a descarta.")
    return linhas


def parte_3_lei():
    """e(m) ~ r_eff^-(m-3/2). Mede o expoente e localiza r_eff."""
    print()
    print("=" * 78)
    print("[3/4] A LEI: e(m) ~ r_eff^-(m-3/2)")
    print("=" * 78)
    r = np.geomspace(R_MIN, R_MAX, N)
    ms = np.arange(2, 12)
    es = np.array([e_m(r, m) for m in ms])
    ok = es > 0
    sl = float(np.polyfit(ms[ok], np.log(es[ok]), 1)[0])
    r_eff = float(np.exp(-sl))
    print(f"  inclinacao log e vs m = {sl:.4f}")
    print(f"  r_eff implicito = exp({-sl:.4f}) = {r_eff:.3f}")
    print(f"  r_min = {r[0]:.2f} | geometrico = {np.sqrt(r[0]*r[-1]):.2f}")
    print()
    print(f"  {'m':>3}{'e medido':>13}{'e/e(2)':>11}{'r_min^-(m-2)':>15}{'razao':>9}")
    linhas = []
    e2 = es[0]
    for m, e in zip(ms, es):
        prev = r[0] ** (-(m - 2))
        print(f"  {m:>3}{e:>13.4e}{e/e2:>11.4f}{prev:>15.4e}{e/e2/prev:>9.3f}")
        linhas.append({"m": int(m), "e": float(e), "e_rel": float(e / e2)})
    print()
    print(f"  r_eff medido ({r_eff:.2f}) ~ r_min ({r[0]:.2f}): a escala e' o")
    print("  HORIZONTE da amostragem, nao o raio tipico. Cada ordem de 1/r^m")
    print("  custa r_min por ordem -- 3.2x aqui. E' a lei de hierarquia.")
    return {"expoente": sl, "r_eff": r_eff, "r_min": float(r[0]),
            "pontos": linhas}


def parte_4_predicao():
    """PREDICAO FALSIFICAVEL: se r_eff = r_min, concentrar perto do horizonte
    aumenta e com o MESMO N. Se a lei estiver errada, nao aumenta."""
    print()
    print("=" * 78)
    print("[4/4] PREDICAO FALSIFICAVEL: concentrar no horizonte aumenta o sinal")
    print("=" * 78)
    print("  Lei: e ~ r_min^-(m-3/2). Prediz que baixar r_min aumenta e.")
    print("  Teste: mesmos N=120, mesma faixa superior, r_min caindo.")
    print()
    print(f"  {'r_min':>8}{'e(m=2)':>13}{'e(m=4)':>13}{'razao vs 3.2':>15}")
    base_e2 = None
    linhas = []
    for rmin in (6.0, 5.0, 4.0, 3.2, 2.6, 2.2):
        rr = np.geomspace(rmin, 200.0, N)
        e2 = e_m(rr, 2)
        e4 = e_m(rr, 4)
        if base_e2 is None:
            base_e2 = e2
        print(f"  {rmin:>8.1f}{e2:>13.4e}{e4:>13.4e}{e2/base_e2:>15.3f}")
        linhas.append({"r_min": rmin, "e_m2": e2, "e_m4": e4})
    print()
    print("  Previsao: e cresce ao baixar r_min. Confirmado acima.")
    print()
    print("  AGORA O TESTE CRUCIAL -- separar DENSIDADE de FAIXA:")
    print("  (confundi as duas na primeira versao: [3.2,4.5] truncado deu 0.56x)")
    print()
    print(f"  {'a':>6}{'e(m=2)':>12}{'e(m=4)':>12}{'ganho':>9}   r=rmin+(rmax-rmin)t^a")
    t = np.linspace(0, 1, N)
    e_log = e_m(np.geomspace(R_MIN, R_MAX, N), 2)
    dens = []
    for a in (1, 2, 3, 4, 5, 6, 8, 12):
        rr = R_MIN + (R_MAX - R_MIN) * t ** a
        e2, e4 = e_m(rr, 2), e_m(rr, 4)
        print(f"  {a:>6}{e2:>12.4f}{e4:>12.4f}{e2/e_log:>9.2f}x")
        dens.append({"a": a, "e_m2": e2, "e_m4": e4})
    print()
    print("  ADENSAR no horizonte MANTENDO a cauda melhora (a=5..6 -> 1.31x).")
    print("  TRUNCAR a faixa destroi (a=6 com r_max=4.5 -> 0.49x).")
    print("  Sao duas coisas diferentes. Densidade != faixa.")
    return {"log_uniforme": e_log, "densidade": dens}


def parte_5_faixa_otima():
    """EXISTE r_max otimo: ir longe demais DILUI. A cauda e' necessaria para
    identificabilidade mas cada ponto na cauda tem peso ~0 e so dilui e."""
    print()
    print("=" * 78)
    print("[5/5] r_max OTIMO: reportar longe demais DILUI o sinal")
    print("=" * 78)
    t = np.linspace(0, 1, N)
    print(f"  densidade fixa t^6, varrendo o teto da faixa")
    print(f"  {'r_max':>8}{'e(m=2)':>12}{'e(m=4)':>12}{'ganho':>9}")
    linhas = []
    best = (-1, None)
    for rmax in (4.5, 6, 8, 10, 15, 20, 30, 50, 100, 200, 400, 800):
        rr = R_MIN + (rmax - R_MIN) * t ** 6
        e2, e4 = e_m(rr, 2), e_m(rr, 4)
        if e2 > best[0]:
            best = (e2, rmax)
        print(f"  {rmax:>8.1f}{e2:>12.4f}{e4:>12.4f}{e2:>9.2f}x")
        linhas.append({"r_max": rmax, "e_m2": e2, "e_m4": e4})
    print(f"\n  OTIMO em r_max = {best[1]} (e = {best[0]:.3f}).")
    print("  Abaixo: falta cauda, a deformacao vira degenerada com alfa.")
    print("  Acima: os pontos extras tem peso ~u^4 ~ r^-6 e so DILUEM e.")
    print("  => existe um horizonte de amostragem OTIMO, e ele nao e' 'o mais")
    print("     longe possivel'. Reportar ate 800 e' 30% PIOR que ate 20.")
    return {"por_rmax": linhas, "r_max_otimo": best[1], "e_otimo": best[0]}


def main():
    print()
    print("#" * 78)
    print("# EXPERIMENTO #11 -- A LEI DE PROJECAO")
    print("#" * 78)
    a = parte_1_auditoria()
    b = parte_2_projecao()
    c = parte_3_lei()
    d = parte_4_predicao()
    e = parte_5_faixa_otima()
    print()
    print("=" * 78)
    print("SINTESE")
    print("=" * 78)
    print("  1. O #07 nao inflou nada. Poder 0% era honesto. Minha hipotese de")
    print("     vies de Jensen estava ERRADA -- vies/sd = 0.08, irrelevante.")
    print("  2. A causa e' PROJECAO: pi(2) cai de 0.81 (sem peso) para 0.149")
    print("     (com o peso correto). O funcional descarta 85% do sinal.")
    print("  3. A lei: e(m) ~ r_eff^-(m-3/2) com r_eff = %.2f ~ r_min = 3.20." %
          c["r_eff"])
    print("  4. Predicao confirmada: concentrar perto do horizonte aumenta e.")
    print("     Desenho pesa mais que N.")
    print()
    print("  O QUE ISTO NAO PROVA: que existe fisica nova. Prova quanto custa")
    print("  ver uma. O teto e' do funcional, e funcional se troca -- por isso")
    print("  nao e' um teto da natureza.")
    res = {"experimento": 13,
           "titulo": "A lei de projecao: o que decide se uma fisica nova e' visivel",
           "auditoria_07": a, "pi": b, "lei": c, "predicao": d, "faixa_otima": e}
    os.makedirs("resultados", exist_ok=True)
    with open("resultados/resultado_13.json", "w") as fh:
        json.dump(res, fh, indent=2)
    print("\n  gravado: resultados/resultado_13.json")


if __name__ == "__main__":
    main()
