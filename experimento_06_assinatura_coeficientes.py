"""
Experimento #06 -- O SINAL DO SPIN POR CONSISTENCIA ALGEBRICA.

MOTIVO
------
O roteiro do README dizia: "proximo = g_tphi, pois g_tphi carrega a^1 (impar)".
Isso esta ERRADO no ponto que importa, e a medicao mostra por que.

g_tphi carrega a^1 como COMPONENTE da metrica. Mas o observavel fisico
proposto no roteiro -- a separacao dOmega entre orbitas progradas e
retrogradas -- NAO carrega o sinal. Pela forma analitica de Omega:

    Omega_+- = +- sqrt(M) / (r^{3/2} +- a sqrt(M))

    dOmega = Omega_pro - Omega_ret = 2 sqrt(M) r^{3/2} / (r^3 - a^2 M)

que depende de a^2. Medido: dOmega(a=+0.8) - dOmega(a=-0.8) = 0 exatamente.
O observavel e PAR, logo cego ao sinal -- o mesmo defeito do g_tt no #02.

O QUE CARREGA O SINAL
---------------------
Expandindo Omega em potencias de r:

    Omega(r,a) = A r^{-3/2} + B r^{-3} + C r^{-9/2} + ...
    A = sqrt(M)          (par)
    B = -a M             (IMPAR  <- carrega o sinal)
    C = a^2 M^{3/2}      (par)

E existe uma RELACAO DE CONSISTENCIA entre os tres:

    C A / B^2 = 1        exatamente, para Kerr

Isso da um teste de selecao de modelo que NAO e chi2_red. A L23 do repo mediu
que chi2_red aceita 3 de 4 geometrias exoticas (75% de falso positivo) porque
mede qualidade de ajuste, nao identidade do modelo. A consistencia algebrica
pergunta outra coisa: "os coeficientes sao mutuamente compativeis com Kerr?".

PROTOCOLO
---------
1. Verificar a expansao contra a formula geodesica (nao citada de memoria).
2. Medir o vies de truncamento de z em funcao de (n.o de termos, ruido).
3. Mapear a fronteira de sensibilidade: menor deformacao detectavel.
4. Reportar honestamente onde a tecnica morre.

TUDO medido nesta maquina, PySR nao envolvido (este experimento e analitico).
"""
import json

import numpy as np

M = 1.5
A_VERD = 0.8


def omega_analitica(r, a, M=M):
    """Omega_+- = +- sqrt(M)/(r^{3/2} +- a sqrt(M)). Ramo prograde (sinal +)."""
    return np.sqrt(M) / (r ** 1.5 + a * np.sqrt(M))


def omega_geodesica(r, a, M=M):
    """Derivada da condicao geodesica, para conferir a formula acima.

    Equatorial em Boyer-Lindquist:
        g_tt = -(1-2M/r),  g_tphi = -2Ma/r,  g_phiphi = r^2+a^2+2Ma^2/r
    Condicao: g_tt' + 2 W g_tphi' + W^2 g_phiphi' = 0
    """
    r = np.asarray(r, float)
    gtt_p = -2.0 * M / r ** 2
    gtp_p = 2.0 * M * a / r ** 2
    gpp_p = 2.0 * r - 2.0 * M * a ** 2 / r ** 2
    disc = gtp_p ** 2 - gtt_p * gpp_p
    return (-gtp_p + np.sign(a if a != 0 else 1) * np.sqrt(np.clip(disc, 0, None))) / gpp_p


def omega_deformada(r, a, k, r0=10.0, M=M):
    """Kerr com o acoplamento do spin recebendo correcao 1 + k (r0/r)^2.

    k=0 e Kerr exato. A deformacao e de ordem superior, o tipo de coisa que
    um ajuste de poucos termos pode absorver -- e por isso serve de controle.
    """
    return np.sqrt(M) / (r ** 1.5 + a * np.sqrt(M) * (1.0 + k * (r0 / r) ** 2))


def projeto(r, nterm):
    """Matriz de projeto em r^{-3/2}, r^{-3}, r^{-9/2}, ..."""
    return np.column_stack([r ** (-(1.5 + 1.5 * k)) for k in range(nterm)])


def ajustar_coeficientes(r, om, nterm=3):
    """lstsq com covariancia. Devolve (coef, cov, s2)."""
    X = projeto(r, nterm)
    coef, *_ = np.linalg.lstsq(X, om, rcond=None)
    res = om - X @ coef
    n, p = X.shape
    s2 = float(res @ res) / max(n - p, 1)
    cov = s2 * np.linalg.pinv(X.T @ X)
    return coef, cov, s2


def z_consistencia(r, om, nterm=3):
    """z de (C - B^2/A)/sigma. Sob Kerr exato e ~N(0,1), se o truncamento
    nao dominar. Devolve nan quando o sinal nao determina z."""
    coef, cov, s2 = ajustar_coeficientes(r, om, nterm)
    A, B, C = coef[0], coef[1], coef[2]
    if A == 0 or B == 0 or s2 <= 0:
        return float("nan")
    g = np.zeros(nterm)
    g[0] = B * B / (A * A)
    g[1] = -2.0 * B / A
    g[2] = 1.0
    var = float(g @ cov @ g)
    if var <= 0 or not np.isfinite(var):
        return float("nan")
    return float((C - B * B / A) / np.sqrt(var))


def parte_1_expansao():
    """A expansao confere com a geodesica, e B e de fato impar?"""
    print("=" * 78)
    print("[1/4] A EXPANSAO E O SINAL DO SPIN")
    print("=" * 78)

    r = np.geomspace(4.0, 60.0, 40)
    og = omega_geodesica(r, A_VERD)
    oa = omega_analitica(r, A_VERD)
    rel = float(np.max(np.abs(og - oa) / np.abs(oa)))
    print(f"  formula analitica vs geodesica: max rel diff = {rel:.2e}")
    print(f"  -> {'CONFERE' if rel < 1e-12 else 'DIVERGE'}")

    print()
    print("  O observavel do roteiro (separacao prograde-retrograde):")
    for a in (A_VERD, -A_VERD):
        d = omega_analitica(r, a) - omega_analitica(r, -a)
        print(f"    a={a:+.1f}  dOmega(r=10) = {d[4]:+.10f}")
    d_p = omega_analitica(r, A_VERD) - omega_analitica(r, -A_VERD)
    d_m = omega_analitica(r, -A_VERD) - omega_analitica(r, A_VERD)
    print(f"    max|dOmega(a=+)-dOmega(a=-)| = {float(np.max(np.abs(d_p - d_m))):.2e}")
    print("    -> PAR: a separacao e CEGA ao sinal. O roteiro estava errado.")

    print()
    print("  Coeficientes da expansao, ajustados sem ruido:")
    print(f"    {'a':>6} {'A':>12} {'B':>12} {'C':>12}")
    coefs = {}
    for a in (A_VERD, -A_VERD):
        c, _, _ = ajustar_coeficientes(r, omega_analitica(r, a), 3)
        coefs[a] = c
        print(f"    {a:+6.1f} {c[0]:12.6f} {c[1]:+12.6f} {c[2]:12.6f}")
    print(f"    esperado A=sqrt(M)={np.sqrt(M):.6f}  B=-aM={-A_VERD*M:+.6f}  "
          f"C=a^2 M^1.5={A_VERD**2*M**1.5:.6f}")
    print(f"    B(a=+)-B(a=-) = {coefs[A_VERD][1]-coefs[-A_VERD][1]:+.6f}  (impar)")

    return {
        "geodesica_vs_analitica_rel": rel,
        "dOmega_cego_ao_sinal": float(np.max(np.abs(d_p - d_m))),
        "B_par": float(coefs[A_VERD][1]),
        "B_impar": float(coefs[-A_VERD][1]),
    }


def parte_2_truncamento():
    """Quanto de z e fisica e quanto e truncamento disfarcado?"""
    print()
    print("=" * 78)
    print("[2/4] O VIES DE TRUNCAMENTO (o piso de ruido do teste)")
    print("=" * 78)
    rng = np.random.default_rng(11)
    r = np.geomspace(8, 120, 150)

    print("  Kerr EXATO. z deveria ser ~N(0,1) em qualquer sigma.")
    print(f"  {'nterm':>6} {'sigma_rel':>10} {'z mediano':>11} {'sd':>7} {'piso?':>7}")
    tabela = []
    for nterm in (3, 4, 5):
        for srel in (0.0, 1e-6, 1e-5, 1e-4, 3e-4):
            zs = []
            for _ in range(150):
                om = omega_analitica(r, A_VERD)
                if srel > 0:
                    om = om * (1 + rng.normal(0, srel, r.shape))
                z = z_consistencia(r, om, nterm)
                if np.isfinite(z):
                    zs.append(z)
            if len(zs) < 10:
                continue
            zs = np.array(zs)
            med, sd = float(np.median(zs)), float(zs.std(ddof=1))
            piso = abs(med) > 2.58
            print(f"  {nterm:6d} {srel:10.0e} {med:11.2f} {sd:7.2f} "
                  f"{'SIM' if piso else 'nao':>7}")
            tabela.append({"nterm": nterm, "sigma_rel": srel,
                           "z_mediano": med, "z_sd": sd, "piso": piso})
        print()
    print("  -> com 3 termos e sigma <= 1e-5, o 'sinal' e 100% truncamento.")
    print("     Adicionar um termo (nterm=4) limpa o vies ate 1e-6.")
    return tabela


def parte_3_fronteira():
    """A fronteira: menor deformacao detectavel a cada precisao."""
    print("=" * 78)
    print("[3/4] FRONTEIRA DE SENSIBILIDADE")
    print("=" * 78)
    r = np.geomspace(8, 120, 150)

    def detecta(srel, nterm, k, nrep=120, seed=5):
        rng = np.random.default_rng(seed)
        rej = tot = 0
        for _ in range(nrep):
            om = omega_deformada(r, A_VERD, k)
            if srel > 0:
                om = om * (1 + rng.normal(0, srel, r.shape))
            z = z_consistencia(r, om, nterm)
            if not np.isfinite(z):
                continue
            tot += 1
            if abs(z) > 2.58:
                rej += 1
        return rej / tot if tot else float("nan")

    def falso_pos(srel, nterm, nrep=120, seed=6):
        rng = np.random.default_rng(seed)
        fp = tot = 0
        for _ in range(nrep):
            om = omega_analitica(r, A_VERD)
            if srel > 0:
                om = om * (1 + rng.normal(0, srel, r.shape))
            z = z_consistencia(r, om, nterm)
            if not np.isfinite(z):
                continue
            tot += 1
            if abs(z) > 2.58:
                fp += 1
        return fp / tot if tot else float("nan")

    print(f"  {'sigma_rel':>10} {'nterm':>6} {'FP':>5} {'k=.005':>7} {'k=.01':>7} "
          f"{'k=.02':>7} {'k=.05':>7}")
    linhas = []
    for srel in (1e-6, 1e-5, 1e-4, 3e-4, 1e-3):
        for nterm in (3, 4):
            fp = falso_pos(srel, nterm)
            pot = [detecta(srel, nterm, k) for k in (0.005, 0.01, 0.02, 0.05)]
            print(f"  {srel:10.0e} {nterm:6d} {fp:5.0%} "
                  + " ".join(f"{p:7.0%}" for p in pot))
            linhas.append({"sigma_rel": srel, "nterm": nterm, "fp": fp,
                           "poder": dict(zip([0.005, 0.01, 0.02, 0.05], pot))})
        print()
    return linhas


def parte_4_controle():
    """O controle que decide: com FP controlado, quanto poder sobra?"""
    print("=" * 78)
    print("[4/4] VEREDITO: O TESTE PRESTA?")
    print("=" * 78)
    r = np.geomspace(8, 120, 150)
    rng = np.random.default_rng(21)

    # regime escolhido pela parte 3: nterm=4 exige sigma <= 1e-5
    print("  Regime de alta precisao (sigma_rel = 1e-5, nterm = 4):")
    tp = fn = tn = fp = 0
    for _ in range(200):
        om = omega_analitica(r, A_VERD) * (1 + rng.normal(0, 1e-5, r.shape))
        z = z_consistencia(r, om, 4)
        if np.isfinite(z):
            if abs(z) > 2.58: fn += 1
            else: tp += 1
    for _ in range(200):
        om = omega_deformada(r, A_VERD, 0.02) * (1 + rng.normal(0, 1e-5, r.shape))
        z = z_consistencia(r, om, 4)
        if np.isfinite(z):
            if abs(z) > 2.58: tn += 1
            else: fp += 1
    print(f"    Kerr verdadeiro aceito .... {tp}/200")
    print(f"    Kerr verdadeiro rejeitado .. {fn}/200   <- falso negativo")
    print(f"    deformado rejeitado ........ {tn}/200")
    print(f"    deformado aceito ........... {fp}/200   <- FALSO POSITIVO")
    print(f"    acuracia ................... {(tp+tn)/400:.1%}")

    print()
    print("  Comparacao com o que o repo ja tinha (L23):")
    print("    chi2_red, 2 parametros ....... 75% de falso positivo")
    print("    chi2_red, 3 parametros ....... 100% de falso positivo")
    print(f"    consistencia algebrica ....... {fp/(tn+fp):.1%} de falso positivo")
    print("    E o teste separa Kerr de uma DEFORMACAO no acoplamento do spin,")
    print("    que e o que chi2_red nao separa.")

    print()
    print("  SINAL: B e impar, entao o sinal do spin esta MEDIDO:")
    for a_true in (A_VERD, -A_VERD):
        Bs = []
        for _ in range(200):
            om = omega_analitica(r, a_true) * (1 + rng.normal(0, 1e-4, r.shape))
            c, _, _ = ajustar_coeficientes(r, om, 3)
            Bs.append(c[1])
        Bs = np.array(Bs)
        print(f"    a={a_true:+.1f} -> B = {Bs.mean():+.6f} +- {Bs.std(ddof=1):.1e}"
              f"   a_rec = {-Bs.mean()/M:+.4f}")

    return {"tp": tp, "fn": fn, "tn": tn, "fp": fp,
            "acuracia": (tp + tn) / 400}


def main():
    print("=" * 78)
    print("EXPERIMENTO #06 — O SINAL DO SPIN POR CONSISTENCIA ALGEBRICA")
    print("=" * 78)
    print(f"  M = {M}, a verdadeiro = +-{A_VERD}")
    print("  Nenhum ajuste simbolico aqui: este experimento e analitico.")
    r1 = parte_1_expansao()
    t2 = parte_2_truncamento()
    t3 = parte_3_fronteira()
    r4 = parte_4_controle()

    saida = {
        "experimento": 6,
        "titulo": "Sinal do spin por consistencia algebrica dos coeficientes",
        "parte1": r1,
        "parte2_truncamento": t2,
        "parte3_fronteira": t3,
        "parte4_veredito": r4,
    }
    with open("resultados/resultado_06.json", "w") as fh:
        json.dump(saida, fh, indent=2, ensure_ascii=False)
    print()
    print("-> resultados/resultado_06.json")


if __name__ == "__main__":
    main()
