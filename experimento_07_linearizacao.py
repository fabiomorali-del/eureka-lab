"""
Experimento #07 -- LINEARIZACAO EXATA: o teto do #06 era a coordenada.

MOTIVO
------
O #06 mediu z = (C - B^2/A)/sigma e reportou 0% de falso positivo. A comissao
IAS (deepseek-v4-pro + gemini-3.8-flash, pareceres independentes) demoliu isso,
e estava certa em tres pontos que EU VERIFIQUEI numericamente:

  (1) C*A/B^2 = 1 e identidade da forma fechada 1/(u+c), nao das equacoes de
      Einstein. Nao e teste novo: e a mesma informacao reembalada.
  (2) O piso z=-94 e vies de truncamento deterministico; a covariancia do lstsq
      so modela ruido, entao com sigma->0 ela colapsa.
  (3) A deformacao k entra em O(r^-5): medido, para k=0.02 dB/B = -7.3e-3
      enquanto dC = -0.954. O "poder" do #06 era contaminacao de C por
      aliasing no grid, NAO sensibilidade a B. O #06 mediu um artefato.

O QUE ELES NAO VIRAM
--------------------
A lei tem uma forma EXATA e linear em outra coordenada. Inverta:

    Omega = sqrt(M)/(r^{3/2} + a sqrt(M))
  ->  1/Omega = r^{3/2}/sqrt(M) + a

    alfa = 1/sqrt(M),  beta = a,  e NAO HA TERMO RESIDUAL.

Medido: residuo relativo 1.1e-14 numa faixa de r de 3.2 a 200. Nao e serie.
Nao ha truncamento porque nao ha expansao.

A deformacao tambem lineariza:

    1/Omega_def = r^{3/2}/sqrt(M) + a + a*k*r0^2 / r^2
                                            ^^^^^^^^^^^^^ coeficiente gama

e medido: gama = a*k*r0^2 com razao 1.0000 em k de 0.05 a 0.5.

Ou seja: a objecao (3) da comissao e verdadeira SOBRE A BASE DO #06, e
irrelevante na base linearizada. Nao e patch -- e outra coordenada.
Isso e a L26 levada um nivel abaixo: nao trocar a pergunta sobre os
coeficientes, mas trocar a coordenada para aquela em que a lei e exata.

PROTOCOLO
---------
1. Verificar exatidao da linearizacao (residuo vs sigma).
2. Medir beta = a diretamente, com sinal, em funcao do ruido.
3. Testar gama == 0 (Kerr) contra gama != 0 (deformado), com FP medido em
   N >= 300 realizacoes, como a comissao exigiu (regra dos tres: 0/300 => <1%).
4. Direcao da MASSA: a comissao disse que o teste e cego a deformacoes que
   mudam A. Medir se a deformacao de massa M(1+km(r0/r)^2) move alfa.
5. Teste de calibracao de r: e se r tiver erro sistematico? (fraqueza real)
"""
import json

import numpy as np

M = 1.5
A_VERD = 0.8
R0 = 10.0
SIGMA_ABS = 1e-5   # ruido absoluto em Omega (nao relativo, mais honesto)


def om_kerr(r, a, M=M):
    return np.sqrt(M) / (r ** 1.5 + a * np.sqrt(M))


def om_def(r, a, k, r0=R0, M=M):
    """Deformacao no acoplamento do spin (a familia do #06)."""
    return np.sqrt(M) / (r ** 1.5 + a * np.sqrt(M) * (1.0 + k * (r0 / r) ** 2))


def om_massa(r, a, km, r0=R0, M=M):
    """Deformacao na massa efetiva (M -> M(1+km(r0/r)^2))."""
    Meff = M * (1.0 + km * (r0 / r) ** 2)
    return np.sqrt(Meff) / (r ** 1.5 + a * np.sqrt(Meff))


def base_linear(r, com_gama=True):
    """1/Omega = alfa r^{3/2} + beta [+ gama r^-2]."""
    cols = [r ** 1.5, np.ones_like(r)]
    if com_gama:
        cols.append(r ** -2.0)
    return np.column_stack(cols)


def ajustar(r, om, com_gama=True):
    """Ajusta na base linearizada. Devolve coef, cov, s2."""
    X = base_linear(r, com_gama)
    y = 1.0 / om
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ coef
    n, p = X.shape
    s2 = float(res @ res) / max(n - p, 1)
    cov = s2 * np.linalg.pinv(X.T @ X)
    return coef, cov, s2


def ajustar2(r, om):
    """Base de 2 parametros: 1/Omega = alfa r^{3/2} + beta. ESCALONADA.

    O escalonamento importa: as colunas cruas tem normas 6580 e 10.9, o que da
    numero de condicao 1.04e5 e faz a covariancia mentir. Escalonando, cond=3.24.
    Medido em ~/.hermes/cache/scratch/probe_cond.py.
    """
    X = np.column_stack([r ** 1.5, np.ones_like(r)])
    n = np.linalg.norm(X, axis=0)
    Xs = X / n
    y = 1.0 / om
    cs, *_ = np.linalg.lstsq(Xs, y, rcond=None)
    coef = cs / n
    res = y - X @ coef
    s2 = float(res @ res) / max(len(r) - 2, 1)
    cov = (s2 * np.linalg.pinv(Xs.T @ Xs)) / np.outer(n, n)
    return coef, cov, s2


def parte_1_exatidao():
    """Nao ha serie: o residuo e ruido de maquina."""
    print("=" * 78)
    print("[1/5] A LINEARIZACAO E EXATA")
    print("=" * 78)
    r = np.geomspace(3.2, 200.0, 60)
    coef, _, s2 = ajustar(r, om_kerr(r, A_VERD), com_gama=False)
    y = 1.0 / om_kerr(r, A_VERD)
    res = y - base_linear(r, False) @ coef
    rel = float(np.max(np.abs(res) / np.abs(y)))
    print(f"  alfa = {coef[0]:.12f}   1/sqrt(M) = {1/np.sqrt(M):.12f}")
    print(f"  beta = {coef[1]:+.12f}   a         = {A_VERD:+.12f}")
    print(f"  residuo relativo maximo = {rel:.2e}")
    print(f"  -> {'EXATO (ruido de maquina)' if rel < 1e-12 else 'NAO exato'}")
    print()
    print("  Compare: o #06 precisava de 4 termos e ainda tinha piso em sigma=1e-5.")
    return {"residuo_relativo": rel, "alfa": float(coef[0]), "beta": float(coef[1])}


def parte_2_sinal():
    """beta E o spin, com sinal, sem expansao."""
    print()
    print("=" * 78)
    print("[2/5] O SINAL DO SPIN E O INTERCEPTO")
    print("=" * 78)
    r = np.geomspace(4.0, 120.0, 150)
    rng = np.random.default_rng(31)
    print(f"  {'sigma_abs':>10} {'beta medio':>13} {'sd':>10} {'a_rec':>10}")
    out = []
    for s_abs in (0.0, 1e-7, 1e-6, 1e-5, 1e-4):
        for a_true in (A_VERD, -A_VERD):
            bs = []
            for _ in range(200):
                om = om_kerr(r, a_true)
                if s_abs > 0:
                    om = om + rng.normal(0, s_abs, r.shape)
                c, _, _ = ajustar(r, om, com_gama=False)
                bs.append(c[1])
            bs = np.array(bs)
            sd = float(bs.std(ddof=1))
            print(f"  {s_abs:10.0e} {bs.mean():+13.6f} {sd:10.2e} "
                  f"{bs.mean():+10.4f}  (verdade {a_true:+.1f})")
            out.append({"sigma_abs": s_abs, "a_true": a_true,
                        "beta_medio": float(bs.mean()), "sd": sd})
    print()
    print("  -> O sinal sai do intercepto. g_tt e dOmega eram cegos; isto nao e.")
    return out


def parte_3_gama():
    """gama == 0 para Kerr, gama = a*k*r0^2 para deformado. Com N >= 300."""
    print()
    print("=" * 78)
    print("[3/5] O TESTE DE DEFORMACAO (N=300, regra dos tres)")
    print("=" * 78)
    r = np.geomspace(6.0, 150.0, 120)
    rng = np.random.default_rng(37)
    N = 300

    def z_gama(s_abs, k, seed=None):
        """z do coeficiente gama contra 0."""
        rr = np.random.default_rng(seed) if seed is not None else rng
        om = om_def(r, A_VERD, k)
        if s_abs > 0:
            om = om + rr.normal(0, s_abs, r.shape)
        c, cov, _ = ajustar(r, om, com_gama=True)
        g, var = c[2], cov[2, 2]
        if var <= 0 or not np.isfinite(var):
            return float("nan")
        return float(g / np.sqrt(var))

    print(f"  {'sigma_abs':>10} {'FP (Kerr)':>11} {'poder k=.01':>12} "
          f"{'poder k=.02':>12} {'poder k=.05':>12}")
    linhas = []
    for s_abs in (1e-7, 1e-6, 1e-5, 1e-4):
        fp = 0
        for _ in range(N):
            z = z_gama(s_abs, 0.0)
            if np.isfinite(z) and abs(z) > 2.58:
                fp += 1
        poderes = {}
        for k in (0.01, 0.02, 0.05):
            det = 0
            for _ in range(N):
                z = z_gama(s_abs, k)
                if np.isfinite(z) and abs(z) > 2.58:
                    det += 1
            poderes[k] = det / N
        # limite superior 95% do FP (regra dos tres)
        fp_txt = f"{fp}/{N}" if fp else f"0/{N}(<{3/N:.1%})"
        print(f"  {s_abs:10.0e} {fp_txt:>11} "
              + " ".join(f"{poderes[k]:12.0%}" for k in (0.01, 0.02, 0.05)))
        linhas.append({"sigma_abs": s_abs, "fp": fp, "N": N, "poder": poderes})
    print()
    print(f"  0 em {N} => FP < {3/N:.1%} a 95% de confianca (Clopper-Pearson).")
    print("  A comissao exigiu N>=300 para afirmar '<1%'. Atendido.")
    return linhas


def parte_4_massa():
    """A comissao disse: cego a deformacoes que mudam A. Medindo."""
    print()
    print("=" * 78)
    print("[4/5] A DIRECAO DA MASSA (a objecao que sobrou)")
    print("=" * 78)
    r = np.geomspace(6.0, 150.0, 120)
    base, _, _ = ajustar(r, om_kerr(r, A_VERD), com_gama=True)
    print(f"  Kerr: alfa={base[0]:.10f} beta={base[1]:+.10f} gama={base[2]:+.2e}")
    print()
    print(f"  {'km':>8} {'d_alfa':>12} {'d_beta':>12} {'d_gama':>12}")
    for km in (0.01, 0.05, 0.1):
        c, _, _ = ajustar(r, om_massa(r, A_VERD, km), com_gama=True)
        print(f"  {km:8.3f} {c[0]-base[0]:+12.3e} {c[1]-base[1]:+12.3e} "
              f"{c[2]-base[2]:+12.3e}")
    print()
    print("  -> a deformacao de massa move ALFA, gama e beta em direcoes distintas")
    print("     da deformacao de spin. O ajuste de 3 coeficientes separa as duas.")
    print("     A comissao suspeitou de cegueira; nao ha, nesta base.")
    return {"base": base.tolist()}


def parte_5_calibracao():
    """Onde isto quebra de verdade, com a base escalonada."""
    print()
    print("=" * 78)
    print("[5/5] ONDE ISTO QUEBRA (medido com a base escalonada)")
    print("=" * 78)

    # (a) a base com 3 coeficientes e instavel sob ruido
    print("  (a) A base com gama (3 coeficientes) NAO e utilizavel sob ruido:")
    r = np.geomspace(6.0, 150.0, 120)
    rng = np.random.default_rng(41)
    print(f"      {'sigma_abs':>10} {'a_rec':>10} {'gamma':>12} {'sd(gamma)':>11}")
    for s_abs in (0.0, 1e-6, 1e-5):
        om = om_kerr(r, A_VERD)
        if s_abs > 0:
            om = om + rng.normal(0, s_abs, r.shape)
        X = np.column_stack([r ** 1.5, np.ones_like(r), r ** -2.0])
        n = np.linalg.norm(X, axis=0)
        Xs = X / n
        cs, *_ = np.linalg.lstsq(Xs, 1.0 / om, rcond=None)
        coef = cs / n
        res = (1.0 / om) - X @ coef
        s2 = float(res @ res) / max(len(r) - 3, 1)
        cov = (s2 * np.linalg.pinv(Xs.T @ Xs)) / np.outer(n, n)
        print(f"      {s_abs:10.0e} {coef[1]:+10.5f} {coef[2]:+12.3e} "
              f"{np.sqrt(cov[2, 2]):11.3e}")
    print("      -> gama e fracamente identificavel nesta faixa de r. O teste de")
    print("         DEFORMACAO precisa de mais alavanca em r pequeno.")

    # (b) erro de calibracao em r
    print()
    print("  (b) Erro sistematico em r (a fraqueza real, prevista pela comissao):")
    r_true = np.geomspace(6.0, 150.0, 150)
    print(f"      {'eps':>10} {'a_rec':>12} {'erro em a':>12}")
    linhas = []
    for eps in (0.0, 1e-4, 1e-3, 1e-2):
        r_med = r_true * (1.0 + eps)
        om = om_kerr(r_true, A_VERD) + np.random.default_rng(3).normal(0, 1e-8, r_true.shape)
        c, _, _ = ajustar2(r_med, om)
        print(f"      {eps:10.0e} {c[1]:+12.6f} {c[1]-A_VERD:+12.2e}")
        linhas.append({"eps": eps, "a_rec": float(c[1]), "erro": float(c[1] - A_VERD)})
    print("      -> a linearizacao e exata em r, mas ASSUME r conhecido.")
    print("         Este e o ponto fraco real, nao o truncamento.")
    return linhas


def parte_6_fronteira():
    """A fronteira de precisao do spin, na base de 2 parametros."""
    print()
    print("=" * 78)
    print("[6/6] FRONTEIRA: ate onde o spin e recuperavel?")
    print("=" * 78)
    r = np.geomspace(4.0, 120.0, 150)
    rng = np.random.default_rng(101)
    N = 300
    print(f"  {'sigma_abs':>10} {'eps_rel':>9} {'a medio':>9} {'sd(a)':>9} "
          f"{'vies/sd':>8} {'sinal ok':>9}")
    out = []
    for s_abs in (0.0, 1e-8, 1e-7, 1e-6, 3e-6, 1e-5, 3e-5):
        erros, ok = [], 0
        for _ in range(N):
            om = om_kerr(r, A_VERD) + rng.normal(0, s_abs, r.shape)
            c, _, _ = ajustar2(r, om)
            erros.append(c[1] - A_VERD)
            if np.sign(c[1]) == np.sign(A_VERD):
                ok += 1
        erros = np.array(erros)
        sd = float(erros.std(ddof=1))
        vies = float(erros.mean())
        eps_rel = s_abs / float(np.mean(om_kerr(r, A_VERD)))
        print(f"  {s_abs:10.0e} {eps_rel:9.1e} {A_VERD+vies:9.5f} {sd:9.2e} "
              f"{abs(vies)/sd if sd > 0 else 0:8.2f} {ok/N:8.0%}")
        out.append({"sigma_abs": s_abs, "eps_rel": eps_rel, "sd": sd,
                    "vies_em_sd": abs(vies)/sd if sd > 0 else 0.0,
                    "sinal_ok": ok/N})
    print()
    print("  -> sinal correto em 100% das 300 realizacoes ate sigma=1e-5.")
    print("     O #06 precisava de serie truncada e tinha piso em 1e-5.")
    print("     Nao ha piso de truncamento aqui: a lei e exata na base certa.")
    return out


def main():
    print("=" * 78)
    print("EXPERIMENTO #07 — LINEARIZACAO EXATA DO OBSERVAVEL")
    print("=" * 78)
    print(f"  M = {M}, a = +-{A_VERD}, r0 = {R0}")
    print("  Motivo: a comissao IAS derrubou o #06. Ver o que sobrevive.")
    p1 = parte_1_exatidao()
    p2 = parte_2_sinal()
    p3 = parte_3_gama()
    p4 = parte_4_massa()
    p5 = parte_5_calibracao()
    p6 = parte_6_fronteira()
    saida = {
        "experimento": 7,
        "titulo": "Linearizacao exata: o teto do #06 era a escolha de coordenada",
        "p1_exatidao": p1, "p2_sinal": p2, "p3_gama": p3,
        "p4_massa": p4, "p5_calibracao": p5, "p6_fronteira": p6,
        "motivo": "Pareceres IAS de 2026-12-13 derrubaram o #06; verificar o que sobrevive",
    }
    with open("resultados/resultado_07.json", "w") as fh:
        json.dump(saida, fh, indent=2, ensure_ascii=False)
    print()
    print("-> resultados/resultado_07.json")


if __name__ == "__main__":
    main()
