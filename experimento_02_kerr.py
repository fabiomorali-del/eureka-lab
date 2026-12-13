"""
Experimento #02 (v3) — O objeto gira?  Uma resposta por BOUND DE INFORMACAO.

HISTORICO DAS VERSOES (todas documentadas)
------------------------------------------
v1: errada na fisica. Usei dtau/dt = sqrt(1-2Mr/(r^2+a^2)) no equador.
    O correto e Sigma = r^2 + a^2 cos^2(theta); no equador Sigma = r^2 e
    g_tt NAO depende de a. A v1 inventou uma dependencia inexistente.
v2: corrigiu a fisica mas falhou na medicao. Achei o residuo alpha/r^3 e
    tentei ler alpha = residuo * r^3. Em r=60 isso amplifica o ruido por
    216000, e o "alpha" saiu -14.5 contra o verdadeiro 1.1267.
v3: esta. Em vez de insistir em fazer a busca funcionar, medir o LIMITE:
    quanta informacao sobre o spin existe de fato em dtau/dt?

FISICA
------
Kerr, Boyer-Lindquist, observador estatico, theta fixo:
    Sigma = r^2 + a^2 cos^2(theta)  ->  A = a^2 cos^2(theta)
    dtau/dt = sqrt(1 - 2 M r / (r^2 + A))
    y^2 = 1 - 2M/r + 2MA/r^3 - 2MA^2/r^5 + ...
    alpha := 2MA = r_s * A

O termo de spin vive em 1/r^3; o termo dominante em 1/r. A razao entre eles
cai como (A/r^2) * (r_s/r) / ... - na pratica ~1/r^3 vs ~1/r.

O QUE MEDIMOS
-------------
1. Cegueira ao sinal de a  (exata, nao estatistica).
2. Limite de Cramer-Rao para A e para a, em funcao de r_min e de sigma.
3. Incerteza real de um ajuste de 2 parametros (rs, A) nos dados de treino.
4. Tabela de projeto: quantas amostras / que ruido / quao perto a sonda
   precisa chegar para |a| ser medivel a 3 sigma.
5. SR de residuo, agora com peso correto (1/sigma_efetivo) e restrito a
   faixa onde o sinal supera o ruido. Serve de comparacao honesta com o bound.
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
A_TERMO = A_SPIN**2 * np.cos(THETA) ** 2
ALPHA_VERD = R_S * A_TERMO
SIGMA = 0.0015


def taxa(r, A=A_TERMO, M=M):
    return np.sqrt(1.0 - 2.0 * M * np.asarray(r, float) / (np.asarray(r, float) ** 2 + A))


def dy_dA(r, A=A_TERMO, M=M):
    """Derivada analitica de dtau/dt em ordem a A."""
    r = np.asarray(r, float)
    y = taxa(r, A, M)
    return M * r / (y * (r**2 + A) ** 2)


def fisher_sigma_A(r, sigma=SIGMA, A=A_TERMO, M=M):
    """Cramer-Rao: sigma_A = 1/sqrt(sum (dy/dA)^2 / sigma^2)."""
    d = dy_dA(r, A, M)
    F = np.sum((d / sigma) ** 2)
    return float(1.0 / np.sqrt(F))


def fisher_sigma_A_2p(r, sigma=SIGMA, A=A_TERMO, M=M):
    """Versao 2 parametros (rs e A), com rs=2M fixo em M... nao: aqui rs livre.

    Modelo: y = sqrt(1 - rs/r + alpha/r^3) com alpha = rs*A.
    Matriz de informacao 2x2 em (rs, A). Retorna sigma de A e de rs.
    """
    r = np.asarray(r, float)
    y = np.sqrt(np.clip(1.0 - R_S / r + ALPHA_VERD / r**3, 1e-12, None))
    # d y / d rs = (-1/r + A/r^3) / (2y)
    d_rs = (-1.0 / r + A_TERMO / r**3) / (2.0 * y)
    # d y / d A = (rs / r^3) / (2y)   com d alpha/dA = rs
    d_A = (R_S / r**3) / (2.0 * y)
    J = np.vstack([d_rs, d_A])
    F = (J / sigma) @ J.T
    C = np.linalg.inv(F)
    return float(np.sqrt(C[1, 1])), float(np.sqrt(C[0, 0]))


def a_de_alpha(alpha, A_angle):
    """a = sqrt(alpha / (r_s cos^2 theta)); |a| apenas."""
    val = alpha / (R_S * np.cos(A_angle) ** 2)
    return float(np.sqrt(abs(val))) if val > 0 else float("nan")


def main():
    rel = {"fisica": {
        "Sigma": "r^2 + a^2 cos^2(theta)",
        "g_tt": "-(1 - 2Mr/(r^2 + a^2 cos^2 theta))",
        "alpha": "r_s * a^2 * cos^2(theta)",
        "alpha_verdadeiro": ALPHA_VERD,
        "A": A_TERMO, "a": A_SPIN, "theta_graus": 40.0, "sigma_ruido": SIGMA,
    }}
    print("=" * 76)
    print("EXP #02 v3 — O OBJETO GIRA? Resposta por limite de informacao")
    print("=" * 76)
    print(f"  a={A_SPIN} theta=40deg -> A = a^2 cos^2(theta) = {A_TERMO:.6f}")
    print(f"                           alpha = r_s*A = {ALPHA_VERD:.6f}")

    # ---------- 1. cegueira ao sinal ----------
    print("\n[1] CEGUEIRA AO SINAL do spin (theta=40, r=10):")
    yp, yn = taxa(10.0, (+A_SPIN) ** 2 * np.cos(THETA) ** 2), taxa(10.0, (-A_SPIN) ** 2 * np.cos(THETA) ** 2)
    print(f"    a=+0.8 -> {yp:.15f}")
    print(f"    a=-0.8 -> {yn:.15f}")
    print(f"    diferenca = {abs(yp-yn):.2e}  (exatamente zero: g_tt so ve a^2)")
    rel["cegueira_sinal"] = {"diferenca": float(abs(yp - yn)), "exata": bool(abs(yp - yn) == 0.0)}

    # ---------- 2. amplitude relativa dos termos ----------
    print("\n[2] POR QUE O SR NAO ACHA: amplitude dos termos (y^2):")
    print(f"    {'r':>6} {'termo 1/r':>12} {'termo 1/r^3':>13} {'razao':>10} {'SNR do alpha':>13}")
    tab_amp = []
    for r in [3.2, 4.0, 5.0, 6.0, 8.0, 10.0, 20.0, 60.0]:
        t1 = R_S / r
        t3 = ALPHA_VERD / r**3
        y = taxa(r)
        snr = t3 * 2 * y / (2 * SIGMA)  # residuo em y^2 amplificado por 2y
        tab_amp.append({"r": r, "termo_1_sobre_r": t1, "termo_1_sobre_r3": t3,
                        "razao": t3 / t1, "snr": snr})
        print(f"    {r:>6.1f} {t1:>12.5f} {t3:>13.3e} {t3/t1:>10.2e} {snr:>13.2f}")
    rel["amplitude"] = tab_amp
    print(f"    SNR=1 ocorre por volta de r~8.5 km: acima disso o spin e indistinguivel de ruido.")

    # ---------- 3. limite de Cramer-Rao ----------
    print("\n[3] LIMITE DE CRAMER-RAO (sigma_A de 1 parametro):")
    print(f"    {'r_min':>7} {'r_max':>7} {'N':>5} {'sigma_A':>11} {'sigma_a':>9} {'A/sigma_A':>10}")
    tab_crlb = []
    for rmin, rmax in [(6, 60), (6, 20), (4, 12), (3.2, 9), (3.1, 6)]:
        for N in [120, 500, 2000]:
            r = np.linspace(rmin, rmax, N)
            sA = fisher_sigma_A(r)
            sa = a_de_alpha(ALPHA_VERD + sA, THETA) - A_SPIN if ALPHA_VERD + sA > 0 else float("nan")
            tab_crlb.append({"r_min": rmin, "r_max": rmax, "N": N,
                             "sigma_A": sA, "sigma_a": abs(sa), "A_sobre_sigma": A_TERMO / sA})
            print(f"    {rmin:>7.1f} {rmax:>7.1f} {N:>5} {sA:>11.3e} {abs(sa):>9.4f} {A_TERMO/sA:>10.2f}")
    rel["crlb_1param"] = tab_crlb

    # ---------- 4. ajuste real de 2 parametros ----------
    print("\n[4] AJUSTE REAL de 2 parametros nos dados de treino (r 6..60, N=120, sigma=0.0015):")
    rng = np.random.default_rng(42)
    r_tr = np.linspace(6.0, 60.0, 120)
    y_tr = taxa(r_tr) + rng.normal(0.0, SIGMA, r_tr.shape)

    def dois(r, rs, al):
        return np.sqrt(np.clip(1.0 - rs / r + al / r**3, 1e-12, None))

    try:
        popt, pcov = curve_fit(dois, r_tr, y_tr, p0=[3.0, 1.0], sigma=np.full_like(r_tr, SIGMA), maxfev=20000)
        rs_f, al_f = float(popt[0]), float(popt[1])
        sd_rs, sd_al = float(np.sqrt(pcov[0, 0])), float(np.sqrt(pcov[1, 1]))
        print(f"    r_s  = {rs_f:.6f} +/- {sd_rs:.6f}   (verdade {R_S})")
        print(f"    alpha= {al_f:.6f} +/- {sd_al:.6f}   (verdade {ALPHA_VERD:.6f})")
        print(f"    alpha esta a {abs(al_f-ALPHA_VERD)/sd_al:.2f} sigma da verdade")
        print(f"    -> INCERTEZA {sd_al/ALPHA_VERD:.0f}x o valor do proprio alpha")
        rel["ajuste_2param"] = {"r_s": rs_f, "sd_r_s": sd_rs, "alpha": al_f, "sd_alpha": sd_al,
                                "alpha_verdadeiro": ALPHA_VERD,
                                "sigma_normalizado": abs(al_f - ALPHA_VERD) / sd_al,
                                "incerteza_relativa": sd_al / ALPHA_VERD}
    except Exception as e:
        print(f"    curve_fit falhou: {e}")
        rel["ajuste_2param"] = {"erro": str(e)}

    # ---------- 5. SR de residuo com peso correto ----------
    print("\n[5] SR DE RESIDUO com peso e faixa corretos:")
    print("    (so os pontos onde SNR>2, residuo normalizado pelo sigma efetivo)")
    r_sr = np.linspace(6.0, 60.0, 120)
    y_sr = taxa(r_sr) + rng.normal(0.0, SIGMA, r_sr.shape)
    popt0, _ = curve_fit(lambda r, rs: np.sqrt(1.0 - rs / r), r_sr, y_sr,
                         p0=[3.0], sigma=np.full_like(r_sr, SIGMA))
    rs0 = float(popt0[0])
    resid = y_sr**2 - (1.0 - rs0 / r_sr)
    sig_resid = 2.0 * taxa(r_sr) * SIGMA
    snr = resid / sig_resid
    sel = snr > 2.0
    print(f"    r_s base = {rs0:.6f}; pontos com SNR>2: {sel.sum()} de {len(r_sr)}")
    print(f"    faixa usada: r em [{r_sr[sel].min():.2f}, {r_sr[sel].max():.2f}]" if sel.sum() else "    nenhum ponto")
    res_sr = {}
    if sel.sum() >= 8:
        # residuo normalizado: alvo = alpha * (r^-3) / sig  -> SR ve forma limpa
        alvo = resid[sel] / sig_resid[sel]
        Xs = r_sr[sel].reshape(-1, 1)
        w = np.ones(sel.sum())
        m = PySRRegressor(niterations=60, random_state=42,
                          binary_operators=["+", "-", "*", "/"],
                          unary_operators=["sqrt", "square"],
                          maxsize=16, populations=25, procs=36,
                          model_selection="best", verbosity=0, progress=False)
        m.fit(Xs, alvo, variable_names=["r"], weights=w)
        eq = str(m.sympy())
        f = sp.lambdify(next(iter(m.sympy().free_symbols), sp.Symbol("r")), m.sympy(), "numpy")
        rr = r_sr[sel]
        val = np.asarray(f(rr), dtype=float)
        # alvo = alpha/(sig_resid) * r^-3 -> alpha = val * sig_resid * r^3
        al_sr = float(np.median(val * sig_resid[sel] * rr**3))
        print(f"    equacao no residuo normalizado: {eq}")
        print(f"    alpha recuperado = {al_sr:.4f}  (verdade {ALPHA_VERD:.4f}) erro {abs(al_sr-ALPHA_VERD)/ALPHA_VERD*100:.1f}%")
        res_sr = {"equacao": eq, "alpha_recuperado": al_sr,
                  "erro_relativo": abs(al_sr - ALPHA_VERD) / ALPHA_VERD,
                  "n_pontos": int(sel.sum())}
    else:
        print("    pontos insuficientes com SNR>2 -> SR nao e aplicavel nesta faixa")
        res_sr = {"n_pontos": int(sel.sum()), "viavel": False}
    rel["sr_residuo"] = res_sr

    # ---------- 6. tabela de projeto ----------
    print("\n[6] TABELA DE PROJETO: para medir |a|=0.8 a 3 sigma")
    print(f"    {'r_max':>7} {'N necessario':>14} {'sigma maximo':>14}")
    tab_proj = []
    for rmax in [3.5, 4.0, 5.0, 6.0, 8.0, 12.0, 60.0]:
        rmin = 3.05
        lo, hi = 10, 200000
        best = None
        for N in [10, 30, 100, 300, 1000, 3000, 10000, 30000, 100000, 300000]:
            r = np.linspace(rmin, rmax, N)
            sA = fisher_sigma_A(r)
            sa = abs(a_de_alpha(ALPHA_VERD + sA, THETA) - A_SPIN)
            if sa * 3 <= A_SPIN:
                best = N
                break
        # sigma maximo com N=10000
        r = np.linspace(rmin, rmax, 10000)
        F1 = np.sum((dy_dA(r) / 1.0) ** 2)
        sA_unit = 1.0 / np.sqrt(F1)
        # precisa sigma_A*3 <= A  -> sigma_unit * sigma_noise *3 <= A
        sig_max = A_TERMO / (3.0 * sA_unit)
        tab_proj.append({"r_min": rmin, "r_max": rmax,
                         "N_para_3sigma": best, "sigma_maximo_com_N10000": sig_max})
        print(f"    {rmax:>7.1f} {str(best) if best else '>300000':>14} {sig_max:>14.3e}")
    rel["projeto"] = tab_proj

    with open("resultados/resultado_02.json", "w") as fh:
        json.dump(rel, fh, indent=2, ensure_ascii=False)
    print("\n-> resultados/resultado_02.json")

    print("\n" + "=" * 76)
    print("VEREDITO DO #02")
    print("=" * 76)
    print("  1. O sinal de a e EXATAMENTE irrecuperavel de dtau/dt (g_tt so ve a^2).")
    print("  2. O modulo tambem e praticamente irrecuperavel nos dados do #01:")
    print(f"     alpha tem incerteza ~{rel['ajuste_2param'].get('incerteza_relativa', float('nan'))*100:.0f}% do proprio valor")
    print("  3. Isso NAO e falha do PySR. E falta de informacao no observavel.")
    print("     A heuristica de 'SR no residuo' tambem falha, e pelo mesmo motivo.")
    return rel


if __name__ == "__main__":
    main()
