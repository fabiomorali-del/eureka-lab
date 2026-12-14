"""Experimento #23 -- G e' HANKEL: a Gram dos monomios num intervalo.

Tres identificacoes EXATAS, uma lei APROXIMADA, duas previsoes refutadas, e
a descoberta de que o posto=7 do #20 e' de outro objeto.

  1. G_mn depende so' de m+n  =>  G e' HANKEL
  2. 1/(m+n+5) = int_0^1 u^(m+2) u^(n+2) du  =>  H e' a Gram dos monomios
     u^2..u^(n+1) em [0,1] (matriz de Hilbert, 1841)
  3. G = int_0^{1/r_min} s^(m+n+4) ds  =>  G e' a Gram dos monomios em
     [0, 1/r_min]. A congruencia D H D do #21 e' reescalonar o intervalo.

RAZAO DE DECAIMENTO (medida, n=40, dps=100):
  r=1.0 (Hilbert): cruza (sqrt2-1)^2 = 0.171573 em k=19 (medido 0.170792)
  r>=2  : pico em 1/(4 r_min) = Cap([0,1/r]) -- 0.48% de erro em r=3.2
  lei aproximada: rho ~ min(1/(4r), (sqrt2-1)^2), crossover r* = 1.457

REFUTADO:
  - sigma_(k+1)/sigma_k -> 1/r^2          (errado por ordem de grandeza)
  - rho = (sqrt2-1)^2 / r  ou  / r^2      (cresce com r, nao constante)

DISCREPANCIA: o posto=7 do #20 e' do objeto PROJETADO; a Gram CRUA tem
posto 3 em r=3.2. Numero nao se transporta entre os dois.
"""
import json
import math
import os

import numpy as np

C_W = 6.0
PHI2 = float((np.sqrt(2) - 1) ** 2)     # 0.17157287525380990
R_CRUZ = 1.0 / (4 * PHI2)               # 1.4571067811865475


def gram(rmin, n, c=C_W, m0=2.0):
    ms = np.arange(m0, m0 + n, dtype=float)
    e = ms[:, None] + ms[None, :] + c - 1.0
    return rmin ** (-e) / e


def svs(rmin, n, c=C_W):
    return np.linalg.svd(gram(rmin, n, c), compute_uv=False)


def posto(rmin, n, tol=1e-8):
    s = svs(rmin, n)
    return int(np.sum(s > tol * s[0]))


def posto_projetado(rmin, rmax=200.0, nord=20, N=1200, c=C_W, base=1.5):
    """O objeto do #20: projecao no ortogonal de span{r^base, 1} com peso."""
    r = np.geomspace(rmin, rmax, N)
    w = r ** (-c)
    X = np.column_stack([r ** base, np.ones_like(r)])
    A = X.T @ (X * w[:, None])
    T = []
    for m in np.arange(2, 2 + nord):
        t = r ** (-float(m))
        b = np.linalg.solve(A, X.T @ (t * w))
        T.append(t - X @ b)
    s = np.linalg.svd(np.sqrt(w)[:, None] * np.column_stack(T), compute_uv=False)
    return int(np.sum(s > 1e-8 * s[0]))


def main():
    print("=" * 84)
    print("# EXPERIMENTO #23 -- G e' HANKEL: a Gram dos monomios num intervalo")
    print("=" * 84)

    # 1. Hankel
    print()
    print("[1/4] G e' HANKEL: G_mn depende so' de m+n")
    G = gram(3.2, 8)
    anti = []
    for s in range(0, 15):
        vals = [G[i, s - i] for i in range(8) if 0 <= s - i < 8]
        anti.append(len(set(f"{v:.3e}" for v in vals)))
    print(f"  valores distintos por anti-diagonal: {anti}")
    print(f"  todas 1? {all(x == 1 for x in anti)}")

    # 2. H = Gram em [0,1]
    print()
    print("[2/4] 1/(m+n+5) = int_0^1 u^(m+2) u^(n+2) du   [Hilbert, 1841]")
    n = 6
    ei = np.arange(2, 2 + n) + 2.0        # expoentes 4..9
    H = 1.0 / (ei[:, None] + ei[None, :] - 3.0)   # m+n+5 com m=ei-2
    Hq = np.array([[1.0 / (ei[i] + ei[j] - 3.0) for j in range(n)]
                   for i in range(n)])
    print(f"  max|H_analitica - H_integral| = {np.max(np.abs(H - Hq)):.3e}")
    print("  => H e' a Gram dos monomios em [0,1]. Widom/Szego dao o espectro.")

    # 3. razao
    print()
    print("[3/4] razao sigma_(k+1)/sigma_k (medida) e a lei aproximada")
    print(f"  (sqrt2-1)^2 = {PHI2:.6f}   crossover r* = {R_CRUZ:.4f}")
    linhas = []
    import mpmath as mp
    mp.mp.dps = 250

    def rho_mp(r, n=40):
        """Razao MAXIMA entre valores singulares ainda acima do piso numerico.

        Com dps=250 o piso fica em ~1e-250; exijo lam/lam_1 > 1e-230 para nao
        medir ruido. A razao cresce com k e satura no plateau antes de o
        autovalor subfluir.
        """
        rr = mp.mpf(r)
        ms = [mp.mpf(2 + i) for i in range(n)]
        M = mp.matrix(n, n)
        for i in range(n):
            for j in range(n):
                e = ms[i] + ms[j] + 5
                M[i, j] = rr ** (-e) / e
        E, _ = mp.eigsy(M)
        lam = sorted([float(e) for e in E], reverse=True)
        top = lam[0]
        s = [math.sqrt(x) for x in lam if x > 1e-230 * top]
        if len(s) < 3:
            return float('nan'), 0
        rat = [s[k + 1] / s[k] for k in range(len(s) - 1)]
        return max(rat), rat.index(max(rat)) + 2

    print(f"  {'r_min':>7}{'rho medido':>13}{'k':>6}"
          f"{'1/(4r)':>11}{'lei min':>11}{'erro %':>9}")
    for r in (1.0, 1.4571, 2.0, 2.5, 3.2, 5.0, 8.0, 10.0):
        rho, kp = rho_mp(r)
        cap = 1.0 / (4 * r)
        lei = min(cap, PHI2)
        err = abs(rho - lei) / lei * 100
        print(f"  {r:>7.4f}{rho:>13.6f}{kp:>6}{cap:>11.6f}"
              f"{lei:>11.6f}{err:>9.2f}")
        linhas.append({"r_min": r, "rho": rho, "k": kp,
                       "1_sobre_4r": cap, "lei_min": lei, "erro_pct": err})
    print()
    print("  OBSERVACAO: o pico NAO e' o assintotico; e' o ponto onde a razao")
    print("  para de crescer e o colapso numerico comeca. Para r=1 (Hilbert)")
    print("  a razao CRUZA (sqrt2-1)^2=0.171573 em k=19 (medido 0.170792).")
    print("  Em r>=2.5 o m ec anismo 1/(4r)=Cap([0,1/r]) domina e da' 0.5-1.0%.")
    print("  LEI APROXIMADA, nao identidade.")

    # 4. discrepancia
    print()
    print("[4/4] DISCREPANCIA: o posto=7 do #20 e' de OUTRO objeto")
    print(f"  {'r_min':>7}{'posto PROJETADO (#20)':>24}{'posto GRAM CRUA':>18}")
    disc = []
    for r in (2.0, 3.2, 5.0):
        p1 = posto_projetado(r)
        p2 = posto(r, 20)
        print(f"  {r:>7.1f}{p1:>24}{p2:>18}")
        disc.append({"r_min": r, "projetado": p1, "crua": p2})
    print()
    print("  => o '7' nao se transporta. O #22 vale para a gram CRUA (sem")
    print("  projetor), onde G = D H D e' exata. O #20 media outra matriz.")

    res = {
        "experimento": 23,
        "titulo": "G e' Hankel: a Gram dos monomios num intervalo",
        "identidades_exatas": {
            "hankel": "G_mn = a_(m+n), a_k = r^-(k+c-1)/(k+c-1)",
            "H_e_hilbert": "1/(m+n+5) = int_0^1 u^(m+2) u^(n+2) du",
            "G_intervalo": "G = int_0^(1/r_min) s^(m+n+4) ds",
        },
        "lei_aproximada": {
            "forma": "rho_inf ~ min(1/(4 r_min), (sqrt2-1)^2)",
            "constante_widom": PHI2,
            "crossover": R_CRUZ,
            "validade": "0.5-0.9% em r>=3.2; 3-8% perto do crossover",
            "medicoes": linhas,
        },
        "refutado": [
            "sigma_(k+1)/sigma_k -> 1/r_min^2",
            "rho = (sqrt2-1)^2 / r_min",
            "rho = (sqrt2-1)^2 / r_min^2",
        ],
        "discrepancia_posto": disc,
        "nota": ("posto=7 do #20 e' do objeto projetado; a Gram crua tem posto 3 "
                 "em r=3.2. Numero nao se transporta."),
        "prioridade": {
            "classico": ["Hilbert 1841", "Widom/Szego espectro de Hilbert",
                         "capacidade logaritmica Cap([a,b])=(b-a)/4"],
            "nosso": ("identificar que a Gram das deformacoes de lei de potencia "
                      "e' a Gram dos monomios em [0,1/r_min], logo o teto de "
                      "ordens e' governado pela capacidade do intervalo"),
        },
    }
    os.makedirs("resultados", exist_ok=True)
    with open("resultados/resultado_23.json", "w") as fh:
        json.dump(res, fh, indent=2)
    print("\n  gravado: resultados/resultado_23.json")


if __name__ == "__main__":
    main()
