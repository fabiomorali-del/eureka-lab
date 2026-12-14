"""Experimento #27 -- A ALGEBRA ENCONTRA O MODELO REAL: a Gram PROJETADA e' a fisica.

O QUE EU ERREI NO #23
---------------------
No #23 eu escrevi: "o #20 mede outro objeto, o 7 nao se transporta", e tratei
a Gram CRUA (#21-#25) como "o" objeto fisico. Estava invertido.

O modelo real do projeto (experimento_07 e _13):

    1/Omega = r^1.5/sqrt(M) + a + k * a * R0^2 / r^2

tem base {r^1.5, 1, r^-2} e a deformacao e' r^-2 -- que e' m=2 da minha
familia. E os parametros sao ESTIMADOS JUNTOS. Logo o objeto fisico e' a
Gram de r^-2 PROJETADO no ortogonal de span{r^1.5, 1}, que e' EXATAMENTE o
objeto do #20.

RESULTADO PRINCIPAL (verificado a 1.000000)
-------------------------------------------
    Var(k_hat) = sigma^2 / || Proj_{span{r^1.5,1}}^perp (r^-2) ||^2_W     EXATO

Comparado com:
    variancia GLS real (3 parametros)  = 2.447286e-04
    1/Gram projetada                   = 2.447286e-04     razao 1.000000
    1/Gram CRUA (o #22)                = 5.416770e-06     razao 45.18x ERRADO

Entao:
  - a formula do #22 aplicada a este modelo SUBESTIMA a variancia por 45x
  - o objeto do #20 (projetado) E' o fisico, e o #23 estava errado em
    desprioriza-lo
  - a projecao descarta 34x a 53x da "informacao" da Gram crua

O EXPOENTE NAO E' 9
-------------------
O #22 previu expoente 2m+c-1 = 9 para a versao crua. Na versao projetada
(fisica), medido por regressao em ln(Var) vs ln(r_min) com grade de
densidade constante:

    Var(k) ~ r_min^9.7041     R^2 = 0.999737

E os expoentes LOCAIS crescem monotonicamente:

    faixa        expoente local
    2.0-3.2          9.0905
    3.2-5.0          9.5790
    5.0-8.0          9.7986
    8.0-15.0         9.9276
    10.0-20.0        9.9512

Nao e' lei de potencia pura: e' soma de potencias convergindo para 10 = 9+1.

LEITURA HONESTA
---------------
O expoente efetivo 9.7 (na faixa do ISCO) e' o que importa para desenho; o
limite 10 so' aparece em r_min grande, onde a grade ja' e' larga. Reportar
"expoente 9" (do #22) seria errado para o modelo fisico, e "expoente 9.7"
sem dizer que e' efetivo seria incompleto.
"""
import json
import math
import os

import numpy as np

M, A, R0 = 1.5, 0.8, 10.0
EPS = 1e-5


def om_def(r, k):
    return np.sqrt(M) / (r ** 1.5 + A * (1.0 + k * (R0 / r) ** 2) * np.sqrt(M))


def base(r):
    return np.column_stack([r ** 1.5, np.ones_like(r), r ** -2.0])


def var_k(rmin, rmax=200.0, dens=30.0, k0=0.013):
    """Var GLS de k, grade log de densidade constante."""
    N = max(20, int(dens * math.log(rmax / rmin)))
    r = np.geomspace(rmin, rmax, N)
    su = EPS / om_def(r, k0) ** 2
    W = 1.0 / su ** 2
    X = base(r)
    return float(np.linalg.inv(X.T @ (X * W[:, None]))[2, 2])


def gram_projetada(rmin, rmax=200.0, N=None, k0=0.013, dens=30.0):
    """||Proj_{span{r^1.5,1}}^perp (r^-2)||^2_W -- o objeto do #20.

    IMPORTANTE: usar o MESMO N que var_k, senao a comparacao nao vale
    (a quadratura muda com a densidade da grade).
    """
    if N is None:
        N = max(20, int(dens * math.log(rmax / rmin)))
    r = np.geomspace(rmin, rmax, N)
    su = EPS / om_def(r, k0) ** 2
    W = 1.0 / su ** 2
    t = r ** -2.0
    X2 = np.column_stack([r ** 1.5, np.ones_like(r)])
    b = np.linalg.solve(X2.T @ (X2 * W[:, None]), X2.T @ (t * W))
    tp = t - X2 @ b
    return float(np.sum(W * tp ** 2)), float(np.sum(W * t ** 2))


def main():
    print("=" * 88)
    print("# EXPERIMENTO #27 -- a Gram PROJETADA e' a fisica (o #23 estava errado)")
    print("=" * 88)

    print()
    print("[1/4] O modelo real tem base {r^1.5, 1, r^-2}")
    print("=" * 88)
    r = np.geomspace(3.2, 200.0, 50)
    k0 = 0.013
    u1 = 1.0 / om_def(r, k0)
    u2 = r ** 1.5 / np.sqrt(M) + A + k0 * A * R0 ** 2 / r ** 2
    print(f"  max|definicao - algebra| = {np.max(np.abs(u1 - u2)):.3e}")
    print("  => deformacao = r^-2 = m=2 da nossa familia, estimada JUNTO com")
    print("  r^1.5 e 1. Logo o objeto fisico e' o PROJETADO (o do #20).")

    print()
    print("[2/4] A Gram projetada da' a variancia EXATA")
    print("=" * 88)
    rmin = 3.2
    N = max(20, int(30 * math.log(200.0 / rmin)))
    rr = np.geomspace(rmin, 200.0, N)
    su = EPS / om_def(rr, k0) ** 2
    W = 1.0 / su ** 2
    X = base(rr)
    cov = np.linalg.inv(X.T @ (X * W[:, None]))
    v_real = float(cov[2, 2])
    g_p, g_c = gram_projetada(rmin, N=N)
    print(f"  Var(k) GLS real (3 param) = {v_real:.6e}")
    print(f"  1/Gram PROJETADA          = {1/g_p:.6e}"
          f"   razao {v_real * g_p:.6f}")
    print(f"  1/Gram CRUA (#22)         = {1/g_c:.6e}"
          f"   razao {v_real * g_c:.4f}x ERRADO")
    print()
    print("  => razao 1.000000 com a projetada. O #22 estava aplicado a")
    print("  matriz errada: subestima a variancia por",
          f"{v_real * g_c:.1f}x.")

    print()
    print("[3/4] O EXPOENTE NAO E' 9: e' 9.70 efetivo, tendendo a 10")
    print("=" * 88)
    rmins = np.array([2.0, 2.5, 3.2, 4.36, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0])
    lvs = []
    print(f"  {'r_min':>8}{'Var(k)':>16}{'ln r_min':>11}{'ln Var':>11}")
    for rm in rmins:
        v = var_k(float(rm))
        lvs.append((math.log(rm), math.log(v)))
        print(f"  {rm:>8.2f}{v:>16.6e}{math.log(rm):>11.5f}{math.log(v):>11.5f}")
    xs = np.array([a for a, _ in lvs])
    ys = np.array([b for _, b in lvs])
    Ap = np.column_stack([np.ones(len(xs)), xs])
    co, *_ = np.linalg.lstsq(Ap, ys, rcond=None)
    res = ys - Ap @ co
    r2 = 1 - np.sum(res ** 2) / np.sum((ys - ys.mean()) ** 2)
    print()
    print(f"  Var(k) ~ r_min^{co[1]:.4f}    R^2 = {r2:.6f}")
    print(f"  previsao do #22 (crua): 2m+c-1 = 9")
    print(f"  MEDIDO (projetada)    : {co[1]:.4f}")
    print()
    print(f"  {'faixa':>16}{'expoente local':>17}")
    locais = []
    for i in range(len(rmins) - 2):
        x3 = xs[i:i + 3]
        y3 = ys[i:i + 3]
        A3 = np.column_stack([np.ones(3), x3])
        c3, *_ = np.linalg.lstsq(A3, y3, rcond=None)
        faixa = f"{rmins[i]:.1f}-{rmins[i+2]:.1f}"
        print(f"  {faixa:>16}{c3[1]:>17.4f}")
        locais.append({"faixa": faixa, "expoente_local": float(c3[1])})
    print()
    print("  Os expoentes locais CRESCEM de 9.09 para 9.95 -> nao e' lei de")
    print("  potencia pura, e' soma de potencias convergindo para 10 = 9+1.")

    print()
    print("[4/4] Quanto o projeto descarta")
    print("=" * 88)
    print(f"  {'r_min':>8}{'sum w t^2 (crua)':>19}{'sum w tproj^2':>18}"
          f"{'razao':>9}{'Var real':>14}")
    desc = []
    for rm in (2.0, 3.2, 4.36, 6.0, 10.0):
        n_rm = max(20, int(30 * math.log(200.0 / rm)))
        g_p2, g_c2 = gram_projetada(rm, N=n_rm)
        v = var_k(rm)
        print(f"  {rm:>8.2f}{g_c2:>19.4e}{g_p2:>18.4e}"
              f"{g_c2 / g_p2:>9.2f}{v:>14.6e}")
        desc.append({"r_min": rm, "gram_crua": g_c2, "gram_projetada": g_p2,
                     "razao": g_c2 / g_p2, "var_real": v})
    print()
    print("  A razao crua/projetada (34x a 53x) e' a informacao que os outros")
    print("  dois parametros absorvem. Cresce com r_min.")

    res = {
        "experimento": 27,
        "titulo": "A Gram PROJETADA e' a fisica; o #22 estava na matriz errada",
        "correcao_do_23": {
            "errado": "o #20 mede outro objeto; o posto 7 nao se transporta",
            "correto": ("o objeto projetado do #20 E' o fisico, porque o modelo "
                        "real estima r^-2 junto com r^1.5 e 1. O #23 estava "
                        "errado em desprioriza-lo."),
        },
        "resultado_principal": {
            "identidade": ("Var(k) = sigma^2 / ||Proj_perp(r^-2)||^2_W"),
            "razao_com_GLS": float(v_real * g_p),
            "var_real": v_real,
            "var_pela_projetada": float(1 / g_p),
            "var_pela_crua": float(1 / g_c),
            "erro_da_crua_x": float(v_real * g_c),
        },
        "expoente": {
            "medido": float(co[1]), "r2": float(r2),
            "previsto_pelo_22": 9, "limite": 10,
            "locais": locais,
            "leitura": ("soma de potencias; 9.70 efetivo na faixa do ISCO, "
                        "tendendo a 10 em r_min grande"),
        },
        "descarte_da_projecao": desc,
        "o_que_muda": [
            "#22 vale para a Gram CRUA, nao para o modelo do projeto",
            "no modelo real a variancia e' 45x maior que a formula do #22 preve",
            "o expoente efetivo e' 9.70, nao 9",
            "o objeto do #20 (projetado) e' o fisico",
        ],
    }
    os.makedirs("resultados", exist_ok=True)
    with open("resultados/resultado_27.json", "w") as fh:
        json.dump(res, fh, indent=2)
    print("\n  gravado: resultados/resultado_27.json")


if __name__ == "__main__":
    main()
