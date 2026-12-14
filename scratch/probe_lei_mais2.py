"""#28c: o "+1" e' universal?  Desenho corrigido.

DEFEITOS DO TESTE ANTERIOR (registrados):
  1. `c` nao entrava em nada -- so' normalizava uma constante. Testar "efeito
     de c" com c ausente da funcao e' nulo por construcao.
  2. `u` sem o termo de deformacao fica sem escala: `u = sum e_j r^{p_j}`
     diverge em r grande (r^1.5) --> sigma_u = EPS*u^2 explode --> W -> 0
     --> Var -> inf. Foi o `math domain error` (log de negativo/overflow).

DESENHO CORRETO
  u(r) = sum_j e_j r^{p_j} + k_0 r^{-m}   (a deformacao AUMENTA u, mas k0 e'
        grande o suficiente para u nao zerar nem trocar de sinal)
  sigma_u = EPS * u^c   (o `c` real: a potencia do ruido. c=2 e' o exp13.)
  W = 1/sigma_u^2 = u^(-2c)/EPS^2

  Para medir o expoente, VARRER r_min com rmax FIXO e grade de densidade
  constante, e usar apenas a regiao onde `cov` e' finita e positiva.
"""
import math

import numpy as np

EPS = 1e-5

COEF = {1.5: 1.0, 0.0: 0.8, 2.0: 1.0, 1.0: 0.9, 0.5: 0.7, -1.0: 0.02}


def u_de(r, m, ps, k0=1e-3):
    u = np.zeros_like(r)
    for p in ps:
        u = u + COEF.get(p, 1.0) * r ** p
    return u + k0 * r ** (-m)


def var_k(rmin, m, ps, c=2.0, rmax=1e5, dens=60.0, k0=1e-3):
    N = max(60, int(dens * math.log(rmax / rmin)))
    r = np.geomspace(rmin, rmax, N)
    u = u_de(r, m, ps, k0)
    if np.any(u <= 0):
        return None
    W = u ** (-2 * c) / EPS ** 2
    X = np.column_stack([r ** p for p in ps] + [r ** (-m)])
    try:
        cov = np.linalg.inv(X.T @ (X * W[:, None]))
    except np.linalg.LinAlgError:
        return None
    v = float(cov[-1, -1])
    return v if (np.isfinite(v) and v > 0) else None


def exp_lim(m, ps, c=2.0, a=1e3, b=1e4, rmax=1e5):
    v1 = var_k(a, m, ps, c, rmax)
    v2 = var_k(b, m, ps, c, rmax)
    if v1 is None or v2 is None:
        return None
    return math.log(v2 / v1) / math.log(b / a)


def main():
    print("=" * 94)
    print("#28: o expoente limite de Var(k) em r_min -- qual e' a lei?")
    print("=" * 94)
    print()
    print("NOTA METODOLOGICA: a rodada anterior falhou por dois defeitos meus")
    print("(c ausente da funcao; u sem escala -> overflow). Corrigidos aqui.")
    print()

    PS = [1.5, 0.0]
    print("[a] o expoente em funcao de m, com c=2 (o do projeto exp13)")
    print("=" * 94)
    print(f"  {'m':>2}{'medido':>11}{'2m+1':>8}{'2m+2':>8}{'2m+4':>8}")
    med = {}
    for m in (2, 3, 4, 5, 6):
        v = exp_lim(m, PS, 2.0, 1e3, 1e4)
        med[m] = v
        if v is None:
            print(f"  {m:>2}{'falhou':>11}")
            continue
        print(f"  {m:>2}{v:>11.4f}{2*m+1:>8}{2*m+2:>8}{2*m+4:>8}")
    print()
    print("  Ler: se 'medido' acompanha 2m+2, o expoente e' 2m+c com c=2.")
    print("  Derivar: delta(m) = medido(m+1) - medido(m) deve ser 2.")

    print()
    print("[b] delta entre m consecutivos")
    print("=" * 94)
    ks = sorted(k for k, v in med.items() if v is not None)
    for k1, k2 in zip(ks, ks[1:]):
        print(f"  m={k1} -> {k2}: delta = {med[k2] - med[k1]:.4f}")
    print()
    print("  delta=2 => expoente linear em m com coeficiente 2. (E' o '2m'.)")

    print()
    print("[c] o expoente muda com a BASE?")
    print("=" * 94)
    bases = {
        "[1.5, 0] (projeto)": [1.5, 0.0],
        "[1.5] (1 regressor)": [1.5],
        "[2.0, 0]": [2.0, 0.0],
        "[1.5, 0.5]": [1.5, 0.5],
        "[2.0, 1.0, 0]": [2.0, 1.0, 0.0],
        "[0.5, 0]": [0.5, 0.0],
    }
    print(f"  {'base':>22}{'q':>3}{'pmax':>6}{'m=3':>10}{'m=4':>10}{'m=5':>10}")
    for nome, ps in bases.items():
        pmax = max(ps)
        cells = []
        for m in (3, 4, 5):
            v = exp_lim(m, ps, 2.0, 1e3, 1e4)
            cells.append("      --  " if v is None else f"{v:>10.4f}")
        print(f"  {nome:>22}{len(ps):>3}{pmax:>6.1f}" + "".join(cells))
    print()
    print("  Se os numeros mudam com a base, o expoente DEPENDE da base.")
    print("  Se sao os mesmos, e' universal em q e na base.")

    print()
    print("[d] o expoente muda com c (potencia do ruido)?")
    print("=" * 94)
    print(f"  {'c':>4}{'m=3':>10}{'m=4':>10}{'m=5':>10}")
    for c in (1.0, 1.5, 2.0, 3.0):
        cells = []
        for m in (3, 4, 5):
            v = exp_lim(m, PS, c, 1e3, 1e4)
            cells.append("      --  " if v is None else f"{v:>10.4f}")
        print(f"  {c:>4.1f}" + "".join(cells))
    print()
    print("  Se o expoente cresce 2 por unidade de c, o termo e' 2c.")

    print()
    print("[e] o expoente muda com o numero de pontos N (densidade)?")
    print("=" * 94)
    print(f"  {'N':>6}{'expoente (m=3)':>18}")
    for N in (60, 120, 240, 480):
        vals = []
        for lo, hi in ((1e3, 1e4), (1e4, 1e5)):
            r = np.geomspace(lo, hi, N)
            u = u_de(r, 3, PS)
            W = u ** (-4.0) / EPS ** 2
            X = np.column_stack([r ** 1.5, np.ones_like(r), r ** -3.0])
            cov = np.linalg.inv(X.T @ (X * W[:, None]))
            vals.append(float(cov[-1, -1]))
        print(f"  {N:>6}{math.log(vals[1] / vals[0]) / math.log(10):>18.4f}")
    print()
    print("  Se muda com N, o 'expoente' e' artefato da quadratura. Se nao,")
    print("  e' propriedade do modelo.")


if __name__ == "__main__":
    main()
