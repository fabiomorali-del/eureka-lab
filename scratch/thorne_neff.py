"""Sonda: quantas amostras EFETIVAS existem quando o ruido tem memoria?

Ruido: AR(1) nos pontos ordenados, com correlacao rho = exp(-Delta ln r / lambda).
Ou seja: lambda e' a escala de coerencia em ln r (unidade fisica, nao indice).
Logo, ao crescer N com lambda fixo, os pontos vizinhos ficam MAIS correlacionados.
"""
import numpy as np

np.seterr(all="ignore")

MOM, ASPIN, EPS = 1.5, 0.8, 1e-5
R_MIN, R_MAX = 3.2, 200.0
LSPAN = float(np.log(R_MAX / R_MIN))


def om(r):
    return np.sqrt(MOM) / (r ** 1.5 + ASPIN * np.sqrt(MOM))


def desenho(N):
    return np.geomspace(R_MIN, R_MAX, N)


def base(r):
    u0 = 1.0 / om(r)
    su = EPS * u0 ** 2
    Xs = np.column_stack([r ** 1.5, np.ones_like(r)]) / su[:, None]
    return u0, su, Xs


def T_apply(V, phi):
    sq = V.ndim == 1
    if sq:
        V = V[:, None]
    f = 1.0 / (1.0 - phi * phi)
    N = V.shape[0]
    d = np.full(N, (1.0 + phi * phi) * f)
    d[0] = f
    d[-1] = f
    out = d[:, None] * V
    off = -phi * f
    out[:-1] += off * V[1:]
    out[1:] += off * V[:-1]
    return out[:, 0] if sq else out


def dir_T(g, Xs, phi):
    Tg = T_apply(g, phi)
    TX = T_apply(Xs, phi)
    G = Xs.T @ TX
    b = np.linalg.solve(G, Xs.T @ Tg)
    e = g - Xs @ b
    a = float(e @ T_apply(e, phi))
    return e, a


def neff_table(N, lam):
    r = desenho(N)
    u0, su, Xs = base(r)
    phi = float(np.exp(-(LSPAN / N) / lam))
    out = {}
    E = {}
    for m in (2, 3, 4, 5):
        g = r ** (-m) / su
        e, a = dir_T(g, Xs, phi)
        neff = a / float(np.mean(e * e))
        out[m] = neff
        E[m] = (e, a)
    us = {}
    for m in (2, 3, 4):
        e1, a1 = E[m]
        e2, a2 = E[m + 1]
        c = float(e1 @ T_apply(e2, phi))
        R = c / np.sqrt(a1 * a2)
        us[m] = 1.0 - R * R
    return out, us, phi


print(f"L = ln({R_MAX}/{R_MIN}) = {LSPAN:.4f}")
print("predito para sinal CONSTANTE: neff = 1 + (N-1) tanh(L/(2 N lambda))\n")

for lam in (0.005, 0.01, 0.02, 0.05, 0.2, 0.5, 1.0, 2.0):
    for N in (512, 2048, 8192):
        nf, us, phi = neff_table(N, lam)
        pred = 1 + (N - 1) * np.tanh(LSPAN / (2 * N * lam))
        print(f"lam={lam:>5} N={N:>5} phi={phi:.6f} L/2lam={LSPAN/(2*lam):>8.1f} "
              f"pred_const={pred:>8.1f} | "
              + " ".join(f"neff{m}={nf[m]:>7.1f}" for m in (2, 3, 4, 5)))
    print()

print("u_T(m) para lam=0.05, N=8192:")
nf, us, phi = neff_table(8192, 0.05)
for m, v in us.items():
    print(f"  m={m} u_T={v:.4e}   1/(2m+7)^2={1/(2*m+7)**2:.4e}")
