"""Sonda 2 (T CORRETO): T = phi^|i-j| aplicado por duas passagens O(N).

  (TV)_i = F_i + B_i - V_i,  F_i = phi F_{i-1} + V_i,  B_i = phi B_{i+1} + V_i
"""
import numpy as np

np.seterr(all="ignore")

MOM, ASPIN, EPS = 1.5, 0.8, 1e-5
R_MIN, R_MAX = 3.2, 200.0
LSPAN = float(np.log(R_MAX / R_MIN))


def desenho(N):
    return np.geomspace(R_MIN, R_MAX, N)


def base(r):
    om = np.sqrt(MOM) / (r ** 1.5 + ASPIN * np.sqrt(MOM))
    u0 = 1.0 / om
    su = EPS * u0 ** 2
    Xs = np.column_stack([r ** 1.5, np.ones_like(r)]) / su[:, None]
    return u0 / su, Xs


def T_apply(V, phi):
    """Covariancia de AR(1) unitaria: (TV)_i = sum_j phi^|i-j| V_j."""
    sq = V.ndim == 1
    if sq:
        V = V[:, None]
    N = V.shape[0]
    F = np.empty_like(V)
    F[0] = V[0]
    for i in range(1, N):          # lento mas explicito; troco por lfilter depois
        F[i] = phi * F[i - 1] + V[i]
    B = np.empty_like(V)
    B[-1] = V[-1]
    for i in range(N - 2, -1, -1):
        B[i] = phi * B[i + 1] + V[i]
    out = F + B - V
    return out[:, 0] if sq else out


def dirs(N, m_list, phi):
    """direcoes residuais e_m (norma T e norma branca) para cada m."""
    r = desenho(N)
    yw, Xs = base(r)
    Gxx = Xs.T @ Xs
    Ginv = np.linalg.inv(Gxx)
    out = {}
    for m in m_list:
        g = r ** (-m) / (EPS * (np.sqrt(MOM) / (r ** 1.5 + ASPIN * np.sqrt(MOM))) ** -2 * 0 + 1)
        # o alvo ja' vem de r**-m / su:
        su = EPS * (1.0 / (np.sqrt(MOM) / (r ** 1.5 + ASPIN * np.sqrt(MOM)))) ** 2
        g = r ** (-m) / su
        Gxg = Xs.T @ g
        b = Ginv @ Gxg
        e = g - Xs @ b
        aT = float(g @ T_apply(g, phi) - Gxg @ b)      # e'Te
        aW = float(e @ e)                               # e'e
        out[m] = (e, aT, aW)
    return out


def rel(N, lam):
    phi = float(np.exp(-(LSPAN / N) / lam))
    return phi


print(f"L = {LSPAN:.4f}\n")
print("N_eff = e'Te / (e'e/N).  Sinal constante puro: N_eff -> (1+phi)/(1-phi) ~ L/(2 lam)\n")
print(f"{'lam':>6}{'N':>7}{'phi':>9}{'N_eff(2)':>10}{'N_eff(4)':>10}{'L/2lam':>9}")
print("-" * 51)
for lam in (0.005, 0.02, 0.05, 0.2, 0.5, 1.0):
    for N in (1024, 4096, 16384):
        phi = rel(N, lam)
        d = dirs(N, [2, 4], phi)
        n2 = d[2][1] / (d[2][2] / N)
        n4 = d[4][1] / (d[4][2] / N)
        print(f"{lam:>6}{N:>7}{phi:>9.5f}{n2:>10.1f}{n4:>10.1f}{LSPAN/(2*lam):>9.1f}")
    print()

print("u_T (correlacao T) vs u branco, N=8192:")
for lam in (1e-6, 0.02, 0.05, 0.2, 0.5):
    N = 8192
    phi = rel(N, lam)
    d = dirs(N, [2, 3, 4, 5, 6], phi)
    linha = []
    for m in (2, 3, 4):
        e1, a1, w1 = d[m]
        e2, a2, w2 = d[m + 1]
        cT = float(e1 @ T_apply(e2, phi))
        R = cT / np.sqrt(a1 * a2)
        cW = float(e1 @ e2)
        Rw = cW / np.sqrt(w1 * w2)
        linha.append(f"m={m} u_T={1-R*R:.4e} u_br={1-Rw*Rw:.4e} R_T={R:+.4f}")
    print(f"  lam={lam:<8} phi={phi:.6f} | " + " | ".join(linha))
