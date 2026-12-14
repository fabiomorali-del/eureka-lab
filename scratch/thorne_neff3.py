"""Sonda 3: no espaco BRANQUEADO.  Filtro de inovacao AR(1) exato, O(N).

  v_t = (x_t - phi x_{t-1})/sqrt(1-phi^2)   ->  ruido iid N(0,1)

No espaco branqueado o problema volta a ser iid com N pontos, entao a lei do #17
deve valer LITERALMENTE -- mas com e^2 e u renormalizados.  A pergunta: quanto?
"""
import numpy as np

np.seterr(all="ignore")

MOM, ASPIN, EPS = 1.5, 0.8, 1e-5
R_MIN, R_MAX = 3.2, 200.0
LSPAN = float(np.log(R_MAX / R_MIN))


def su_de(r):
    om = np.sqrt(MOM) / (r ** 1.5 + ASPIN * np.sqrt(MOM))
    return EPS / om ** 2


def whiten(v, phi):
    """x = L^{-1} v com T_ij = phi^|i-j|."""
    if phi == 0.0:
        return v.copy()
    out = np.empty_like(v)
    s = np.sqrt(1.0 - phi * phi)
    out[0] = v[0] * np.sqrt(1.0 - phi * phi) if False else v[0]
    # forma correta: v_0*sqrt(1-phi^2); v_t = (x_t - phi x_{t-1})/sqrt(1-phi^2)
    out[0] = v[0] * s
    out[1:] = (v[1:] - phi * v[:-1]) / s
    return out


def prob(N, lam, m_list=(2, 3, 4, 5)):
    r = np.geomspace(R_MIN, R_MAX, N)
    phi = float(np.exp(-(LSPAN / N) / lam))
    su = su_de(r)
    Xw = np.column_stack([whiten(r ** 1.5 / su, phi), whiten(np.ones(N) / su, phi)])
    Qx, _ = np.linalg.qr(Xw)
    res = {}
    for m in m_list:
        g = whiten(r ** (-m) / su, phi)
        eperp = g - Qx @ (Qx.T @ g)
        E = float(eperp @ eperp)
        # e^2 em unidades branqueadas: A^2 * E / N, com A escolhido para dar
        # a MESMA amplitude fisica do caso branco (mesma deformacao em y)
        res[m] = eperp
    u = {}
    for m in m_list[:-1]:
        e1, e2 = res[m], res[m + 1]
        R = float(e1 @ e2) / np.sqrt((e1 @ e1) * (e2 @ e2))
        u[m] = 1.0 - R * R
    # energia relativa: |e_perp|^2 / |g|^2 -> fator de supressao do sinal
    sup = {}
    for m in m_list:
        g = whiten(r ** (-m) / su, phi)
        sup[m] = float(res[m] @ res[m]) / float(g @ g)
    return phi, u, sup, res


print(f"L = {LSPAN:.4f}")
print("sup(m) = |e_perp,w|^2/|g_w|^2  ~ fracao da energia que sobrevive ao branqueamento\n")
print(f"{'lam':>6}{'N':>7}{'phi':>9}"
      f"{'u(2)':>11}{'u(3)':>11}{'u(4)':>11}"
      f"{'sup(2)':>10}{'sup(4)':>10}")
print("-" * 76)
for lam in (1e-6, 0.005, 0.02, 0.05, 0.2, 0.5, 2.0):
    for N in (2048, 16384):
        phi, u, sup, res = prob(N, lam)
        print(f"{lam:>6}{N:>7}{phi:>9.5f}"
              f"{u[2]:>11.4e}{u[3]:>11.4e}{u[4]:>11.4e}"
              f"{sup[2]:>10.3e}{sup[4]:>10.3e}")
    print()
