"""Sonda 4: kappa = e_ingenuo^2 / e_verdadeiro^2 sob AR(1) em ln r.

E' o numero que decide tudo:
  N_det ~ e^-4  ->  infla por kappa^2
  N_id  ~ e^-2  ->  infla por kappa
  RATIO N_id/N_det -> cai por kappa
"""
import numpy as np

np.seterr(all="ignore")

MOM, ASPIN, EPS = 1.5, 0.8, 1e-5
R_MIN, R_MAX = 3.2, 200.0
LSPAN = float(np.log(R_MAX / R_MIN))


def su_de(r):
    om = np.sqrt(MOM) / (r ** 1.5 + ASPIN * np.sqrt(MOM))
    return EPS / om ** 2


def u0_de(r):
    om = np.sqrt(MOM) / (r ** 1.5 + ASPIN * np.sqrt(MOM))
    return 1.0 / om


def whiten(v, phi):
    if phi == 0.0:
        return v.copy()
    s = np.sqrt(1.0 - phi * phi)
    out = np.empty_like(v)
    out[0] = v[0] / s
    out[1:] = (v[1:] - phi * v[:-1]) / s
    return out


def ip(a, b, phi):
    """<a,b>_{T^-1} via filtro de inovacao (exato)."""
    return float(whiten(a, phi) @ whiten(b, phi))


def analise(m, N, lam):
    r = np.geomspace(R_MIN, R_MAX, N)
    phi = 0.0 if lam == 0.0 else float(np.exp(-(LSPAN / N) / lam))
    su = su_de(r)
    f = r ** (-m) / su
    # metricas
    Xraw = np.column_stack([r ** 1.5, np.ones(N)])
    Xw = np.column_stack([whiten(Xraw[:, 0] / su, phi),
                          whiten(Xraw[:, 1] / su, phi)])
    fw = whiten(f, phi)
    Q, _ = np.linalg.qr(Xw)
    ew = fw - Q @ (Q.T @ fw)
    e_t = float(ew @ ew) / N                     # <e,e>_T / N   (SNR verdadeiro)
    sup = float(ew @ ew) / float(fw @ fw)
    # ingenuo: OLS com peso 1/su^2
    w = 1.0 / su ** 2
    b = np.linalg.solve(Xraw.T @ (Xraw * w[:, None]), Xraw.T @ (f * w))
    en = f - Xraw @ b
    e_n = float(np.mean(w * en * en))            # SNR ingenuo
    cond = float(np.linalg.cond(Xw))
    return phi, e_t, e_n, sup, cond


print(f"L={LSPAN:.3f}\n")
print(f"{'lam':>6}{'m':>3}{'N':>7}{'phi':>9}{'e_t':>10}{'e_ing':>10}"
      f"{'kappa':>9}{'kappa^.5':>9}{'sup':>9}{'cond':>9}")
print("-" * 82)
for lam in (0.0, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2):
    for m in (2, 4):
        N = 5000
        phi, e_t, e_n, sup, cond = analise(m, N, lam)
        print(f"{lam:>6}{m:>3}{N:>7}{phi:>9.5f}{e_t:>10.3e}{e_n:>10.3e}"
              f"{e_n/e_t:>9.2f}{np.sqrt(e_n/e_t):>9.2f}{sup:>9.2e}{cond:>9.2e}")
    print()
