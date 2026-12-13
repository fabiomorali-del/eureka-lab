"""Sonda 5: o teste de gama do #07 vaza falso positivo?
Reproduz exatamente o #07 (OLS nao-ponderado em u=1/Omega, ruido em Omega)
e conta FP, depois compara com WLS (pesos corretos) e com correcao de Jensen.
"""
import numpy as np

M = 1.5
A_VERD = 0.8
R0 = 10.0


def om_kerr(r, a=A_VERD, M=M):
    return np.sqrt(M) / (r**1.5 + a * np.sqrt(M))


def ajustar_ols(r, om):
    X = np.column_stack([r**1.5, np.ones_like(r), r**-2.0])
    y = 1.0 / om
    c, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ c
    s2 = float(res @ res) / max(len(r) - 3, 1)
    cov = s2 * np.linalg.pinv(X.T @ X)
    return c, cov


def ajustar_wls(r, om, eps):
    """WLS com pesos 1/sigma_u^2, sigma_u = eps/Omega^2 = eps*u^2."""
    X = np.column_stack([r**1.5, np.ones_like(r), r**-2.0])
    y = 1.0 / om
    su = eps * y**2                      # sigma_u = eps * u^2
    w = 1.0 / su**2
    Xw = X * np.sqrt(w)[:, None]
    yw = y * np.sqrt(w)
    c, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
    res = (y - X @ c) * np.sqrt(w)
    s2 = float(res @ res) / max(len(r) - 3, 1)
    cov = s2 * np.linalg.pinv(Xw.T @ Xw)
    return c, cov


print("=" * 78)
print("FP do teste de gama com Kerr puro (deformacao ZERO) -- OLS do #07")
print("=" * 78)
r = np.geomspace(6.0, 150.0, 120)
N = 400
print(f"  {'eps':>10}{'FP OLS':>12}{'FP WLS':>12}{'gama medio OLS':>16}{'gama medio WLS':>16}")
for eps in (1e-7, 1e-6, 1e-5, 1e-4, 1e-3):
    fp_o = fp_w = 0
    gs_o, gs_w = [], []
    rng = np.random.default_rng(2024)
    for _ in range(N):
        om = om_kerr(r) + rng.normal(0.0, eps, r.shape)
        co, cvo = ajustar_ols(r, om)
        zo = co[2] / np.sqrt(cvo[2, 2])
        if abs(zo) > 2.58:
            fp_o += 1
        gs_o.append(co[2])
        cw, cvw = ajustar_wls(r, om, eps)
        zw = cw[2] / np.sqrt(cvw[2, 2])
        if abs(zw) > 2.58:
            fp_w += 1
        gs_w.append(cw[2])
    print(f"  {eps:>10.0e}{fp_o/N:>11.1%}{fp_w/N:>12.1%}"
          f"{np.mean(gs_o):>16.3e}{np.mean(gs_w):>16.3e}")
print("\n  gama verdadeiro = 0. Qualquer gama medio != 0 e' VIES.")
print()
print("=" * 78)
print("O vies do OLS deve crescer como eps^2 (Jensen). Checar expoente:")
print("=" * 78)
for eps in (1e-6, 1e-5, 1e-4):
    om = om_kerr(r) + np.random.default_rng(9).normal(0.0, eps, r.shape)
    co, _ = ajustar_ols(r, om)
    print(f"  eps={eps:.0e}  gama={co[2]:+.4e}  gamma/eps^2={co[2]/eps**2:+.4e}")
