"""CRITICO: o #07 reportou poder de deteccao de deformacao. Mas ha um VIES:
com Kerr puro (gama=0) e eps=1e-5, o gama MEDIO ajustado e' +5.32.
O sinal que o #07 diz detectar em k=0.02 vale gama = a*k*r0^2 = 1.6.

VIES 5.32 > SINAL 1.6  =>  o "poder" medido no #07 e' o vies, nao o sinal.

Aqui: (a) quantifico, (b) acho a origem, (c) testo a correcao.
"""
import numpy as np
from scipy import stats

M = 1.5
A_VERD = 0.8
R0 = 10.0


def om_kerr(r):
    return np.sqrt(M) / (r**1.5 + A_VERD * np.sqrt(M))


def om_def(r, k):
    return np.sqrt(M) / (r**1.5 + A_VERD * (1.0 + k * (R0 / r) ** 2) * np.sqrt(M))


def z_gama(r, om, eps):
    X = np.column_stack([r**1.5, np.ones_like(r), r**-2.0])
    y = 1.0 / om
    c, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ c
    s2 = float(res @ res) / max(len(r) - 3, 1)
    cov = s2 * np.linalg.pinv(X.T @ X)
    return float(c[2]), float(c[2] / np.sqrt(cov[2, 2]))


print("=" * 80)
print("1) VIÉS ABSOLUTO vs SINAL, no grid EXATO do #07")
print("=" * 80)
r = np.geomspace(6.0, 150.0, 120)
print(f"  {'eps':>9}{'gama(Kerr)':>14}{'sd(gama)':>12}{'sinal k=.01':>13}"
      f"{'sinal k=.02':>13}{'vies/sinal':>12}")
for eps in (1e-7, 1e-6, 1e-5, 1e-4):
    rng = np.random.default_rng(11)
    gs, zs = [], []
    for _ in range(300):
        g, z = z_gama(r, om_kerr(r) + rng.normal(0, eps, r.shape), eps)
        gs.append(g)
        zs.append(z)
    s01 = A_VERD * 0.01 * R0**2
    s02 = A_VERD * 0.02 * R0**2
    print(f"  {eps:>9.0e}{np.mean(gs):>14.4f}{np.std(gs):>12.4f}"
          f"{s01:>13.3f}{s02:>13.3f}{np.mean(gs)/s02:>12.2f}")
print("\n  sinal k=0.02 = a*k*r0^2 = 0.8*0.02*100 = 1.6")
print("  Com eps=1e-5 o vies e' ~3x o sinal. Poder medido = vies. INVALIDO.")

print()
print("=" * 80)
print("2) ORIGEM: e' o vies de Jensen?  E[1/(W+e)] - 1/W = e^2/W^3")
print("=" * 80)
u = 1.0 / om_kerr(r)
print(f"  {'eps':>9}{'vies teor (gama)':>20}{'vies medido':>16}{'razao':>9}")
for eps in (1e-7, 1e-6, 1e-5, 1e-4):
    bias_u = eps**2 * u**3
    X = np.column_stack([r**1.5, np.ones_like(r), r**-2.0])
    c, *_ = np.linalg.lstsq(X, bias_u, rcond=None)
    rng = np.random.default_rng(12)
    gs = [z_gama(r, om_kerr(r) + rng.normal(0, eps, r.shape), eps)[0]
          for _ in range(200)]
    print(f"  {eps:>9.0e}{c[2]:>20.4e}{np.mean(gs):>16.4e}"
          f"{np.mean(gs)/c[2]:>9.3f}")
print("\n  razao ~1 => o vies e' JENSEN, propagado pelo ajuste. Confirmado.")

print()
print("=" * 80)
print("3) CORRECAO: ajustar em Omega (nao em u) com MQN -- evita o 1/x")
print("=" * 80)


def z_omega(r, om, eps):
    """Minimos quadrados em Omega, nao em 1/Omega. O modelo e' 1/(Xc).
       Lineariza-se invertendo: Omega*(Xc) = 1 -> nao linear.
       Usamos o truque: minimiza res em Omega = |1/(Xc) - om|."""
    X = np.column_stack([r**1.5, np.ones_like(r), r**-2.0])

    def sse(c):
        pred = 1.0 / (X @ c)
        return float(np.sum((pred - om) ** 2))

    # Gauss-Newton a partir do OLS
    c0, *_ = np.linalg.lstsq(X, 1.0 / om, rcond=None)
    c = c0.copy()
    for _ in range(60):
        W = 1.0 / (X @ c)
        res = W - om
        J = -(X * (W**2)[:, None])
        try:
            step, *_ = np.linalg.lstsq(J, -res, rcond=None)
        except np.linalg.LinAlgError:
            break
        c = c + step
        if np.max(np.abs(step)) < 1e-14:
            break
    # cov via J
    W = 1.0 / (X @ c)
    J = -(X * (W**2)[:, None])
    res = W - om
    s2 = float(res @ res) / max(len(r) - 3, 1)
    cov = s2 * np.linalg.pinv(J.T @ J)
    return float(c[2]), float(c[2] / np.sqrt(cov[2, 2]))


print(f"  {'eps':>9}{'vies em u (OLS)':>18}{'vies em Omega (MQN)':>22}{'reducao':>10}")
for eps in (1e-6, 1e-5, 1e-4):
    rng = np.random.default_rng(13)
    gu, go = [], []
    for _ in range(200):
        om = om_kerr(r) + rng.normal(0, eps, r.shape)
        gu.append(z_gama(r, om, eps)[0])
        go.append(z_omega(r, om, eps)[0])
    mu, mo = float(np.mean(gu)), float(np.mean(go))
    print(f"  {eps:>9.0e}{mu:>18.4e}{mo:>22.4e}"
          f"{(1 - abs(mo) / abs(mu)) * 100:>9.1f}%")
print("\n  Ajustar na coordenada onde o RUIDO e' aditivo remove o vies de Jensen.")
print("  A linearizacao do #07 e' exata ALGEBRICAMENTE e viesada ESTATISTICAMENTE.")
