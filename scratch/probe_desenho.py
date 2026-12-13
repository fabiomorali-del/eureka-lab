"""Sonda 3: o desenho otimo. O achado da sonda 2 diz que amostrar longe DILUI.

e^2 = (1/N) sum d_perp^2/sigma^2 ;  z = e^2 sqrt(dof/2) = s^2/(sigma^2 sqrt(2N))
com s^2 = sum d_perp^2.

Logo: para maximizar z, maximize s^2 e MINIMIZE N.
-> amostrar onde |d_perp| e' grande, nao uniformemente em log r.

d_perp(r) = d(r) - proj_span{r^1.5,1}[d] ,  d = A/r^2.
"""
import numpy as np
from scipy.optimize import minimize

SIGMA = 1e-5
A_AMP = 1.6          # nao importa a escala: otimo independe de A


def d_perp(r):
    X = np.column_stack([r**1.5, np.ones_like(r)])
    d = 1.0 / r**2
    Q, _ = np.linalg.qr(X)
    return d - Q @ (Q.T @ d)


def z_de(r, sigma=SIGMA, amp=A_AMP):
    r = np.asarray(r, float)
    dp = amp * d_perp(r)
    N = len(r)
    s2 = float(np.sum(dp**2)) / sigma**2
    return s2 / np.sqrt(2.0 * max(N - 2, 1))


print("=" * 78)
print("A) |d_perp| normalizado: onde o sinal mora?")
print("=" * 78)
print(f"  {'r':>8}{'r^1.5':>12}{'d=1/r^2':>12}{'d_perp':>12}{'|d_perp|/max':>14}")
rr = np.array([3.05, 4, 5, 6, 8, 10, 15, 20, 30, 50, 80, 120, 200, 400])
dp = d_perp(rr)
m = np.max(np.abs(dp))
for ri, d, p in zip(rr, 1 / rr**2, dp):
    print(f"  {ri:>8.2f}{ri**1.5:>12.2f}{d:>12.4f}{p:>12.5f}{abs(p)/m:>14.3f}")
print("\n  d_perp troca de sinal -> a deformacao e' DETECTAVEL mas a forma")
print("  do residuo deve ser 'bate-volta'. Mostrar onde cruza zero:")
# achar raiz
rg = np.geomspace(1.0, 500, 200000)
dpz = d_perp(rg)
s = np.where(np.sign(dpz[:-1]) != np.sign(dpz[1:]))[0]
print(f"  zeros em r = {[f'{rg[i]:.4f}' for i in s]}")

print()
print("=" * 78)
print("B) Desenho: log-uniforme vs posto nos extremos")
print("=" * 78)
N = 200


def z_loguniforme(rmin=3.05, rmax=60.0, N=N):
    return z_de(np.geomspace(rmin, rmax, N))


print(f"  log-uniforme [3.05,60], N={N}:      z = {z_loguniforme():.4e}")
for rmax in (10, 20, 30, 100):
    print(f"  log-uniforme [3.05,{rmax:>3}], N={N}:      z = {z_loguniforme(rmax=rmax):.4e}")

# desenho 2-pontos: metade perto, metade no zero de d_perp
print()
print("  Desenho de 2 RAIOS (n/2 em cada), varrendo r_longe:")
print(f"  {'r_perto':>9}{'r_longe':>10}{'z':>14}{'z/z_log':>10}")
z0 = z_loguniforme()
melhor = (-1, None, None)
for rp in (3.05, 3.5, 4.0, 5.0):
    for rl in (8, 10, 12, 15, 20, 30):
        r2 = np.concatenate([np.full(N // 2, rp), np.full(N // 2, rl)])
        z = z_de(r2)
        if z > melhor[0]:
            melhor = (z, rp, rl)
        print(f"  {rp:>9.2f}{rl:>10.1f}{z:>14.4e}{z/z0:>10.2f}")
print(f"\n  MELHOR 2-raios: r_perto={melhor[1]}, r_longe={melhor[2]}, "
      f"z={melhor[0]:.4e} ({melhor[0]/z0:.1f}x o log-uniforme)")

print()
print("=" * 78)
print("C) Otimizacao continua de 4 raios (N/4 cada)")
print("=" * 78)


def neg_z(logr):
    r = np.exp(logr)
    r = np.concatenate([np.full(N // 4, x) for x in r])
    return -np.log10(z_de(r))


best = None
for seed in range(12):
    rg_ = np.random.default_rng(seed)
    x0 = np.log(rg_.uniform(3.05, 80, 4))
    res = minimize(neg_z, x0, method="Nelder-Mead",
                   options={"maxiter": 6000, "xatol": 1e-8, "fatol": 1e-10})
    if best is None or res.fun < best.fun:
        best = res
raios = np.sort(np.exp(best.x))
z_ot = z_de(np.concatenate([np.full(N // 4, x) for x in raios]))
print(f"  raios otimos = {[f'{x:.3f}' for x in raios]}")
print(f"  z otimo      = {z_ot:.4e}")
print(f"  z log-unif   = {z0:.4e}")
print(f"  GANHO        = {z_ot/z0:.2f}x  com o MESMO N={N}")
print()
print("  (equivale a reduzir N por %.0fx no desenho ingenuo)" % (z_ot / z0) ** 2)
