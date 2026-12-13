"""Sonda: a causa real do fracasso NAO e' vies -- e' colinearidade.
Mede o fator de projecao pi(m) e o expoente de escala de e(m).
"""
import numpy as np

M, A_VERD, EPS = 1.5, 0.8, 1e-5


def om_kerr(r):
    return np.sqrt(M) / (r**1.5 + A_VERD * np.sqrt(M))


def pi_frac(r, m, weight=True):
    """Fracao da norma de r^-m que sobrevive a projecao fora de span{r^1.5,1}."""
    X = np.column_stack([r**1.5, np.ones_like(r)])
    du = 1.0 / r**m
    if weight:
        om = om_kerr(r)
        w = (om**2) ** 2              # pesos relativos (o 1/eps^2 cancela)
    else:
        w = np.ones_like(r)
    sw = np.sqrt(w)
    beta, *_ = np.linalg.lstsq(X * sw[:, None], du * sw, rcond=None)
    res = du - X @ beta
    return float(np.sqrt(np.sum(w * res**2) / np.sum(w * du**2)))


print("=" * 78)
print("1) pi(m): quanto de r^-m sobrevive. Sem peso vs com peso.")
print("=" * 78)
for rmin, rmax in ((6, 150), (3.2, 200), (2.5, 500)):
    r = np.geomspace(rmin, rmax, 120)
    print(f"\n  faixa [{rmin}, {rmax}]")
    print(f"  {'m':>3}{'pi sem peso':>14}{'pi com peso':>14}")
    for m in range(2, 9):
        print(f"  {m:>3}{pi_frac(r,m,False):>14.4f}{pi_frac(r,m,True):>14.4f}")

print()
print("=" * 78)
print("2) Escala de e(m): ajusta expoente de lei de potencia em (m - 1.5)")
print("=" * 78)


def e_meas(r, m, amp=1.0):
    om = om_kerr(r)
    u = 1.0 / om
    du = amp / r**m
    X = np.column_stack([r**1.5, np.ones_like(r)])
    w = (om**2 / EPS) ** 2
    sw = np.sqrt(w)
    beta, *_ = np.linalg.lstsq(X * sw[:, None], du * sw, rcond=None)
    res = du - X @ beta
    return float(np.sqrt(np.mean(w * res**2)))


r = np.geomspace(3.2, 200.0, 120)
ms = np.arange(2, 12)
es = np.array([e_meas(r, m) for m in ms])
ok = es > 0
sl = np.polyfit(ms[ok], np.log(es[ok]), 1)
print(f"  inclinacao log e vs m = {sl[0]:.4f}")
print(f"  previsto por r_eff^-(m+3) com r_eff fixo = -ln(r_eff)")
print(f"  => r_eff implicito = exp({-sl[0]:.4f}) = {np.exp(-sl[0]):.3f}")
print(f"  comparar com r_min={r[0]:.2f}, geometrico={np.sqrt(r[0]*r[-1]):.2f}")
print()
print(f"  {'m':>3}{'e medido':>13}{'e/e(2)':>11}{'rmin^-(m-2)':>15}{'razao':>9}")
e2 = es[0]
for m, e in zip(ms, es):
    prev = r[0] ** (-(m - 2))
    print(f"  {m:>3}{e:>13.4e}{e/e2:>11.4f}{prev:>15.4e}{e/e2/prev:>9.3f}")
print()
print("  Se razao ~ const, a lei e' e(m) = e(2) * rmin^-(m-2) (com correcao).")
razoes = [(e / e2) / r[0] ** (-(m - 2)) for m, e in zip(ms, es)]
print(f"  razoes: min={min(razoes):.3f} max={max(razoes):.3f} "
      f"desvio={np.std(razoes)/np.mean(razoes):.3f}")
