"""LEI NOVA: o espectro de detectabilidade de novas fisicas em buracos negros.

NAO e' "quebrar a lei da fisica". E' derivar uma lei sobre o que pode ser visto.

SETUP
-----
Na coordenada exata do #07:  u(r) = 1/Omega = r^{3/2}/sqrt(M) + a  [+ deformacao]
Familia medida = span{r^{3/2}, 1}.  Deformacao generica: delta_u = A / r^m.

Ruido: epsilon ABSOLUTO em Omega  =>  sigma_u = epsilon/Omega^2 = epsilon u^2.
SNR por ponto = delta_u/sigma_u = (A/r^m)/(epsilon u^2) ~ A M/(epsilon r^{m+3}).

LEI CONJETURADA (assintotica, amostragem log-uniforme em [rmin,rmax]):
    e(m) = (A M / epsilon) * rmin^{-(m+3)} / sqrt(L (2m+6)),   L = ln(rmax/rmin)
  => cada +1 em m custa rmin^2 em sinal. HIERARQUIA.

Este script VERIFICA a lei numericamente, mede o fator de projecao pi_m,
confirma o ponto cego, e compara coordenada exata (u) vs coordenada ingenua (y).
"""
import numpy as np

M = 1.5
A_SPIN = 0.8
R0 = 10.0
EPS = 1e-5
R_MIN, R_MAX, N = 3.2, 200.0, 60


def om_kerr(r):
    return np.sqrt(M) / (r**1.5 + A_SPIN * np.sqrt(M))


def e_u(r, m, amp, eps=EPS, weighted=True):
    """e na coordenada exata u=1/Omega, deformacao delta_u = amp/r^m."""
    om = om_kerr(r)
    u = 1.0 / om
    du = amp / r**m
    X = np.column_stack([r**1.5, np.ones_like(r)])
    if weighted:
        w = (om**2 / eps) ** 2          # 1/sigma_u^2, sigma_u = eps/Omega^2
        sw = np.sqrt(w)
        Xw, yw = X * sw[:, None], du * sw
        beta, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
        res = du - X @ beta
        e2 = float(np.mean(w * res**2))
    else:
        beta, *_ = np.linalg.lstsq(X, du, rcond=None)
        res = du - X @ beta
        su = eps * u**2
        e2 = float(np.mean((res / su) ** 2))
    return float(np.sqrt(e2))


def pi_m(r, m, weighted=True):
    """Fracao da norma de r^-m que sobrevive a projecao (o resto e' absorvido)."""
    om = om_kerr(r)
    X = np.column_stack([r**1.5, np.ones_like(r)])
    du = 1.0 / r**m
    if weighted:
        w = (om**2 / EPS) ** 2
        sw = np.sqrt(w)
        Xw, yw = X * sw[:, None], du * sw
        beta, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
        res = du - X @ beta
        num = float(np.sum(w * res**2))
        den = float(np.sum(w * du**2))
    else:
        beta, *_ = np.linalg.lstsq(X, du, rcond=None)
        res = du - X @ beta
        num = float(np.sum(res**2))
        den = float(np.sum(du**2))
    return float(np.sqrt(num / den))


r = np.geomspace(R_MIN, R_MAX, N)
A_AMP = 1.0
L = np.log(R_MAX / R_MIN)

print("=" * 80)
print("A) A LEI: e(m) vs formula e = (A M/eps) rmin^-(m+3)/sqrt(L(2m+6))")
print("=" * 80)
print(f"  rmin={R_MIN}, rmax={R_MAX}, N={N}, L={L:.4f}, eps={EPS:.0e}")
print(f"  {'m':>3}{'e medido':>13}{'e lei':>13}{'razao':>8}{'pi_m':>8}"
      f"{'e/eps(2)':>10}{'previsto':>10}")
e2 = e_u(r, 2, A_AMP)
for m in range(2, 11):
    em = e_u(r, m, A_AMP)
    lei = (A_AMP * M / EPS) * R_MIN ** (-(m + 3)) / np.sqrt(L * (2 * m + 6))
    prev_ratio = R_MIN ** (-(m - 2)) * np.sqrt(10.0 / (2 * m + 6))
    print(f"  {m:>3}{em:>13.4e}{lei:>13.4e}{em/lei:>8.3f}{pi_m(r,m):>8.3f}"
          f"{em/e2:>10.4f}{prev_ratio:>10.4f}")
print("\n  pi_m -> 1 para m grande (deformacao ortogonal). Para m=2 a projecao")
print("  absorve parte -- o resto e' sinal liquido.")

print()
print("=" * 80)
print("B) PONTO CEGO EXATO: Kerr com (M',a') diferente -> e deve ser 0")
print("=" * 80)
u0 = 1.0 / om_kerr(r)
for Mp, ap in ((1.5, 0.8), (1.9, 0.8), (1.5, 0.45), (2.4, 0.2)):
    om_p = np.sqrt(Mp) / (r**1.5 + ap * np.sqrt(Mp))
    du = 1.0 / om_p - u0
    X = np.column_stack([r**1.5, np.ones_like(r)])
    w = ((1.0 / om_p) ** 2 / EPS) ** 2
    sw = np.sqrt(w)
    beta, *_ = np.linalg.lstsq(X * sw[:, None], du * sw, rcond=None)
    res = du - X @ beta
    e = np.sqrt(np.mean(w * res**2))
    print(f"  M'={Mp:<4} a'={ap:<4}  e = {e:.3e}  "
          f"-> {'CEGO (0)' if e < 1e-6 else 'visivel'}")
print("\n  Todo (M',a') cai em span{r^1.5,1}. O ponto cego e' EXATAMENTE a")
print("  degenerescencia massa-spin. Nenhuma outra fisica e' exatamente invisivel.")

print()
print("=" * 80)
print("C) COORDENADA EXATA (u) vs INGENUA (y=sqrt(f)) -- mesma deformacao fisica")
print("=" * 80)
print("  Hayward em u: delta_u = a*k*r0^2/r^2  -> m=2 (o MAIS detectavel).")
print(f"  {'k':>6}{'e_u (m=2)':>14}{'e_y (familia2 2p)':>20}{'ganho':>9}")
SIGMA_Y = 0.0015          # o ruido do #01/#02/#04/#09, para comparar com o #09
A3 = 1.0                  # termo 1/r^3 da familia2


def familia2(rr, rs, a3):
    return np.sqrt(np.clip(1.0 - rs / rr + a3 / rr**3, 0.0, None))


def e_y(ampp, eps_y=SIGMA_Y, n=20000):
    """e na coordenada y=sqrt(f) para uma deformacao que entra como A/r^2 em u."""
    rr = np.geomspace(R_MIN, R_MAX, n)
    # gera Omega equivalente: u = u_kerr + A/r^2 -> Omega = 1/u -> f = Omega^2
    u = 1.0 / om_kerr(rr) + ampp / rr**2
    om = 1.0 / u
    y = om
    from scipy.optimize import curve_fit
    p, _ = curve_fit(familia2, rr, y, p0=[3.0, 1.0], maxfev=400000)
    res = y - familia2(rr, *p)
    return float(np.sqrt(np.mean(res**2)) / eps_y)


for k in (0.005, 0.01, 0.02, 0.05):
    ak = A_SPIN * k * R0**2
    eu = e_u(r, 2, ak)
    ey = e_y(ak)
    print(f"  {k:>6.3f}{eu:>14.4e}{ey:>20.4e}{eu/ey:>9.2f}x")
print("\n  (e_u usa eps=1e-5 absoluto em Omega; e_y usa sigma_y=0.0015 como no #09)")
print("  Ganho > 1 = a coordenada exata ve MAIS, com o MESMO dado.")
