"""A LEI DE PRECISAO (consequencia exata da congruencia, sem precisar H^-1).

Para o estimador GLS com covariancia sigma^2 G:
    Var(c_hat) = sigma^2 G^-1
e G = D H D  =>  G^-1 = D^-1 H^-1 D^-1
Logo a DIAGONAL:
    (G^-1)_mm = r_min^(2(m+(c-1)/2)) * (H^-1)_mm
O fator r_min^(2m+c-1) e' EXATO e independe de H.

    Var(c_hat_m) = sigma^2 * r_min^(2m+c-1) * (H^-1)_mm

Ou seja: a precisao da ordem m decai como r_min^(2m) -- EXATAMENTE, sem
aproximacao. Dobrar m quadruplica o expoente.

Verificar: a razao (G^-1)_mm / r_min^(2m+c-1) deve ser INDEPENDENTE de r_min.
"""
import numpy as np
from math import prod

def G_exata(rmin, ms, c=6.0):
    e = ms[:,None] + ms[None,:] + c - 1.0
    return rmin**(-e)/e

ms = np.arange(2, 12, dtype=float)
c = 6.0
print("="*84)
print("1) (G^-1)_mm / r_min^(2m+c-1) e' independente de r_min?")
print("="*84)
rmins = [1.0, 2.0, 3.2, 5.0, 10.0, 30.0]
tabela = {}
for r in rmins:
    Gin = np.linalg.inv(G_exata(r, ms, c))
    tabela[r] = np.diag(Gin)

print(f"  {'m':>4}" + "".join(f"{'r='+str(r):>13}" for r in rmins) + f"{'max/min':>10}")
for i, m in enumerate(ms):
    vals = [tabela[r][i]/r**(2*m+c-1) for r in rmins]
    print(f"  {m:>4.0f}" + "".join(f"{v:>13.4e}" for v in vals)
          + f"{max(vals)/min(vals):>10.3f}")

print()
print("="*84)
print("2) entao Var(c_m) ~ r_min^(2m+c-1) * const -- medir o expoente por regressao")
print("="*84)
print(f"  {'m':>4}{'expoente medido':>18}{'2m+c-1 exato':>15}{'erro':>8}")
for i, m in enumerate(ms):
    xs = np.log(rmins)
    ys = np.log([tabela[r][i] for r in rmins])
    A = np.column_stack([np.ones(len(xs)), xs])
    co,*_ = np.linalg.lstsq(A, ys, rcond=None)
    exato = 2*m+c-1
    print(f"  {m:>4.0f}{co[1]:>18.5f}{exato:>15.0f}{abs(co[1]-exato):>8.1e}")

print()
print("="*84)
print("3) a consequencia de desenho: fator de melhoria ao baixar r_min")
print("="*84)
print("  Var(c_m) cai por (r1/r2)^(2m+c-1) ao ir de r1 para r2")
print(f"  {'m':>4}{'3.2 -> 1.0':>14}{'3.2 -> 2.0':>14}{'(r_min=3.2 e ISCO)':>22}")
for m in (2,4,6,8):
    f1 = (3.2/1.0)**(2*m+c-1); f2 = (3.2/2.0)**(2*m+c-1)
    print(f"  {m:>4.0f}{f1:>14.3e}{f2:>14.3e}{'':>22}")
print()
print("  Nao ha como contornar: o expoente cresce com m a taxa 2 por ordem.")
