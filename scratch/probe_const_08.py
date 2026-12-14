"""#31b: o desvio constante ~0.83 vem da constante C=0.8 em u?

Nos testes anteriores eu usei u = sum r^p + k r^-m, SEM a constante 0.8.
Mas o desvio apareceu igual (~0.83) com c=0.

Com c=0, W=1 e Var = 1/sum r^(-2m) sobre [rmin, rmax]:
  sum_{grade} r^(-2m) ~ N * int r^(-2m) dr / span
  Var ~ rmin^(2m-1) exato no continuo.
Mas numa GRADE DISCRETA com densidade log-uniforme, a soma de Riemann
tem erro sistematico O(1) no expoente aparente -- porque a soma discreta
nao e' a integral.

TESTAR: aumentar N e ver se o 0.83 vai a zero. Se vai, e' artefato de
discretizacao (de novo!). Se nao vai, e' a constante C.
"""
import math
import numpy as np

def beta_discreto(m, c, ps, lo, hi, N, C=0.0):
    """Sem ruido (c=0) ou com ruido; grade com N pontos FIXO."""
    r = np.geomspace(lo, hi, N)
    u = np.zeros_like(r)
    for p in ps: u += r**p
    if C: u += C
    u += 1e-3*r**(-m)
    lW = -2*c*np.log(u)
    W = np.exp(lW)
    X = np.column_stack([r**p for p in ps] + [r**(-m)])
    return float(np.linalg.inv(X.T@(X*W[:,None]))[-1,-1])

def beta(m,c,ps,N,C=0.0):
    return math.log(beta_discreto(m,c,ps,1e4,1e5,N,C)/beta_discreto(m,c,ps,1e3,1e4,N,C))/math.log(10)

print("="*92)
print("1) sem ruido (c=0): o desvio de 0.83 vai a zero com N?")
print("="*92)
print(f"  {'N':>7}{'beta medido':>14}{'2m-1':>8}{'desvio':>10}")
for N in (200, 800, 3200, 12800, 51200, 200000):
    b = beta(3, 0.0, [1.5,0.0], N)
    print(f"  {N:>7}{b:>14.4f}{5:>8}{b-5:>10.4f}")
print()
print("  Se o desvio encolhe com N, e' artefato de discretizacao.")

print()
print("="*92)
print("2) com constante C=0.8: o desvio MUDA com N?")
print("="*92)
print(f"  {'N':>7}{'C=0.0':>12}{'C=0.8':>12}{'C=2.0':>12}")
for N in (3200, 12800, 51200, 200000):
    r=[]
    for C in (0.0, 0.8, 2.0):
        r.append(beta(3,0.0,[1.5,0.0],N,C))
    print(f"  {N:>7}" + "".join(f"{x:>12.4f}" for x in r))
print()
print("  Se C muda o beta e N nao, o termo e' estrutural (da constante).")
print("  Se ambos encolhem com N, e' discretizacao.")

print()
print("="*92)
print("3) com ruido (c=2): quanto do desvio e' discretizacao?")
print("="*92)
print(f"  {'N':>7}{'beta':>12}{'2m-1+2c*1.5':>15}{'desvio':>10}")
for N in (3200, 12800, 51200, 200000):
    b = beta(3,2.0,[1.5,0.0],N)
    print(f"  {N:>7}{b:>12.4f}{11:>15}{b-11:>10.4f}")
print()
print("  Se o desvio e' o mesmo de c=0, ele nao depende do ruido --")
print("  e' puramente geometrico/discretizacao.")
