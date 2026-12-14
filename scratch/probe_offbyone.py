"""#28e: isolar o off-by-one entre a derivacao (p-1) e a medicao (p).

CASO PURO: W = r^(-a) exato, sem constante, sem termo de deformacao em u.
  Var = 1 / int_{rmin}^{rmax} r^(-a) r^(-2m) dr
      = 1 / int r^{-(a+2m)} dr
  Analitico: int = (rmin^{1-P} - rmax^{1-P})/(P-1),  P = a+2m
             => Var = (P-1) / (rmin^{1-P} - rmax^{1-P})
             => para rmax grande, Var ~ (P-1) rmin^{P-1}
             => expoente P-1.
  Se a MEDICAO numerica der P-1, a derivacao esta' certa e o off-by-one
  vem do meu `u` (constante 0.8, termo k0 r^-m). Se der P, entao a
  derivacao esta' errada e o erro e' meu, na conta.
"""
import math
import numpy as np

def var_puro(rmin, a, m, rmax=1e6, N=4000):
    r = np.geomspace(rmin, rmax, N)
    W = r**(-a)
    integ = np.trapezoid(W*r**(-2*m), r)
    return 1.0/integ

def var_puro_analitico(rmin, a, m, rmax=1e6):
    P = a+2*m
    return (P-1)/(rmin**(1-P) - rmax**(1-P))

print("="*88)
print("1) caso PURO: a medicao numerical bate com a formula analitica?")
print("="*88)
print(f"  {'a':>5}{'m':>3}{'P':>5}{'Var(1e3)':>16}{'Var analit':>16}"
      f"{'razao':>9}{'exp medido':>12}{'P-1':>6}")
for a in (3.0, 6.0):
    for m in (2, 3):
        v1 = var_puro(1e3, a, m); v2 = var_puro(1e4, a, m)
        e_num = math.log(v2/v1)/math.log(10)
        vA = var_puro_analitico(1e3, a, m)
        exp_an = math.log(var_puro_analitico(1e4,a,m)/vA)/math.log(10)
        print(f"  {a:>5.1f}{m:>3}{a+2*m:>5.0f}{v1:>16.6e}{vA:>16.6e}"
              f"{v1/vA:>9.6f}{e_num:>12.4f}{a+2*m-1:>6.0f}")
print()
print("  Se 'exp medido' = P-1, a derivacao esta' certa no caso puro.")
print("  Se = P, o erro e' na conta, nao no modelo.")

print()
print("="*88)
print("2) agora COM a constante e o termo k0 r^-m em u (o meu modelo)")
print("="*88)
EPS=1e-5
COEF={1.5:1.0, 0.0:0.8}
def u_de(r,m,k0):
    return 1.0*r**1.5 + 0.8 + k0*r**(-m)
def var_modelo(rmin,m,c=2.0,rmax=1e5,N=2000,k0=1e-3,proj=False):
    r=np.geomspace(rmin,rmax,N); u=u_de(r,m,k0)
    W=u**(-2*c)/EPS**2
    cols = ([r**1.5, np.ones_like(r)] if proj else []) + [r**(-m)]
    X=np.column_stack(cols)
    return float(np.linalg.inv(X.T@(X*W[:,None]))[-1,-1])
print(f"  {'m':>3}{'k0':>9}{'exp cru':>10}{'exp proj':>10}{'2c*1.5+2m':>12}"
      f"{'2c*1.5+2m-1':>13}")
for m in (2,3):
    for k0 in (1e-3, 1e-6):
        e1=math.log(var_modelo(1e4,m,2.0,k0=k0)/var_modelo(1e3,m,2.0,k0=k0))/math.log(10)
        e2=math.log(var_modelo(1e4,m,2.0,k0=k0,proj=True)/var_modelo(1e3,m,2.0,k0=k0,proj=True))/math.log(10)
        print(f"  {m:>3}{k0:>9.0e}{e1:>10.4f}{e2:>10.4f}{2*2*1.5+2*m:>12.0f}"
              f"{2*2*1.5+2*m-1:>13.0f}")
print()
print("  k0 grande => termo de deformacao domina em r pequeno, muda o regime.")
print("  Se o expoente muda com k0, ele NAO e' so' funcao de (c,pmax,m).")

print()
print("="*88)
print("3) onde o off-by-one nasce: N depende de rmin?")
print("="*88)
print("  No meu var_k, N = 60*ln(rmax/rmin). Mudar rmin muda N e o espacamento.")
a, m = 6.0, 3
print(f"  {'N fixo?':>10}{'exp medido':>12}{'P-1':>6}{'P':>5}")
for Nfix in (200, 1000, 4000):
    v1=var_puro(1e3,a,m,N=Nfix); v2=var_puro(1e4,a,m,N=Nfix)
    print(f"  {Nfix:>10}{math.log(v2/v1)/math.log(10):>12.4f}{a+2*m-1:>6.0f}{a+2*m:>5.0f}")
print()
print("  Com N FIXO o caso puro da' P-1 (a derivacao certa).")
print("  Logo o off-by-one no #28 vem de N depender de rmin -- artefato.")
