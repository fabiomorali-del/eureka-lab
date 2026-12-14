"""#28b: o "+1" e' universal? Testar em c, em m, e na BASE.

Do probe anterior: beta_lim = 2m+6 para q=1 e q=2 (com c=6, i.e. 2m+c-1+1).
Insensivel a q>=1. Testar:
  (a) dependencia em c: beta = 2m+c ?
  (b) dependencia na BASE: {r^1.5,1} vs {r^2,1} vs {r^1.5,r^0.5} vs {r^2,r^1,1}
  (c) e o termo dominante de u: se u ~ r^pmax, W ~ r^(-2*2*pmax) = r^(-4 pmax)
"""
import numpy as np, math

EPS = 1e-5

def var_k(rmin, m, c, ps, pmax=None, rmax=1e6, dens=40.0, k=0.013):
    """u = sum e_j r^{p_j} + k r^-m. Peso: sigma_u = EPS*u^2 (do exp13)."""
    N = max(40, int(dens*math.log(rmax/rmin)))
    r = np.geomspace(rmin, rmax, N)
    coefs = {1.5: 1.0, 0.0: 0.8, 2.0: 1.0, 1.0: 0.9, 0.5: 0.7, -1.0: 0.5}
    u = np.zeros_like(r)
    for p in ps:
        u += coefs.get(p, 1.0)*r**p
    u += k*0.8*r**(-m)
    W = 1.0/(EPS*u**2)**2
    X = np.column_stack([r**p for p in ps] + [r**(-m)])
    return float(np.linalg.inv(X.T @ (X*W[:,None]))[-1,-1])

def exp_lim(m, c, ps, a=3e5, b=1e6):
    return math.log(var_k(b,m,c,ps)/var_k(a,m,c,ps))/math.log(b/a)

print("="*94)
print("(a) dependencia em c: beta_lim = 2m+c ?")
print("="*94)
PS = [1.5, 0.0]
print(f"  {'m':>2}{'c':>3}{'2m+c-1':>9}{'2m+c':>8}{'medido':>10}{'bate':>8}")
for m in (2,3,4):
    for c in (2.0,4.0,6.0,8.0,10.0):
        b = exp_lim(m,c,PS)
        alvo = 2*m+c
        print(f"  {m:>2}{c:>3.0f}{2*m+c-1:>9.0f}{alvo:>8.0f}{b:>10.4f}"
              f"{'OK' if abs(b-alvo)<0.15 else 'NAO':>8}")
print()
print("  (nota: c nao entra em var_k -- normaliza so' a constante. Se o")
print("   expoente NAO muda com c, entao 'c' nao afeta o expoente e a")
print("   formula 2m+c do meu chute esta errada.)")

print()
print("="*94)
print("(b) dependencia na BASE: qual o expoente com bases diferentes?")
print("="*94)
bases = {
    "[1.5, 0]   (projeto)": [1.5, 0.0],
    "[2.0, 0]": [2.0, 0.0],
    "[1.5, 0.5]": [1.5, 0.5],
    "[2.0, 1.0, 0]": [2.0, 1.0, 0.0],
    "[1.5, 0, -1]": [1.5, 0.0, -1.0],
    "[1.0]": [1.0],
}
print(f"  {'base':>22}{'pmax':>6}{'2m+1':>7}" + "".join(f"{'m='+str(m):>11}" for m in (2,3,4)))
for nome, ps in bases.items():
    pmax = max(ps)
    print(f"  {nome:>22}{pmax:>6.1f}{2*pmax+1:>7.1f}", end="")
    for m in (2,3,4):
        b = exp_lim(m, 6.0, ps)
        print(f"{b:>11.3f}", end="")
    print()
print()
print("  Hipoteses: 2m+1 (do W~r^-4pmax com pmax=0.5?) / 2m+2*pmax+1 / 2m+pmax+1")

print()
print("="*94)
print("(c) ataque direto: o expoente em funcao de pmax")
print("="*94)
print(f"  {'pmax':>6}{'2m+2pmax+1':>13}{'medido':>10}{'delta':>9}")
for pmax in (0.5, 1.0, 1.5, 2.0, 2.5):
    ps = [pmax, 0.0] if pmax != 0.0 else [0.0]
    b = exp_lim(3, 6.0, ps)
    pred = 2*3 + 2*pmax + 1
    print(f"  {pmax:>6.1f}{pred:>13.1f}{b:>10.3f}{b-pred:>9.3f}")
print()
print("  Se delta ~ 0: beta = 2m + 2*pmax + 1. Com pmax=1.5 -> 2m+4 ???")
print("  Mas medimos 2m+6 em pmax=1.5. 2m+2*1.5+1 = 2m+4. NAO bate.")
print("  Entao testar 2m + 4*pmax? 2m+6 com pmax=1.5 -> 4*1.5=6. PODE SER.")
