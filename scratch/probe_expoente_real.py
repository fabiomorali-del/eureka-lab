"""#27b: qual e' o expoente VERDADEIRO de Var(k) em r_min, na versao projetada?

Do probe_conexao: Var/r_min^9 NAO e' constante (2.29e-9 a 3.68e-9, fator 1.6).
Logo 9 nao e' o expoente. Medir por regressao em ln(Var) vs ln(r_min).

CUIDADO: r_min e' o limite inferior da grade. Mudar r_min muda tambem o
numero de pontos se N for fixo -- manter densidade constante.
"""
import numpy as np

M, A, R0 = 1.5, 0.8, 10.0
EPS = 1e-5

def om_def(r, k):
    return np.sqrt(M)/(r**1.5 + A*(1.0+k*(R0/r)**2)*np.sqrt(M))

def base(r):
    return np.column_stack([r**1.5, np.ones_like(r), r**-2.0])

def var_k(rmin, rmax=200.0, dens=30.0, k0=0.013):
    """Var GLS de k com grade log de densidade constante."""
    N = max(20, int(dens*np.log(rmax/rmin)))
    r = np.geomspace(rmin, rmax, N)
    su = EPS/om_def(r, k0)**2
    W = 1.0/su**2
    X = base(r)
    return np.linalg.inv(X.T @ (X*W[:,None]))[2,2]

print("="*88)
print("1) expoente de Var(k) em r_min (grade de densidade constante)")
print("="*88)
print(f"  {'r_min':>8}{'Var(k)':>16}{'ln r_min':>11}{'ln Var':>11}")
rmins = np.array([2.0,2.5,3.2,4.36,5.0,6.0,8.0,10.0,15.0,20.0])
lvs=[]
for rm in rmins:
    v = var_k(rm)
    lvs.append((np.log(rm), np.log(v)))
    print(f"  {rm:>8.2f}{v:>16.6e}{np.log(rm):>11.5f}{np.log(v):>11.5f}")
X = np.column_stack([np.ones(len(lvs)), [a for a,_ in lvs]])
Y = np.array([b for _,b in lvs])
co,*_ = np.linalg.lstsq(X,Y,rcond=None)
res = Y - X@co
r2 = 1-np.sum(res**2)/np.sum((Y-Y.mean())**2)
print()
print(f"  Var(k) ~ r_min^{co[1]:.4f}   R^2 = {r2:.6f}")
print(f"  residuo max = {np.max(np.abs(res)):.4f} (em ln)")
print()
print(f"  previsao do #22 (cru): 2m+c-1 = 9")
print(f"  MEDIDO (projetado)   : {co[1]:.4f}")

print()
print("="*88)
print("2) o expoente depende da faixa?  (regressao local)")
print("="*88)
print(f"  {'faixa':>16}{'expoente local':>17}")
for i in range(len(rmins)-2):
    sl = slice(i, i+3)
    xs = np.array([lvs[j][0] for j in range(i,i+3)])
    ys = np.array([lvs[j][1] for j in range(i,i+3)])
    A2 = np.column_stack([np.ones(3), xs])
    c2,*_ = np.linalg.lstsq(A2,ys,rcond=None)
    print(f"  {f'{rmins[i]:.1f}-{rmins[i+2]:.1f}':>16}{c2[1]:>17.4f}")
print()
print("  Se o expoente local e' estavel, ha' lei de potencia. Se varia,")
print("  e' soma de duas potencias (r^9 e algo mais).")

print()
print("="*88)
print("3) o que a versao PROJETADA faz de diferente")
print("="*88)
print("  Cru (N=1):      Var = 1 / sum w (r^-2)^2")
print("  Projetado:      Var = 1 / sum w (Proj r^-2)^2")
print("  A projecao REMOVE a parte de r^-2 que e' combinacao de r^1.5 e 1.")
print()
print(f"  {'r_min':>8}{'sum w t^2 (cru)':>19}{'sum w tproj^2':>18}"
      f"{'razao':>10}{'Var real':>14}")
for rm in (2.0,3.2,4.36,6.0,10.0):
    r = np.geomspace(rm, 200.0, 400)
    su = EPS/om_def(r, 0.013)**2
    W = 1.0/su**2
    t = r**-2.0
    X2 = np.column_stack([r**1.5, np.ones_like(r)])
    bb = np.linalg.solve(X2.T@(X2*W[:,None]), X2.T@(t*W))
    tp = t - X2@bb
    g_c = np.sum(W*t**2); g_p = np.sum(W*tp**2)
    print(f"  {rm:>8.2f}{g_c:>19.4e}{g_p:>18.4e}{g_c/g_p:>10.4f}"
          f"{1/g_p:>14.6e}")
print()
print("  g_cru/g_proj = quanto da informacao o projeto descarta. Cresce com r_min.")
