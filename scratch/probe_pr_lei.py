"""A LEI: como o posto efetivo cresce com o numero de ordens N?
E a inversa EXATA via mpmath (50 digitos) para nao perder o custo.

R_mn = 2 sqrt(x_m x_n)/(x_m+x_n), x_m = 2m+c
Autovalores de R tem forma conhecida? Vamos medir a lei PR(N).
"""
import numpy as np
import mpmath as mp
mp.mp.dps = 60
C_W = 6

def R_mat(ms, c=C_W):
    x = np.array([2*m+c for m in ms], float)
    return 2*np.sqrt(np.outer(x, x))/(x[:, None]+x[None, :])

print("="*78)
print("1) PR(N): quantas ordens o dado separa, variando N")
print("="*78)
print(f"  {'N':>4}{'PR':>10}{'PR/N':>10}{'PR/lnN':>10}{'lambda2/lambda1':>18}")
dados=[]
for N in (2,3,4,5,6,8,10,15,20,30,40,50,75,100,150,200):
    ms = list(range(2, 2+N))
    ev = np.linalg.eigvalsh(R_mat(ms))[::-1]
    ev = ev[ev > 0]
    pr = (ev.sum()**2)/np.sum(ev**2)
    dados.append((N, pr))
    print(f"  {N:>4}{pr:>10.4f}{pr/N:>10.4f}{pr/np.log(N):>10.4f}{ev[1]/ev[0]:>18.3e}")

print()
print("="*78)
print("2) A LEI DE CRESCIMENTO: PR ~ a + b*ln(N)?  ou satura?")
print("="*78)
Ns = np.array([d[0] for d in dados if d[0] >= 3], float)
PRs = np.array([d[1] for d in dados if d[0] >= 3], float)
# fit linear em ln N
A = np.column_stack([np.ones_like(Ns), np.log(Ns)])
coef, *_ = np.linalg.lstsq(A, PRs, rcond=None)
pred = A@coef
r2 = 1 - np.sum((PRs-pred)**2)/np.sum((PRs-PRs.mean())**2)
print(f"  PR = {coef[0]:.4f} + {coef[1]:.4f} ln(N)   R^2 = {r2:.6f}")
print(f"  residuo max = {np.max(np.abs(PRs-pred)):.2e}")
print()
# fit PR = a + b*ln(N)^2
A2 = np.column_stack([np.ones_like(Ns), np.log(Ns)**2])
c2, *_ = np.linalg.lstsq(A2, PRs, rcond=None)
p2 = A2@c2
r2b = 1 - np.sum((PRs-p2)**2)/np.sum((PRs-PRs.mean())**2)
print(f"  PR = {c2[0]:.4f} + {c2[1]:.4f} ln(N)^2  R^2 = {r2b:.6f}")
print()
print("  Compara:")
print(f"   ln(N) ajusta melhor: {r2>r2b}")
print(f"   PR(200) medido = {PRs[-1]:.4f}  -> de 200 ordens, ~{PRs[-1]:.1f} uteis")

print()
print("="*78)
print("3) INVERSA EXATA (mpmath, 60 digitos) -- o custo de identificar m")
print("="*78)
print("  Cauchy C_mn = 2/(x_m+x_n) tem inversa exata. R = D C D com")
print("  D = diag(sqrt(x_m)) => R^-1 = D^-1 C^-1 D^-1.")
for NN in (4, 6, 8):
    ms = list(range(2, 2+NN))
    x = [mp.mpf(2*m+C_W) for m in ms]
    C = mp.matrix([[2/(x[i]+x[j]) for j in range(NN)] for i in range(NN)])
    Ci = C**-1
    Dinv = [1/mp.sqrt(x[i]) for i in range(NN)]
    Ri = mp.matrix([[Ci[i,j]*Dinv[i]*Dinv[j] for j in range(NN)] for i in range(NN)])
    print(f"\n  N={NN}, m={ms[0]}..{ms[-1]}")
    print(f"  {'m':>3}{'(R^-1)_mm':>18}{'cond(R)':>14}")
    ev = mp.eigsy(mp.matrix([[mp.sqrt(x[i]*x[j])*2/(x[i]+x[j]) for j in range(NN)] for i in range(NN)]), eigvals_only=True)
    evs = sorted([float(e) for e in ev], reverse=True)
    cond = evs[0]/evs[-1]
    for i, m in enumerate(ms):
        print(f"  {m:>3}{float(Ri[i,i]):>18.4e}")
    print(f"  cond = {cond:.4e}")
    # razao entre diagonais consecutivas
    rr = [float(Ri[i,i])/float(Ri[i-1,i-1]) for i in range(1, NN)]
    print(f"  razoes consecutivas: " + " ".join(f"{r:.2f}" for r in rr))
