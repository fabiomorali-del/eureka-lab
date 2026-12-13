"""R^-1 e' a matriz de custo. Se R e' Cauchy, R^-1 tambem e' (com pesos).
A diagonal de R^-1 = custo de identificar a ordem m = o que interessa.

R_mn = 2 sqrt(x_m x_n)/(x_m+x_n),  x_m = 2m+c
R = D C2 D,  D=diag(sqrt(x_m)),  C2_mn = 2/(x_m+x_n)
R^-1 = D^-1 C2^-1 D^-1
Cauchy inversa e' Cauchy (com pesos) -> R^-1_i,j = w_i w_j /(x_i+x_j) / sqrt(x_i x_j)
"""
import numpy as np
C_W=6.0
def R_mat(ms, c=C_W):
    x=np.array([2*m+c for m in ms], float)
    return 2*np.sqrt(np.outer(x,x))/(x[:,None]+x[None,:])
def xmat(ms,c=C_W): return np.array([2*m+c for m in ms],float)

print("="*80)
print("1) DIAGONAL DE R^-1 = custo de identificar a ordem m")
print("="*80)
ms=list(range(2,14)); R=R_mat(ms); Ri=np.linalg.inv(R); x=xmat(ms)
print(f"  {'m':>3}{'x=2m+c':>9}{'(R^-1)_mm':>16}{'razao':>10}{'log10':>9}")
prev=None
for i,m in enumerate(ms):
    d=Ri[i,i]; r=(d/prev) if prev else float('nan')
    print(f"  {m:>3}{x[i]:>9.0f}{d:>16.4e}{r:>10.3f}{np.log10(d):>9.2f}")
    prev=d
print()
print("  razao constante => crescimento GEOMETRICO no custo.")
rr=[Ri[i,i]/Ri[i-1,i-1] for i in range(1,len(ms)-1)]
print(f"  razao media (m=4..12): {np.mean(rr):.3f}  sd {np.std(rr):.3f}")

print()
print("="*80)
print("2) R^-1 e' CAUCHY? testa w_i w_j/(x_i+x_j)/sqrt(x_i x_j)")
print("="*80)
# w_i = sqrt( Ri_mm * 2 * x_m^2 )  (da forma esperada)
w=np.sqrt(np.diag(Ri)*2*x**2)
Ri_pred=np.outer(w,w)/(x[:,None]+x[None,:])/np.sqrt(np.outer(x,x))
print(f"  max|R^-1 - forma Cauchy| = {np.max(np.abs(Ri-Ri_pred)):.3e}")
print(f"  escala tipica |R^-1|     = {np.max(np.abs(Ri)):.3e}")

print()
print("="*80)
print("3) R^-1 e' BANDADA? (estrutura local vs global)")
print("="*80)
N=len(ms)
for k in range(0,5):
    off=[abs(Ri[i,i+k]) for i in range(N-k)]
    print(f"  k={k}: max|off-diag| = {max(off):>14.4e}   /diag = {max(off)/max(np.diag(Ri)):.3e}")
print()
print("  Se decai rapido em k, R^-1 e' quase-banda => o custo de m depende")
print("  so dos vizinhos. Se nao decai, todos os pares interagem.")

print()
print("="*80)
print("4) POSTO EFETIVO (participation ratio) -- quantas ordens o dado separa")
print("="*80)
for N in (4,6,8,10,12):
    ms2=list(range(2,2+N)); ev=np.linalg.eigvalsh(R_mat(ms2))[::-1]
    pr=(ev.sum()**2)/np.sum(ev**2)
    print(f"  N={N:>2}: lambda_max={ev[0]:.4f}  lambda_2={ev[1]:.3e}  "
          f"PR={pr:.3f}  (de {N} possiveis)")
print()
print("  PR ~ 2.x => a familia tem ~2 graus de liberdade EFETIVOS, qualquer N.")
print("  Nao importa quantas ordens se ajuste: o dado so tem ~2 direcoes.")
