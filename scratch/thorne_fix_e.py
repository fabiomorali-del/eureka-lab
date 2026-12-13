"""BUG: e = sqrt(mean(w d^2)) com w=1/su^2 JA esta em unidades de sigma.
Dividir por mean(w) reduz o sinal por ~1e7 e infla A."""
import numpy as np
np.seterr(all='ignore')
MOM,ASPIN,EPS=1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0
def om(r): return np.sqrt(MOM)/(r**1.5+ASPIN*np.sqrt(MOM))
def desenho(N,q=1.0):
    lo,hi=RMIN**(-q),RMAX**(-q); u=(np.arange(N)+0.5)/N
    return (lo+u*(hi-lo))**(-1.0/q)
def base(r):
    u0=1.0/om(r); su=EPS*u0**2; w=1.0/su**2
    X=np.column_stack([r**1.5,np.ones_like(r)]); return u0,su,w,X
def proj(t,w,X):
    b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t*w)); return t-X@b

N=20000; r=desenho(N); u0,su,w,X=base(r)
print("e correto = sqrt(mean(d^2/sigma^2)) = sqrt(mean(w d^2)), SEM dividir")
print(f"{'m':>3}{'e (amp=1) errado':>20}{'e (amp=1) correto':>20}")
print("-"*45)
for m in range(2,8):
    d=proj(1.0/r**m,w,X)
    e_wrong=np.sqrt(np.mean(w*d**2)/np.mean(w))
    e_right=np.sqrt(np.mean(w*d**2))
    print(f"{m:>3}{e_wrong:>20.5f}{e_right:>20.4f}")
print("\n  O correto reproduz a ordem de grandeza da tabela do #14 (m=2 -> ~8).")
print("  A partir daqui A = sqrt(e_alvo)/e_right, nao inflado.")
