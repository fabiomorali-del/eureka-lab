"""Amp calibrada para e^2~0.5 em c=6. Depois testa c!=6 com limiar EMPIRICO.
Tambem: c=6 e o unico calibravel ANALITICAMENTE (chi2 = dof). c!=6 exige
limiar de Monte Carlo -- e na pratica voce NAO pode deixa-lo livre.
"""
import numpy as np
from scipy import stats
M,A,EPS=1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0; ALPHA=2.7e-3
def om_kerr(r): return np.sqrt(M)/(r**1.5+A*np.sqrt(M))
def prep(N):
    r=np.geomspace(RMIN,RMAX,N); u0=1.0/om_kerr(r); su=EPS*u0**2
    X=np.column_stack([r**1.5,np.ones_like(r)]); return r,u0,su,X
N=400; r,u0,su,X=prep(N)
w6=r**-6.0
def e2_teo(m,amp):
    t=amp/r**m; b=np.linalg.solve(X.T@(X*w6[:,None]),X.T@(t*w6))
    return float(np.mean(((t-X@b)/su)**2))
# calibra amp para e2=0.5
for m in (2,4,6):
    lo,hi=1e-6,1e6
    for _ in range(90):
        mid=(lo+hi)/2
        if e2_teo(m,mid)<0.5: lo=mid
        else: hi=mid
    print(f"m={m}: amp(e2=0.5) = {(lo+hi)/2:.4e}")

def poder(m,amp,c,nseed=300,seed=17):
    w=r**(-float(c))
    rng=np.random.default_rng(999); null=[]
    for _ in range(400):
        y=1.0/(u0+rng.normal(0,EPS,N))
        b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(y*w))
        null.append(float(np.sum(((y-X@b)/su)**2)))
    crit=float(np.quantile(null,1-ALPHA))
    # FP medido
    fp=float(np.mean(np.array(null)>crit))
    rng=np.random.default_rng(seed); rej=0
    for _ in range(nseed):
        y=1.0/(u0+amp/r**m+rng.normal(0,EPS,N))
        b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(y*w))
        if float(np.sum(((y-X@b)/su)**2))>crit: rej+=1
    return rej/nseed,fp
print()
print("="*72)
print("PODER com amp calibrada (e^2=0.5 em c=6), limiar empirico por c")
print("="*72)
print(f"  {'m':>3}{'amp':>11}" + "".join(f"{'c='+str(c):>10}" for c in (4,5,6,7,8,10)))
for m in (2,4,6):
    lo,hi=1e-6,1e6
    for _ in range(90):
        mid=(lo+hi)/2
        if e2_teo(m,mid)<0.5: lo=mid
        else: hi=mid
    amp=(lo+hi)/2
    out=[]
    for c in (4,5,6,7,8,10):
        p,_=poder(m,amp,c); out.append(f"{p*100:>9.0f}%")
    print(f"  {m:>3}{amp:>11.2e}"+"".join(out))
print()
print("  c=6 deve dar ~o mesmo poder que os vizinhos -> nao ha 'filtro casado'")
print("  melhor. c=4 e c=0 sao apenas DESCALIBRADOS (nulo errado).")
