"""CORRECAO: N95 usa lambda = chi2_sistematico = N*e^2, entao
   N95 = 2*(za+zb)^2 / e^4  esta CERTO em algebra, mas e^2 = (amp*C*REFF^-m)^2
   e' MEDIO, nao depende de N. Entao N95 cresce como e^-4 -- correto.
   O erro era C: e_medio = amp*pi*(REFF^-m) -- confere?
"""
import numpy as np
from scipy import stats
M,A,EPS=1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0; REFF=3.4246
ALPHA=2.7e-3; ZA=float(stats.norm.isf(ALPHA/2)); ZB=float(stats.norm.isf(0.05))
def om_kerr(r): return np.sqrt(M)/(r**1.5+A*np.sqrt(M))
def setup(r):
    u0=1.0/om_kerr(r); su=EPS*u0**2; w=1.0/su**2
    X=np.column_stack([r**1.5,np.ones_like(r)]); return u0,su,w,X
def e2_mean(m,amp,N):
    r=np.geomspace(RMIN,RMAX,N); u0,su,w,X=setup(r); t=amp/r**m
    b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t*w))
    return float(np.mean(((t-X@b)/su)**2))
def pi_m(m,N=4000):
    r=np.geomspace(RMIN,RMAX,N); u0,su,w,X=setup(r); f=1.0/r**m
    b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(f*w)); res=f-X@b
    return float(np.sqrt(np.sum(w*res**2)/np.sum(w*f**2)))

print("="*72)
print("e^2 ~ e_escala^2 independente de N? (a lei exige isso)")
print("="*72)
m=2; amp=1e-3
print(f"  {'N':>7}{'e^2':>14}{'e^2*N':>14}")
for N in (100,200,500,1000,4000):
    e2=e2_mean(m,amp,N)
    print(f"  {N:>7}{e2:>14.4e}{e2*N:>14.4e}")
print("  e^2*N cresce com N? Se sim, lambda=N*e^2~N^2 -- a lei e^-4 muda.")
print()
print("="*72)
print("VALIDACAO: escolhe amp -> preve N -> mede poder")
print("="*72)
def poder(m,amp,N,nseed=150,seed=21):
    r=np.geomspace(RMIN,RMAX,N); u0,su,w,X=setup(r)
    crit=stats.chi2.isf(ALPHA,N-2); rng=np.random.default_rng(seed); rej=0
    for _ in range(nseed):
        om=1.0/(u0+amp/r**m)+rng.normal(0,EPS,N)
        y=1.0/om
        b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(y*w))
        if float(np.sum(((y-X@b)/su)**2))>crit: rej+=1
    return rej/nseed
print(f"  {'m':>3}{'amp':>10}{'e^2':>13}{'N95':>9}{'poder':>8}")
for m in (2,3,4,5):
    for amp in (3e-3,):
        e2=e2_mean(m,amp,400)
        if e2<=0: continue
        N=max(int(2*((ZA+ZB)/e2)**2),20)
        if N>50000: print(f"  {m:>3}{amp:>10.0e}{e2:>13.3e}{N:>9}{'caro':>8}"); continue
        p=poder(m,amp,N)
        print(f"  {m:>3}{amp:>10.0e}{e2:>13.3e}{N:>9}{p*100:>7.0f}%")
