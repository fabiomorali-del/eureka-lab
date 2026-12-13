"""A LEI, medida corretamente: ajusta a DEFORMACAO t, nao y absoluto.
e = rms( (t - X b)/sigma_u )  com t = amp/r^m.
"""
import numpy as np
from scipy import stats
M,A,EPS=1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0
ALPHA=2.7e-3; ZA=float(stats.norm.isf(ALPHA/2)); ZB=float(stats.norm.isf(0.05))
def om_kerr(r): return np.sqrt(M)/(r**1.5+A*np.sqrt(M))
def setup(r):
    u0=1.0/om_kerr(r); su=EPS*u0**2; w=1.0/su**2
    X=np.column_stack([r**1.5,np.ones_like(r)])
    return u0,su,w,X
def e_exato(m,amp,r):
    u0,su,w,X=setup(r); t=amp/r**m
    b=np.linalg.solve(X.T@(X*w[:,None]), X.T@(t*w))
    return float(np.sqrt(np.mean(((t-X@b)/su)**2)))
def pi_m(m,r):
    u0,su,w,X=setup(r); f=1.0/r**m
    b=np.linalg.solve(X.T@(X*w[:,None]), X.T@(f*w))
    res=f-X@b
    return float(np.sqrt(np.sum(w*res**2)/np.sum(w*f**2)))

r=np.geomspace(RMIN,RMAX,4000)
print("="*76); print("A) e/amp deve ser independente de amp (linearidade)"); print("="*76)
print(f"  {'amp':>10}{'e/amp (m=2)':>15}{'e/amp (m=4)':>15}")
for a in (1e-4,1e-3,1e-2,1e-1):
    print(f"  {a:>10.1e}{e_exato(2,a,r)/a:>15.5f}{e_exato(4,a,r)/a:>15.5f}")
print()
print("="*76); print("B) Expoente: e/pi(m) ~ REFF^-m ?"); print("="*76)
print(f"  {'m':>3}{'pi(m)':>9}{'e/amp':>13}{'(e/amp)/pi':>14}{'REFF^-m':>12}{'razao':>9}")
ms=range(2,9); ys=[]
for m in ms:
    p=pi_m(m,r); ea=e_exato(m,1.0,r); y=ea/p; ys.append(y)
    print(f"  {m:>3}{p:>9.4f}{ea:>13.4e}{y:>14.4e}{'':>12}{'':>9}")
sl=np.polyfit(list(ms),np.log(ys),1)[0]
REFF=np.exp(-sl)
print(f"\n  inclinacao em m = {sl:.4f} => REFF = {REFF:.4f}")
print(f"  REFF/RMIN = {REFF/RMIN:.4f}")
print()
print("="*76); print("C) VALIDACAO: N da lei -> poder ~95%?"); print("="*76)
def n95(m,amp,REFF):
    e=amp*pi_m(m,r)*REFF**(-m)
    return max(int(2*((ZA+ZB)/e**2)**2),20)
def poder(m,amp,N,REFF,nseed=200,seed=11):
    rr=np.geomspace(RMIN,RMAX,N); u0,su,w,X=setup(rr)
    crit=stats.chi2.isf(ALPHA,N-2); rng=np.random.default_rng(seed); rej=0
    for _ in range(nseed):
        om=1.0/(u0+amp/rr**m)+rng.normal(0,EPS,N)
        y=1.0/om
        b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(y*w))
        chi=float(np.sum(((y-X@b)/su)**2))
        if chi>crit: rej+=1
    return rej/nseed
print(f"  {'m':>3}{'N lei':>9}{'poder':>8}{'ok?':>7}")
for m in (2,3,4,5,6):
    amp=2e-3
    N=n95(m,amp,REFF)
    if N>40000: print(f"  {m:>3}{N:>9}{'--':>8}{'caro':>7}"); continue
    p=poder(m,amp,N,REFF)
    print(f"  {m:>3}{N:>9}{p*100:>7.0f}%{'OK' if p>=0.8 else 'FALHOU':>7}")
