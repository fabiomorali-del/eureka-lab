"""Calibra amp para e^2~0.5 e valida a lei N95=2((za+zb)/e^2)^2."""
import numpy as np
from scipy import stats
M,A,EPS=1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0; REFF=3.4246
ALPHA=2.7e-3; ZA=float(stats.norm.isf(ALPHA/2)); ZB=float(stats.norm.isf(0.05))
def om_kerr(r): return np.sqrt(M)/(r**1.5+A*np.sqrt(M))
def setup(r):
    u0=1.0/om_kerr(r); su=EPS*u0**2; w=1.0/su**2
    X=np.column_stack([r**1.5,np.ones_like(r)]); return u0,su,w,X
N0=400; r0=np.geomspace(RMIN,RMAX,N0); _,_,_,X0=setup(r0)
def e2(m,amp,N=N0):
    r=np.geomspace(RMIN,RMAX,N); u0,su,w,X=setup(r); t=amp/r**m
    b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t*w))
    return float(np.mean(((t-X@b)/su)**2))
def pi_m(m,N=N0):
    r=np.geomspace(RMIN,RMAX,N); u0,su,w,X=setup(r); f=1.0/r**m
    b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(f*w)); res=f-X@b
    return float(np.sqrt(np.sum(w*res**2)/np.sum(w*f**2)))

print("="*74); print("A LEI: e(m) = amp * pi(m) * REFF^-m / EPS  ?"); print("="*74)
print(f"  {'m':>3}{'pi(m)':>9}{'e/amp medido':>15}{'pi*REFF^-m/EPS':>17}{'razao':>8}")
for m in range(2,8):
    p=pi_m(m); ea=e2(m,1.0)**0.5
    prev=p*REFF**(-m)/EPS
    print(f"  {m:>3}{p:>9.4f}{ea:>15.4e}{prev:>17.4e}{ea/prev:>8.4f}")
print()
print("  Se razao ~ 1, a lei fechada e' e = amp*pi(m)*REFF^-m/sigma_u(1).")
print()
print("="*74); print("VALIDACAO poder"); print("="*74)
def poder(m,amp,N,nseed=120,seed=31):
    rr=np.geomspace(RMIN,RMAX,N); u0,su,w,X=setup(rr)
    crit=stats.chi2.isf(ALPHA,N-2); rng=np.random.default_rng(seed); rej=0
    for _ in range(nseed):
        om=1.0/(u0+amp/rr**m)+rng.normal(0,EPS,N)
        y=1.0/om
        b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(y*w))
        if float(np.sum(((y-X@b)/su)**2))>crit: rej+=1
    return rej/nseed
print(f"  {'m':>3}{'e2 alvo':>9}{'amp':>11}{'e2 real':>11}{'N95':>9}{'poder':>8}")
for m,alvo in ((2,0.3),(3,0.3),(4,0.3)):
    # resolve amp para e2=alvo
    lo,hi=1e-6,1e4
    for _ in range(80):
        mid=(lo+hi)/2
        if e2(m,mid)<alvo: lo=mid
        else: hi=mid
    amp=(lo+hi)/2; e2r=e2(m,amp)
    N=max(int(2*((ZA+ZB)/e2r)**2),20)
    p=poder(m,amp,N)
    print(f"  {m:>3}{alvo:>9.1f}{amp:>11.3e}{e2r:>11.4f}{N:>9}{p*100:>7.0f}%")
