"""MONTE CARLO CORRETO da lei N_id/N_det = (1-R^2)^-2 = (2m+7)^4.

correcao: e = sqrt(mean(w d^2))  (w=1/su^2 ja em unidades de sigma)
"""
import numpy as np
np.seterr(all='ignore')
MOM,ASPIN,EPS=1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0
ZA,ZB=3.0,1.6449
def om(r): return np.sqrt(MOM)/(r**1.5+ASPIN*np.sqrt(MOM))
def desenho(N,q=1.0):
    lo,hi=RMIN**(-q),RMAX**(-q); u=(np.arange(N)+0.5)/N
    return (lo+u*(hi-lo))**(-1.0/q)
def base(r):
    u0=1.0/om(r); su=EPS*u0**2; w=1.0/su**2
    X=np.column_stack([r**1.5,np.ones_like(r)]); return u0,su,w,X
def proj(t,w,X):
    b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t*w)); return t-X@b

def chi_fast(XX, y, su, w):
    """chi2 com normal equations (XX ja inclui X)."""
    A = XX.T@(XX*w[:,None]); b = XX.T@(y*w)
    coef = np.linalg.solve(A,b)
    return float(np.sum(w*(y-XX@coef)**2))

rng=np.random.default_rng(7)
print("e^2 alvo = 0.30 -> N_det = 479")
print(f"{'m':>3}{'N':>10}{'f=N/Ndet':>10}{'poder_id':>10}{'lei':>10}{'razao N':>10}")
print("-"*56)
e2=0.30
Ndet=2*((ZA+ZB)/e2)**2
for m in (2,3,4,5):
    r0=desenho(20000); u00,su0,w0,X0=base(r0)
    d0=proj(1.0/r0**m,w0,X0); e1=np.sqrt(np.mean(w0*d0**2))
    A=np.sqrt(e2)/e1
    lei=(2*m+7)**4
    f_alvo=lei
    for f in (1, 30, 300, 3000, f_alvo, f_alvo*3):
        N=int(Ndet*f)
        if N>3_000_000: continue
        r=desenho(N); u0,su,w,X=base(r)
        Xm=np.column_stack([X,r**(-m)]); Xp=np.column_stack([X,r**(-(m+1))])
        acc=0; reps=40
        for _ in range(reps):
            y=u0+A/r**m+rng.normal(0,su)
            cm=chi_fast(Xm,y,su,w); cp=chi_fast(Xp,y,su,w)
            if cm<cp: acc+=1
        print(f"{m:>3}{N:>10}{N/Ndet:>10.0f}{acc/reps:>10.2f}{lei:>10}{'-':>10}")
    print()
