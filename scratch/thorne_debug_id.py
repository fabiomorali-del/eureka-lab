import numpy as np
np.seterr(all='ignore')
MOM,ASPIN,EPS = 1.5,0.8,1e-5
RMIN,RMAX = 3.2,200.0
def om(r): return np.sqrt(MOM)/(r**1.5+ASPIN*np.sqrt(MOM))
def desenho(N,q=1.0):
    lo,hi = RMIN**(-q),RMAX**(-q)
    u=(np.arange(N)+0.5)/N
    return (lo+u*(hi-lo))**(-1.0/q)
def base(r):
    u0=1.0/om(r); su=EPS*u0**2; w=1.0/su**2
    X=np.column_stack([r**1.5,np.ones_like(r)])
    return u0,su,w,X

rng=np.random.default_rng(1)
N=479
r=desenho(N); u0,su,w,X=base(r)

def chi(XX,y):
    b=np.linalg.lstsq(XX/su[:,None], y/su, rcond=None)[0]
    return float(np.sum(((y-XX@b)/su)**2)), b

for m in (2,3,4):
    # amplitude que da e^2=0.30
    t=1.0/r**m
    b0=np.linalg.solve(X.T@(X*w[:,None]), X.T@(t*w))
    d=t-X@b0
    e1=np.sqrt(np.mean(w*d**2)/np.mean(w))
    A=np.sqrt(0.30)/e1
    Xm=np.column_stack([X, r**(-m)])
    Xp=np.column_stack([X, r**(-(m+1))])
    print(f"\nm={m}: A={A:.4e}  e1(amp=1)={e1:.5f}")
    for rep in range(3):
        y=u0+A/r**m+rng.normal(0,su)
        cm,bm=chi(Xm,y); cp,bp=chi(Xp,y)
        print(f"  rep{rep}: chi_m={cm:9.2f} chi_p={cp:9.2f} "
              f"dBIC(m-p)={cm-cp:8.2f} escolhe_m={cm<cp}")
        print(f"          coef_m={bm[-1]:.4e}  coef_p={bp[-1]:.4e}")
