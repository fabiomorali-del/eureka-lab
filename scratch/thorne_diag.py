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
def chi(XX,y,w):
    b=np.linalg.solve(XX.T@(XX*w[:,None]),XX.T@(y*w))
    return float(np.sum(w*(y-XX@b)**2))

N=479; r=desenho(N); u0,su,w,X=base(r)
m=2
d1=proj(1.0/r**m,w,X); e1=np.sqrt(np.mean(w*d1**2))
A=np.sqrt(0.30)/e1
print(f"e1(amp=1)={e1:.3f}  A={A:.4f}  e^2*N={0.30*N:.1f}")
y = u0 + A/r**m            # SEM ruido
Xm=np.column_stack([X,r**(-m)]); Xp=np.column_stack([X,r**(-(m+1))])
print(f"SEM RUIDO: chi_m={chi(Xm,y,w):.3e}  chi_p={chi(Xp,y,w):.3e}")
print(f"  previsto chi_p = e^2 N (1-R^2) = {0.30*N*(1-0.99635**2):.3f}")
print(f"  ratio chi_p/chi_m = {chi(Xp,y,w)/max(chi(Xm,y,w),1e-30):.2e}")

# agora mede (1-R^2) efetivo que explica o chi_p medido
cp=chi(Xp,y,w)
print(f"\n  1-R^2 efetivo = chi_p/(e^2 N) = {cp/(0.30*N):.4e}")
print(f"  R efetivo = {np.sqrt(max(1-cp/(0.30*N),0)):.6f}")

# com ruido
rng=np.random.default_rng(3)
print("\nCOM RUIDO (10 reps): chi_m, chi_p, dBIC")
for i in range(10):
    y=u0+A/r**m+rng.normal(0,su)
    cm=chi(Xm,y,w); cp=chi(Xp,y,w)
    print(f"  {i}: {cm:9.2f} {cp:12.2f} d={cm-cp:+10.2f} "
          f"escolhe={'m' if cm<cp else 'm+1'}")
