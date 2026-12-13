import numpy as np
np.seterr(all='ignore')
MOM,ASPIN,EPS = 1.5,0.8,1e-5
RMIN,RMAX = 3.2,200.0
def om(r): return np.sqrt(MOM)/(r**1.5+ASPIN*np.sqrt(MOM))
def desenho(N,q=1.0):
    lo,hi=RMIN**(-q),RMAX**(-q)
    u=(np.arange(N)+0.5)/N
    return (lo+u*(hi-lo))**(-1.0/q)
def base(r):
    u0=1.0/om(r); su=EPS*u0**2; w=1.0/su**2
    X=np.column_stack([r**1.5,np.ones_like(r)])
    return u0,su,w,X

for N in (479, 20000):
    r=desenho(N); u0,su,w,X=base(r)
    print(f"\n=== N={N} ===")
    for m in (2,3,4,5):
        t1=1.0/r**m; t2=1.0/r**(m+1)
        b1=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t1*w)); d1=t1-X@b1
        b2=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t2*w)); d2=t2-X@b2
        n1=np.sqrt(np.mean(w*d1**2)); n2=np.sqrt(np.mean(w*d2**2))
        R=np.mean(w*d1*d2)/(n1*n2)
        # o que REALMENTE importa para um fit de 1 regressor:
        # chi_p/chi_m quando y = d1.  =  |d1|^2 (1 - cos^2) / |d1|^2 = 1-R^2
        print(f" m={m}: R={R:.6f}  1-R^2={1-R**2:.3e}  "
              f"1-R={1-R:.3e}  sqrt(2(1-R))={np.sqrt(2*(1-R)):.4f}")
        # mas tambem: os residuos sao mesmo colineares?
        c = np.sum(w*d1*d2)/np.sqrt(np.sum(w*d1**2)*np.sum(w*d2**2))
        print(f"        cos ponderado pesado = {c:.6f}  | |d1|/|d2|={n1/n2:.3e}")

print("\n=== porque chi_p/chi_m = 5000, nao 137? ===")
N=479; r=desenho(N); u0,su,w,X=base(r)
m=2
t1=1.0/r**m
b1=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t1*w)); d1=t1-X@b1
e1=np.sqrt(np.mean(w*d1**2)/np.mean(w))
A=np.sqrt(0.30)/e1
y=u0+A*t1
# chi de ajustar so 1/r^m vs so 1/r^(m+1)
Xm=np.column_stack([X,r**(-m)]); Xp=np.column_stack([X,r**(-(m+1))])
def chi(XX,yy):
    b=np.linalg.lstsq(XX/su[:,None],yy/su,rcond=None)[0]
    return float(np.sum(((yy-XX@b)/su)**2))
print(f" chi_m={chi(Xm,y):.3e}  chi_p={chi(Xp,y):.3e}  razao={chi(Xp,y)/chi(Xm,y):.1f}")
print(f" |A*d1|_w^2/N = {np.mean(w*(A*d1)**2):.3e}   e^2*N={0.30*N:.1f}")
print(" chi_p sem ruido deveria ser |A d1|^2 (1-R^2) / N em unidades de sigma^2:")
print(f"   previsto = {np.mean(w*(A*d1)**2)*(1-0.996**2):.3e}")
