"""Coeficiente exato. limiar 0, poder 95%, e2N>>1.

Resolve  e2 N u > 2 za sqrt(u(e2N+1))  EXATAMENTE, sem assintotica.
"""
import numpy as np
np.seterr(all='ignore')
ZA, ZB = 3.0, 1.6449
def Nid_exato(m,e2,u=None):
    u = u if u is not None else 1/(2*m+7)**2
    # x = e2 N u.  x = za sqrt(4u(e2N+1)) = za*2*sqrt(u*(x/u + 1)) = 2za sqrt(x+u)
    # => x^2 = 4 za^2 (x+u)  =>  x^2 - 4za^2 x - 4za^2 u = 0
    b=4*ZA*ZA
    x=(b+np.sqrt(b*b+4*b*u))/2
    return x/(e2*u)

K=1/(ZA+ZB)**2
print(f"coeficiente teorico: 1/(za+zb)^2 = {K:.6f}")
print("N_id/N_det = [1/(za+zb)^2] e2 (2m+7)^2")
print(f"\n{'e^2':>6}{'m':>4}{'N_id':>12}{'N_det':>11}{'razao':>9}{'lei':>10}")
print("-"*52)
for e2 in (0.3,1.0,3.0):
    Ndet=2*(ZA+ZB)**2/e2**2
    for m in (2,4,6):
        u=1/(2*m+7)**2
        N=Nid_exato(m,e2,u)
        print(f"{e2:>6.1f}{m:>4}{N:>12.0f}{Ndet:>11.0f}"
              f"{N/Ndet:>9.2f}{K*e2*(2*m+7)**2:>10.2f}")

print("\n=== com u MEDIDO (nao 1/(2m+7)^2) ===")
MOM,ASPIN,EPS=1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0
def om(r): return np.sqrt(MOM)/(r**1.5+ASPIN*np.sqrt(MOM))
def desenho(N,q=1.0):
    lo,hi=RMIN**(-q),RMAX**(-q); u=(np.arange(N)+0.5)/N
    return (lo+u*(hi-lo))**(-1.0/q)
def umenos(m,N=40000):
    r=desenho(N); u0=1.0/om(r); su=EPS*u0**2; w=1.0/su**2
    X=np.column_stack([r**1.5,np.ones_like(r)])
    def proj(t):
        b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t*w)); return t-X@b
    e1=proj(1.0/r**m); e2=proj(1.0/r**(m+1))
    a=np.sum(w*e1*e1); b=np.sum(w*e2*e2); c=np.sum(w*e1*e2)
    return 1-(c/np.sqrt(a*b))**2
print(f"{'m':>3}{'u medida':>12}{'1/(2m+7)^2':>13}{'razao':>8}{'N(med)/N(teo)':>15}")
print("-"*54)
for m in (2,3,4,5,6):
    um=umenos(m); ut=1/(2*m+7)**2
    print(f"{m:>3}{um:>12.5e}{ut:>13.5e}{um/ut:>8.4f}"
          f"{Nid_exato(m,0.3,um)/Nid_exato(m,0.3,ut):>15.3f}")
