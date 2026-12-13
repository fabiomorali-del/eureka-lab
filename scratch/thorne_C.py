"""Forma fechada de C(e^2) e validacao da equacao analitica.

Modelo 2x2 exato:
  Delta = a u (A+xi1)^2 - b u xi2^2,   u=1-R^2, A^2=e^2 N/a
  E[Delta] = e^2 N u
  Var      = 2 (au)^2 (1+2A^2) + 2(bu)^2
Limiar BIC: Delta > log N. Poder 95%:
  E[Delta] - log N = 1.6449 * sd
"""
import numpy as np
from scipy.optimize import brentq, curve_fit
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
def gram(N,m):
    r=desenho(N); u0,su,w,X=base(r)
    e1=proj(1.0/r**m,w,X); e2=proj(1.0/r**(m+1),w,X)
    a=float(np.sum(w*e1*e1)); b=float(np.sum(w*e2*e2)); c=float(np.sum(w*e1*e2))
    return a,b,c,c/np.sqrt(a*b)

def analitico(m,e2,N):
    a,b,c,R=gram(N,m); u=1-R*R
    A2=e2*N/a
    E=e2*N*u
    sd=np.sqrt(2*(a*u)**2*(1+2*A2)+2*(b*u)**2)
    return E,sd

def Nid_analitico(m,e2):
    Ndet=2*((ZA+ZB)/e2)**2
    def f(N):
        E,sd=analitico(m,e2,N)
        return (E-np.log(N))-ZA*sd
    lo,hi=Ndet*0.5, Ndet*1e6
    return brentq(f,lo,hi,xtol=1,rtol=1e-10)

print("VALIDACAO: N_id analitico vs Monte Carlo (2x2 exato)")
print(f"{'m':>3}{'e^2':>7}{'N_id analitico':>16}{'MC (antes)':>12}")
print("-"*40)
MC={(2,0.1):None,(4,0.1):None,(6,0.1):None,
    (2,0.3):11990,(4,0.3):22116,(6,0.3):35558,
    (2,1.0):None,(4,1.0):None,(6,1.0):None}
for e2 in (0.1,0.3,1.0):
    for m in (2,4,6):
        Na=Nid_analitico(m,e2)
        ref=MC[(e2,m)]
        r=f"{ref}" if ref else "-"
        print(f"{m:>3}{e2:>7.2f}{Na:>16.0f}{r:>12}")

print("\n=== C(e^2) medido e forma fechada ===")
print(f"{'e^2':>7}{'C medido':>11}")
cs=[]
for e2 in (0.05,0.1,0.2,0.3,0.5,0.7,1.0,1.5,2.0,3.0):
    Ndet=2*((ZA+ZB)/e2)**2
    Cs=[]
    for m in (2,4,6):
        N=Nid_analitico(m,e2); Cs.append((N/Ndet)/(2*m+7)**2)
    C=np.mean(Cs); cs.append((e2,C))
    print(f"{e2:>7.2f}{C:>11.4f}  (dispersao em m {np.std(Cs)/C*100:.2f}%)")

e=np.array([c[0] for c in cs]); C=np.array([c[1] for c in cs])
forms={
 "c1*e2/(1+c2*e2)": (lambda x,c1,c2: c1*x/(1+c2*x), [1.0,1.0]),
 "c1/(e2+c2)":      (lambda x,c1,c2: c1/(x+c2), [1.0,1.0]),
 "c1*x^c2":         (lambda x,c1,c2: c1*x**c2, [1.0,0.5]),
 "c1*x/(c2+x)^2":   (lambda x,c1,c2: c1*x/(c2+x)**2,[1.0,1.0]),
}
print("\najustes de C(e^2):")
for n,(f,p0) in forms.items():
    try:
        p,_=curve_fit(f,e,C,p0=p0,maxfev=100000)
        res=f(e,*p)-C
        print(f"  {n:<20} params={np.round(p,4)} "
              f"rms_rel={np.sqrt(np.mean((res/C)**2))*100:.3f}%")
    except Exception as ex:
        print(f"  {n:<20} falhou: {ex}")
