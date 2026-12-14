"""A LEI VERDADEIRA (limiar correto = 0).

Mesmo k nas duas familias (base + 1 termo) => os k ln N do BIC CANCELAM.
A comparacao e' apenas chi_m < chi_p, i.e. Delta > 0.

Com  Delta = a u (A+xi1)^2 - b u xi2^2,  u=1-R^2,  A^2=e^2 N/a:
   E[Delta] = e^2 N u
   Var(Delta) = 4u(e^2 N + 1)      [derivacao exata, ver abaixo]
   sd = 2 sqrt(u(e^2 N + 1))

Poder 95% (limiar 0):  E > za sd
   e^2 N u > 2 za sqrt(u(e^2 N+1))
   => (e^2 N u)^2 > 4 za^2 u (e^2N + 1)
   => para e^2 N >> 1:  e^2 N u > 4 za^2
   => N_id = 4 za^2 (2m+7)^2 / e^2        (usando u = 1/(2m+7)^2)

   N_det = 2 (za+zb)^2 / e^4
   ---------------------------------------------------
   N_id / N_det = [2 za^2/(za+zb)^2] * e^2 * (2m+7)^2
   ---------------------------------------------------
   com za=3, zb=1.6449:  coeficiente = 0.8346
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
def ABCD(m,N=40000):
    r=desenho(N); u0,su,w,X=base(r)
    e1=proj(1.0/r**m,w,X); e2=proj(1.0/r**(m+1),w,X)
    a=float(np.sum(w*e1*e1)); b=float(np.sum(w*e2*e2)); c=float(np.sum(w*e1*e2))
    return a,b,c,c/np.sqrt(a*b)
def gram_unit(m,N=40000):
    a,b,c,R=ABCD(m,N); u=1-R*R
    G=np.array([[b,-c],[-c,a]])/(a*b*u)
    return G,u

def power_2d(N,m,e2,reps=400000,seed=0,thr=0.0):
    rng=np.random.default_rng(seed)
    G,u=gram_unit(m)
    L=np.linalg.cholesky(G)
    xi=L@rng.standard_normal((2,reps))
    a,_,_,_=ABCD(m)
    A=np.sqrt(e2*N/a)
    D=a*u*(A+xi[0])**2-  (a*b/(a))*0  # placeholder
    b=ABCD(m)[1]
    D=a*u*(A+xi[0])**2-b*u*xi[1]**2
    return float(np.mean(D>thr)), float(np.mean(D)), float(np.std(D))

def Nid_for(m,e2,target=0.95,reps=200000):
    lo,hi=1e2,1e12
    for _ in range(60):
        mid=int(np.sqrt(lo*hi))
        p,_,_=power_2d(mid,m,e2,reps)
        if p<target: lo=mid
        else: hi=mid
    return hi

print("=== Validacao da variancia exata: Var = 4u(e2 N + 1) ===")
print(f"{'m':>3}{'e^2':>6}{'N':>9}{'E[D] med':>11}{'e2Nu':>11}{'sd med':>10}{'sd teor':>10}")
print("-"*62)
for m in (2,4):
    for e2 in (0.3,1.0):
        for N in (500,5000):
            _,Ed,sd=power_2d(N,m,e2,400000)
            G,u=gram_unit(m); e2Nu=e2*N*u
            print(f"{m:>3}{e2:>6.1f}{N:>9}{Ed:>11.3f}{e2Nu:>11.3f}"
                  f"{sd:>10.3f}{2*np.sqrt(u*(e2*N+1)):>10.3f}")

print("\n=== A LEI: N_id/N_det = 0.8346 * e^2 * (2m+7)^2 ===")
K=2*ZA**2/(ZA+ZB)**2
print(f"coeficiente teorico K = 2za^2/(za+zb)^2 = {K:.4f}")
print(f"{'e^2':>6}{'m':>4}{'N_id MC':>12}{'razao':>10}{'lei':>10}{'ratio':>8}")
print("-"*52)
for e2 in (0.3,1.0,3.0):
    Ndet=2*((ZA+ZB)/e2)**2
    for m in (2,4,6):
        N=Nid_for(m,e2)
        razao=N/Ndet; lei=K*e2*(2*m+7)**2
        print(f"{e2:>6.1f}{m:>4}{N:>12.0f}{razao:>10.2f}{lei:>10.2f}"
              f"{razao/lei:>8.3f}")
