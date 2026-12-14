"""A LEI VERDADEIRA (limiar 0).

MOTIVO DO ERRO ANTERIOR: usei limiar Delta > log N. Mas as duas familias tem
o MESMO k (base + 1 termo), logo os k*ln N do BIC se CANCELAM. O teste correto
e' chi_m < chi_p, isto e' Delta > 0.

  Delta = a u (A+xi1)^2 - b u xi2^2,   u = 1-R^2,  A^2 = e2 N/a
  E[Delta]   = e2 N u
  Var(Delta) = 4u(e2 N + 1)
  Poder 95% (limiar 0):  e2 N u > 2 za sqrt(u(e2N+1))

  e2 N >> 1  =>  N_id = 4 za^2 / (e2 u) = 2 za^2 (2m+7)^2 / e2
  N_det = 2(za+zb)^2/e2^2
  ------------------------------------------------------------
  N_id / N_det = [2 za^2/(za+zb)^2] e2 (2m+7)^2 = 0.8346 e2 (2m+7)^2
  ------------------------------------------------------------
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
    bb=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t*w)); return t-X@bb
def ABCD(m,N=40000):
    r=desenho(N); u0,su,w,X=base(r)
    e1=proj(1.0/r**m,w,X); e2=proj(1.0/r**(m+1),w,X)
    a=float(np.sum(w*e1*e1)); b=float(np.sum(w*e2*e2)); c=float(np.sum(w*e1*e2))
    return a,b,c,c/np.sqrt(a*b)

CACHE={}
def gram_unit(m,N=40000):
    if m not in CACHE:
        a,b,c,R=ABCD(m,N); u=1-R*R
        G=np.array([[b,-c],[-c,a]])/(a*b*u)
        CACHE[m]=(G,u,a,b)
    return CACHE[m][0],CACHE[m][1]
def ab(m):
    gram_unit(m); return CACHE[m][2],CACHE[m][3]

def power_2d(N,m,e2,reps=300000,seed=0,thr=0.0):
    rng=np.random.default_rng(seed)
    G,u=gram_unit(m)
    a,b=ab(m)
    L=np.linalg.cholesky(G)
    xi=L@rng.standard_normal((2,reps))
    A=np.sqrt(e2*N/a)
    D=a*u*(A+xi[0])**2-b*u*xi[1]**2
    return float(np.mean(D>thr)), float(np.mean(D)), float(np.std(D))
def Nid(m,e2,reps=150000,target=0.95):
    lo,hi=1e2,5e13
    for _ in range(55):
        mid=int(np.sqrt(lo*hi))
        p,_,_=power_2d(mid,m,e2,reps)
        if p<target: lo=mid
        else: hi=mid
    return hi

print("=== Var exata: 4u(e2N+1) ===")
print(f"{'m':>3}{'e^2':>5}{'N':>8}{'E[D]':>10}{'e2Nu':>10}{'sd med':>9}{'sd teor':>9}")
print("-"*54)
for m in (2,4):
    for e2 in (0.3,1.0):
        for N in (500,5000):
            _,Ed,sd=power_2d(N,m,e2,400000)
            _,u=gram_unit(m)
            print(f"{m:>3}{e2:>5.1f}{N:>8}{Ed:>10.3f}{e2*N*u:>10.3f}"
                  f"{sd:>9.3f}{2*np.sqrt(u*(e2*N+1)):>9.3f}")

K=2*ZA**2/(ZA+ZB)**2
print(f"\n=== A LEI.  K teorico = {K:.4f} ===")
print(f"{'e^2':>6}{'m':>4}{'N_id':>12}{'razao':>9}{'lei':>9}{'ratio':>8}")
print("-"*48)
rows=[]
for e2 in (0.3,1.0,3.0):
    Ndet=2*((ZA+ZB)/e2)**2
    for m in (2,4,6):
        N=Nid(m,e2); razao=N/Ndet; lei=K*e2*(2*m+7)**2
        rows.append((e2,m,N,razao,lei,razao/lei))
        print(f"{e2:>6.1f}{m:>4}{N:>12.0f}{razao:>9.2f}{lei:>9.2f}{razao/lei:>8.3f}")
rr=np.array([r[5] for r in rows])
print(f"\nrazao medida / lei: media={rr.mean():.3f}  dispersao={rr.std()/rr.mean()*100:.1f}%")
print("  Se dispersao for pequena, a lei e' VALIDADA com coeficiente empírico")
print("  =", f"{K*rr.mean():.3f}")
