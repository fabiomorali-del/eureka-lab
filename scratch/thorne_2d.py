"""O TESTE: a identificacao tem dimensao efetiva 2?

Reivindicacao: para escolher entre m e m+1, os chi2 completos saem de um
problema GAUSSIANO 2x2. Logo a potencia depende so da Gram G dos dois
residuos, e NAO cresce como o chi2 cheio.

Derivacao (completa, sem aproximacao):
  e1 = P_perp,X (1/r^m),  e2 = P_perp,X (1/r^(m+1))
  a=<e1,e1>_w, b=<e2,e2>_w, c=<e1,e2>_w, R=c/sqrt(ab)
  y = u0 + A t_m + n  =>  em span{e1,e2}: y_coords = A(1,0)+xi, xi~N(0,G^-1)
  chi_m = b(1-R^2) xi2^2
  chi_p = a(1-R^2) (A+xi1)^2
  Delta = chi_p - chi_m

Se for exato, valido contra simulacao completa.
"""
import numpy as np
np.seterr(all='ignore')
MOM,ASPIN,EPS = 1.5,0.8,1e-5
RMIN,RMAX = 3.2,200.0
def om(r): return np.sqrt(MOM)/(r**1.5+ASPIN*np.sqrt(MOM))
def desenho(N,q=1.0):
    lo,hi=RMIN**(-q),RMAX**(-q); u=(np.arange(N)+0.5)/N
    return (lo+u*(hi-lo))**(-1.0/q)
def base(r):
    u0=1.0/om(r); su=EPS*u0**2; w=1.0/su**2
    X=np.column_stack([r**1.5,np.ones_like(r)]); return u0,su,w,X
def proj(t,w,X):
    bb=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t*w)); return t-X@bb

def gram(N,m,q=1.0):
    r=desenho(N,q); u0,su,w,X=base(r)
    e1=proj(1.0/r**m,w,X); e2=proj(1.0/r**(m+1),w,X)
    a=float(np.sum(w*e1*e1)); b=float(np.sum(w*e2*e2)); c=float(np.sum(w*e1*e2))
    R=c/np.sqrt(a*b)
    return a,b,c,R,w,u0,r

def power_2d(N,m,e2,reps=200000,rng=None):
    rng = rng or np.random.default_rng(0)
    a,b,c,R,*_=gram(N,m)
    det=a*b*(1-R*R)
    G=np.array([[b/det,-c/det],[-c/det,a/det]])
    L=np.linalg.cholesky(G)
    xi=L@rng.standard_normal((2,reps))
    A=np.sqrt(e2*N/a)
    d=a*(1-R*R)*(A+xi[0])**2-b*(1-R*R)*xi[1]**2
    return float(np.mean(d>0)), float(np.mean(d)), float(np.std(d))

def power_full(N,m,e2,reps=600,seed=1):
    rng=np.random.default_rng(seed)
    r=desenho(N); u0,su,w,X=base(r)
    e1p=proj(1.0/r**m,w,X)
    e1=np.sqrt(np.mean(w*e1p**2))
    A=np.sqrt(e2)/e1
    sw=np.sqrt(w)
    Xm=np.column_stack([X,r**(-m)]); Xp=np.column_stack([X,r**(-(m+1))])
    Qm,_=np.linalg.qr(Xm*sw[:,None]); Qp,_=np.linalg.qr(Xp*sw[:,None])
    cnt=0
    t=r**(-m)
    for _ in range(reps):
        y=u0+A*t+rng.standard_normal(N)/sw
        yw=y*sw
        rm=yw-Qm@(Qm.T@yw); rp=yw-Qp@(Qp.T@yw)
        if rm@rm<rp@rp: cnt+=1
    return cnt/reps

print("VALIDACAO: 2D vs simulacao completa (m=2, e^2=0.30)")
print(f"{'N':>6}{'poder 2D':>10}{'poder full':>12}{'E[D] 2D':>11}{'predito':>10}")
print("-"*52)
e2=0.30
for N in (479,2000,8000):
    p2,Ed,sd=power_2d(N,2,e2,400000)
    pf=power_full(N,2,e2)
    pred=e2*N*0  # placeholder
    a,b,c,R,*_=gram(N,2)
    pred=e2*N*(1-R*R)
    print(f"{N:>6}{p2:>10.3f}{pf:>12.3f}{Ed:>11.2f}{pred:>10.2f}")
print("\n(se E[D] bate com o predito e os poderes batem, o teorema 2x2 e' exato)")
