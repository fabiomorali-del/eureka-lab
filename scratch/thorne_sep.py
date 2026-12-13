"""SEPARABILIDADE: N_id/N_det = C(e^2) * (2m+7)^2 ?

Se C nao depender de m e a potencia de m nao depender de e^2, os dois efeitos
FATORAM. Isso e' a estrutura: custo = (SNR) x (geometria das ordens).
"""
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
def gram(N,m):
    r=desenho(N); u0,su,w,X=base(r)
    e1=proj(1.0/r**m,w,X); e2=proj(1.0/r**(m+1),w,X)
    a=float(np.sum(w*e1*e1)); b=float(np.sum(w*e2*e2)); c=float(np.sum(w*e1*e2))
    return a,b,c,c/np.sqrt(a*b)
def power_bic(N,m,e2,reps=150000,seed=0):
    rng=np.random.default_rng(seed)
    a,b,c,R=gram(N,m)
    det=a*b*(1-R*R)
    G=np.array([[b,-c],[-c,a]])/det
    L=np.linalg.cholesky(G)
    xi=L@rng.standard_normal((2,reps))
    A=np.sqrt(e2*N/a)
    D=a*(1-R*R)*(A+xi[0])**2-b*(1-R*R)*xi[1]**2
    return float(np.mean(D>np.log(N)))
def Nid(m,e2):
    Ndet=2*((3+1.6449)/e2)**2
    lo,hi=int(max(Ndet,10)),int(Ndet*1e5)
    for _ in range(45):
        mid=int(np.sqrt(lo*hi))
        if power_bic(mid,m,e2)<0.95: lo=mid
        else: hi=mid
    return hi

print(f"{'e^2':>6}{'m':>4}{'N_id/N_det':>12}{'/ (2m+7)^2':>13}{'C':>9}")
print("-"*46)
tab={}
for e2 in (0.10, 0.30, 1.0):
    for m in (2,4,6):
        N=Nid(m,e2); Ndet=2*((3+1.6449)/e2)**2
        ratio=N/Ndet; k=(2*m+7)**2
        tab[(e2,m)]=ratio/k
        print(f"{e2:>6.2f}{m:>4}{ratio:>12.1f}{k:>13}{ratio/k:>9.4f}")

print("\nC por e^2:");
for e2 in (0.10,0.30,1.0):
    cs=[tab[(e2,m)] for m in (2,4,6)]
    print(f"  e^2={e2}: C = {np.mean(cs):.4f} +- {np.std(cs):.4f} "
          f"(dispersao {np.std(cs)/np.mean(cs)*100:.1f}%)")
print("\nSe a dispersao em m for << variacao em e^2, os efeitos FATORAM.")
