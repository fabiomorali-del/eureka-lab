"""A ESTRUTURA FECHADA -- derivacao correta.

Delta = chi_p - chi_m.  Com e1 = P_perp,X(1/r^m), e2 = P_perp,X(1/r^(m+1)):
   a=||e1||^2, b=||e2||^2, c=<e1,e2>, R=c/sqrt(ab), u=1-R^2

   E[Delta] = A^2 a u = e2*N*u          (A^2 = e2 N / a)
   Var(Delta) ~ 4 A^2 a u = 4 e2 N u    (termo dominante 2A<e1_perp,n>)
   => sd = 2 sqrt(e2 N u)

   poder 95%:  e2 N u - log N = za * 2 sqrt(e2 N u)

Com x = e2 N u:   x - 6 sqrt(x) = log N   (za=3)
   => N_id/N_det = [x e2 / (2(za+zb)^2)] * (2m+7)^2
   e C(e2) = x e2 / (2(za+zb)^2), logo C ~ e2 quando x varia pouco.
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
def umenosR2(m,N=40000):
    r=desenho(N); u0,su,w,X=base(r)
    e1=proj(1.0/r**m,w,X); e2=proj(1.0/r**(m+1),w,X)
    a=float(np.sum(w*e1*e1)); b=float(np.sum(w*e2*e2)); c=float(np.sum(w*e1*e2))
    return 1-(c/np.sqrt(a*b))**2

print("u = 1-R^2 vs 1/(2m+7)^2 vs a forma medida:")
print(f"{'m':>3}{'u medido':>13}{'1/(2m+7)^2':>14}{'razao':>9}")
print("-"*39)
U={}
for m in range(2,10):
    u=umenosR2(m); U[m]=u
    print(f"{m:>3}{u:>13.6e}{1/(2*m+7)**2:>14.6e}{u*(2*m+7)**2:>9.4f}")
print("  razao -> 1 significa u = 1/(2m+7)^2 exato (lei do #15 confirmada)")

def Nid(m,e2):
    u=U[m]
    def f(x):
        return (x-logN)-ZA*2*np.sqrt(x) if False else None
    # resolve por ponto fixo em x, com logN = log(x/(e2 u))
    x=1.0
    for _ in range(400):
        logN=np.log(max(x/(e2*u),2.0))
        x=logN+ZA*2*np.sqrt(x) if False else None
        # resolve t^2 - 2za t - logN = 0
        t=ZA+np.sqrt(ZA*ZA+logN)
        x=t*t
    return x/(e2*u)

print("\n=== N_id/N_det e a forma fechada ===")
print(f"{'e^2':>6}{'m':>4}{'N_id':>12}{'razao':>10}{'C':>9}{'C/e^2':>9}")
print("-"*52)
for e2 in (0.1,0.3,1.0):
    Ndet=2*((ZA+ZB)/e2)**2
    for m in (2,4,6):
        N=Nid(m,e2); r=N/Ndet
        print(f"{e2:>6.2f}{m:>4}{N:>12.0f}{r:>10.1f}{r/(2*m+7)**2:>9.4f}"
              f"{(r/(2*m+7)**2)/e2:>9.3f}")

print("\n=== o limite: se C/e^2 -> const, entao ===")
print("    N_id/N_det = K * e^2 * (2m+7)^2")
print(f"{'e^2':>6}{'C':>9}{'C/e^2':>9}")
print("-"*24)
for e2 in (0.05,0.1,0.2,0.3,0.5,1.0,2.0,5.0):
    Ndet=2*((ZA+ZB)/e2)**2
    cs=[(Nid(m,e2)/Ndet)/(2*m+7)**2 for m in (2,4,6,8)]
    C=np.mean(cs)
    print(f"{e2:>6.2f}{C:>9.4f}{C/e2:>9.3f}")
