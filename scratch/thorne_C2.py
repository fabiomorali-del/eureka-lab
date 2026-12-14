"""FORMA FECHADA: a equacao 2x2 colapsa porque a,b ~ N.

a = N*at, b = N*bt, u = 1-R^2 (independentes de N, para desenho de forma fixa)
  E[Delta] = e2*N*u
  sd       = N*u*sqrt(2 at^2 (1+2 e2/at) + 2 bt^2)  == N*u*S
  poder 95%: E - log N = za*sd
  =>  N (e2 u - za S) = log N   =>  N = log N / (e2 u - za S)

Iteracao de ponto fixo. Sem brentq, sem refazer a Gram.
"""
import numpy as np
np.seterr(all='ignore')
MOM,ASPIN,EPS=1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0
ZA=3.0
def om(r): return np.sqrt(MOM)/(r**1.5+ASPIN*np.sqrt(MOM))
def desenho(N,q=1.0):
    lo,hi=RMIN**(-q),RMAX**(-q); u=(np.arange(N)+0.5)/N
    return (lo+u*(hi-lo))**(-1.0/q)
def base(r):
    u0=1.0/om(r); su=EPS*u0**2; w=1.0/su**2
    X=np.column_stack([r**1.5,np.ones_like(r)]); return u0,su,w,X
def proj(t,w,X):
    bb=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t*w)); return t-X@bb
def coefs(m,N=20000):
    r=desenho(N); u0,su,w,X=base(r)
    e1=proj(1.0/r**m,w,X); e2=proj(1.0/r**(m+1),w,X)
    a=float(np.sum(w*e1*e1)); b=float(np.sum(w*e2*e2)); c=float(np.sum(w*e1*e2))
    return a/N, b/N, 1-(c/np.sqrt(a*b))**2

print("convergencia de at,bt,u com N (m=2):")
for N in (2000,8000,20000,60000):
    at,bt,u=coefs(2,N); print(f"  N={N:>6}: at={at:.5e} bt={bt:.5e} u={u:.6e}")

EQ={}
for m in range(2,10): EQ[m]=coefs(m,40000)

def Nid(m,e2):
    at,bt,u=EQ[m]
    S=np.sqrt(2*at**2*(1+2*e2/at)+2*bt**2)
    den=e2*u-ZA*S
    if den<=0: return np.inf
    N=1e4
    for _ in range(200):
        N=np.log(N)/den
    return N

print("\n=== LEI: N_id/N_det = C(e2) * (2m+7)^2 ===")
print(f"{'e^2':>6}{'m':>4}{'N_id':>13}{'C':>10}")
C_tab={}
for e2 in (0.05,0.1,0.2,0.3,0.5,0.7,1.0,1.5,2.0,3.0,5.0):
    Ndet=2*((ZA+1.6449)/e2)**2
    cs=[]
    for m in (2,4,6,8):
        N=Nid(m,e2); c=(N/Ndet)/(2*m+7)**2; cs.append(c)
        if m==2: print(f"{e2:>6.2f}{m:>4}{N:>13.0f}{c:>10.4f}")
        else:    print(f"{'':>6}{m:>4}{N:>13.0f}{c:>10.4f}")
    C_tab[e2]=(np.mean(cs),np.std(cs)/np.mean(cs))
    print(f"{'':>6}{'C medio':>4}{'':>13}{np.mean(cs):>10.4f}"
          f"  disp={np.std(cs)/np.mean(cs)*100:.3f}%")

print("\n=== C(e2) e seu limite ===")
es=sorted(C_tab)
print(f"{'e^2':>6}{'C':>10}{'C*e2':>10}")
for e2 in es:
    print(f"{e2:>6.2f}{C_tab[e2][0]:>10.4f}{C_tab[e2][0]*e2:>10.4f}")
print("\nSe C*e2 -> constante, entao C ~ 1/e2 e N_id/N_det ~ (2m+7)^2/e2.")

# teste da assintotica C = A/e2 + B
x=np.array(es); y=np.array([C_tab[e][0] for e in es])
M=np.column_stack([1/x,np.ones_like(x)])
sol,res,_,_=np.linalg.lstsq(M,y,rcond=None)
pred=M@sol
print(f"\najuste C = A/e2 + B: A={sol[0]:.4f} B={sol[1]:.4f} "
      f"rms_rel={np.sqrt(np.mean(((pred-y)/y)**2))*100:.2f}%")
print(f"  A ~ 0.5? {sol[0]:.4f}")
