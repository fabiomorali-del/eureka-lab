"""A ESTRUTURA FECHADA da identificacao de ordem.

Fato 1 (exato): chi_m e chi_p saem de um Gaussiano 2x2 na base {e1,e2}.
Fato 2: a matriz de informacao e'  G = [[a,c],[c,b]] e
        det(G) = ab(1-R^2),  logo  kappa(G) = (1+R)/(1-R).
Com 1-R^2 = 1/(2m+7)^2 EXATO (do #15: R^2 = 1 - 1/(2m+7)^2):
        1-R^2 = 1/(2m+7)^2.
Testar: kappa = (1+R)/(1-R) ~ (2m+7)^2/2?  e o custo de N escala como isso?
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

print("FATO 2: 1-R^2 vs 1/(2m+7)^2, e kappa=(1+R)/(1-R)")
print(f"{'m':>3}{'R':>12}{'1-R^2':>13}{'1/(2m+7)^2':>13}{'kappa':>12}{'(2m+7)^2/2':>12}")
print("-"*68)
for m in range(2,9):
    a,b,c,R=gram(20000,m)
    print(f"{m:>3}{R:>12.6f}{1-R*R:>13.3e}{1/(2*m+7)**2:>13.3e}"
          f"{(1+R)/(1-R):>12.1f}{(2*m+7)**2/2:>12.1f}")

# --- potencia com o limiar REAL do BIC: Delta > log N
def power_bic(N,m,e2,reps=300000,seed=0):
    rng=np.random.default_rng(seed)
    a,b,c,R=gram(N,m)
    det=a*b*(1-R*R)
    G=np.array([[b,-c],[-c,a]])/det
    L=np.linalg.cholesky(G)
    xi=L@rng.standard_normal((2,reps))
    A=np.sqrt(e2*N/a)
    D=a*(1-R*R)*(A+xi[0])**2-b*(1-R*R)*xi[1]**2
    return float(np.mean(D>np.log(N)))

print("\n=== N_id com limiar BIC (Delta > log N), e^2=0.30 ===")
e2=0.30; Ndet=2*((3+1.6449)/e2)**2
print(f"N_det (lei #09) = {Ndet:.0f}")
print(f"{'m':>3}{'N_id':>10}{'N_id/N_det':>12}{'(2m+7)^2':>11}{'razao':>8}")
print("-"*46)
razoes={}
for m in range(2,7):
    lo,hi=int(Ndet),int(Ndet*4e4)
    for _ in range(60):
        mid=int(np.sqrt(lo*hi))
        p=power_bic(mid,m,e2,200000)
        if p<0.95: lo=mid
        else: hi=mid
    Nid=hi; razoes[m]=Nid/Ndet
    print(f"{m:>3}{Nid:>10}{razoes[m]:>12.0f}{(2*m+7)**2:>11}"
          f"{razoes[m]/(2*m+7)**2:>8.2f}")

print("\n>>> se a razao/(2m+7)^2 for ~constante, a LEI DO CUSTO e' (2m+7)^2,")
print("    nao (2m+7)^4. Minha lei do #16 estava errada por (2m+7)^2.")
