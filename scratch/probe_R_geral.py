"""GENERALIZACAO para R(m, m+k). Derivacao:
   int r^-k dlnr ~ a^-k/k  (b>>a)
   <t_m,t_n>_w com w=r^-c: expoente k = m+n+c
   numerador (n=m+k): a^-(2m+k+c)/(2m+k+c)
   denominador: sqrt[a^-(2m+c)/(2m+c) . a^-(2m+2k+c)/(2m+2k+c)]
   soma dos expoentes = 4m+2k+2c -> metade = 2m+k+c  CANCELA
   =>  R(m,m+k) = sqrt[(2m+c)(2m+2k+c)] / (2m+k+c)
   Para c=6: R = sqrt[(2m+6)(2m+2k+6)]/(2m+k+6)
"""
import numpy as np
M,A,EPS=1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0
def om_kerr(r): return np.sqrt(M)/(r**1.5+A*np.sqrt(M))

def R_num(m,k,N=2400,c_exp=6,rmin=RMIN,rmax=RMAX):
    """c_exp=6 -> peso w=Omega^4 ~ r^-6 (o correto). c_exp=0 -> sem peso."""
    r=np.geomspace(rmin,rmax,N); u0=1.0/om_kerr(r)
    su=EPS*u0**2
    if c_exp==6: w=1.0/su**2
    else:        w=np.ones_like(r)      # sem peso
    X=np.column_stack([r**1.5,np.ones_like(r)])
    def proj(m):
        t=1.0/r**m
        b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t*w)); return t-X@b
    d1,d2=proj(m),proj(m+k)
    return float(np.mean(w*d1*d2))/np.sqrt(float(np.mean(w*d1**2))*float(np.mean(w*d2**2)))

def R_teo(m,k,c_exp=6):
    return np.sqrt((2*m+c_exp)*(2*m+2*k+c_exp))/(2*m+k+c_exp)

print("="*78)
print("A) R(m,m+k) com peso correto (c=6). Formula vs numerico")
print("="*78)
print(f"  {'m':>3}{'k':>3}{'R numerico':>15}{'R formula':>14}{'dif':>12}")
mx=0
for m in (2,5,10):
    for k in (1,2,3,5,8):
        rn=R_num(m,k); rt=R_teo(m,k)
        mx=max(mx,abs(rn-rt))
        print(f"  {m:>3}{k:>3}{rn:>15.7f}{rt:>14.7f}{rn-rt:>12.2e}")
print(f"  max |dif| = {mx:.2e}")

print()
print("="*78)
print("B) O '6' e' o expoente do PESO. Sem peso (c=0) a formula muda:")
print("="*78)
print(f"  {'m':>3}{'k':>3}{'R num (c=0)':>15}{'formula c=0':>15}{'dif':>12}")
for m in (2,5):
    for k in (1,2,4):
        rn=R_num(m,k,c_exp=0); rt=R_teo(m,k,c_exp=0)
        print(f"  {m:>3}{k:>3}{rn:>15.7f}{rt:>15.7f}{rn-rt:>12.2e}")
print()
print("  c=0 => R = sqrt(4m(m+k))/(2m+k) = 2sqrt(m(m+k))/(2m+k)")
print("  c=6 => R = sqrt((2m+6)(2m+2k+6))/(2m+k+6)")
print("  A formula e' uma familia de UM parametro (o expoente do peso).")

print()
print("="*78)
print("C) k=1: confere com o Exp #15?")
print("="*78)
for m in (2,4,8):
    print(f"  m={m}: geral={R_teo(m,1):.7f}  exp15={np.sqrt(1-1/(2*m+7)**2):.7f}"
          f"  igual={abs(R_teo(m,1)-np.sqrt(1-1/(2*m+7)**2))<1e-12}")
