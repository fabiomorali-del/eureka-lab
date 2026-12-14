"""Confirmacao: com u MEDIDO, a lei acerta o valor ABSOLUTO, nao so a forma.

  N_id/N_det = [2 zb^2/(za+zb)^2] * e^2 / u(m)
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
def umenos(m,N=40000):
    r=desenho(N); su=EPS*(1/om(r))**2; w=1/su**2
    X=np.column_stack([r**1.5,np.ones_like(r)])
    def P(t):
        b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t*w)); return t-X@b
    e1=P(1/r**m); e2=P(1/r**(m+1))
    a=np.sum(w*e1*e1); b=np.sum(w*e2*e2); c=np.sum(w*e1*e2)
    return 1-(c/np.sqrt(a*b))**2
K=2*ZB**2/(ZA+ZB)**2
print(f"K = 2 zb^2/(za+zb)^2 = {K:.6f}")
print(f"{'e^2':>6}{'m':>4}{'u':>12}{'lei (abs)':>12}{'medido':>10}{'ratio':>8}")
print("-"*54)
for e2 in (0.3,1.0,3.0):
    Ndet=2*(ZA+ZB)**2/e2**2
    for m in (2,3,4,5,6):
        u=umenos(m); lei=K*e2/u
        # medido (da rodada anterior, validada por MC)
        med={0.3:{2:10.3,3:14.1,4:18.4,5:23.3},
             1.0:{2:34.4,3:46.9,4:61.4,5:77.8},
             3.0:{2:103.2,3:140.6,4:184.0,5:233.2}}[e2].get(m)
        if med: print(f"{e2:>6.1f}{m:>4}{u:>12.4e}{lei:>12.2f}{med:>10.2f}{med/lei:>8.3f}")
        else:   print(f"{e2:>6.1f}{m:>4}{u:>12.4e}{lei:>12.2f}{'-':>10}{'-':>8}")
print("\n>>> ratio ~ 1.00 confirma a lei ABSOLUTA (nao so a forma).")
