"""Refaz o #04 com a familia REAL do #02 (1/r^2, nao 1/r^3).

Pergunta: o numero '75% de falso positivo' depende da troca de base?
"""
import numpy as np
from scipy.optimize import curve_fit
from scipy import stats
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))

V = {
 "Hayward":    lambda r: sqv(1-RS*r**2/(r**3+1.0**3)),
 "Bardeen":    lambda r: sqv(1-RS*r**2/(r**2+1.0**2)**1.5),
 "SimpVisser": lambda r: sqv(1-RS/np.sqrt(r**2+1.0**2)),
 "Exponencial":lambda r: sqv(1-(RS/r)*np.exp(-0.6/r)),
 "Schwarz":    lambda r: sqv(1-RS/r),
}
def f02(r,rs,a): return np.sqrt(np.clip(1-rs/r+a*(rs/r)**2,0,None))   # REAL do #02
def f04(r,rs,a): return np.sqrt(np.clip(1-rs/r+a/r**3,0,None))         # usado no #04

def e_de(g,f,N=20000):
    r=np.geomspace(3.05,60.0,N); y=g(r)
    p,_=curve_fit(f,r,y,p0=[3.0,0.01],maxfev=400000)
    return float(np.sqrt(np.mean((y-f(r,*p))**2))/SIGMA)

print("e = residuo sistematico / sigma, sem ruido. N=20000, r=geomspace(3.05,60)")
print(f"{'fisica':<12}{'e (1/r^2, #02 real)':>22}{'e (1/r^3, #04)':>18}{'razao':>9}")
print("-"*64)
E={}
for n,g in V.items():
    e2=e_de(g,f02); e3=e_de(g,f04); E[n]=(e2,e3)
    print(f"{n:<12}{e2:>22.4f}{e3:>18.4f}{(e3/e2 if e2>1e-9 else float('nan')):>9.3f}")

print("\n=== N95 exigido (z=3, poder 95%) com cada base ===")
print(f"{'fisica':<12}{'N95 1/r^2':>12}{'N95 1/r^3':>12}{'mudou?':>10}")
print("-"*48)
for n,(e2,e3) in E.items():
    if n=="Schwarz": continue
    N2=2*((3.0+1.6449)/e2**2)**2; N3=2*((3.0+1.6449)/e3**2)**2
    print(f"{n:<12}{N2:>12.0f}{N3:>12.0f}{'SIM' if abs(N2/N3-1)>0.2 else 'nao':>10}")

print("\n=== E o 'corte fixo 1.5' com a familia do #02? ===")
print("  Com 1/r^2 aparece degenerescencia extrema rs-alpha (rho~0.92):")
r=np.geomspace(3.05,60.0,200)
for n in ("Hayward","Schwarz"):
    y=V[n](r)+np.random.default_rng(0).normal(0,SIGMA,r.size)
    p,C=curve_fit(f02,r,y,p0=[3.0,0.01],sigma=np.full_like(r,SIGMA),maxfev=200000)
    rho=C[0,1]/np.sqrt(C[0,0]*C[1,1])
    print(f"    {n:<10} rho(rs,alpha)={rho:+.4f}  sigma_alpha={np.sqrt(C[1,1]):.5f}")
print("\n  Isso e' o que o #02 documentou (rho=0.92). A familia 1/r^3 do #04 tem")
print("  correlacao DIFERENTE -- sao problemas estatisticos distintos.")
