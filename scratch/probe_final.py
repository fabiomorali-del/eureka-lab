import numpy as np
from scipy.optimize import curve_fit
from scipy import stats
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))
V={"Hayward":    lambda r: sqv(1-RS*r**2/(r**3+1)),
   "Bardeen":    lambda r: sqv(1-RS*r**2/(r**2+1)**1.5),
   "SimpVisser": lambda r: sqv(1-RS/np.sqrt(r**2+1)),
   "Exponencial":lambda r: sqv(1-(RS/r)*np.exp(-0.6/r)),
   "Schwarz":    lambda r: sqv(1-RS/r)}
def fam(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))

def e_assint(g,N=20000):
    r=np.geomspace(3.05,60.0,N); y=g(r)
    p,_=curve_fit(fam,r,y,p0=[3.0,1.0],maxfev=400000)
    return float(np.sqrt(np.mean((y-fam(r,*p))**2))/SIGMA)

ALPHA=2.7e-3; ZA=stats.norm.isf(ALPHA/2); ZB=stats.norm.isf(0.05)
print(f"z_alpha(duas caudas, {ALPHA})={ZA:.3f}  z_beta(95%)={ZB:.3f}")
print("LEI: chi2_red-1 ~ N(e^2, 2/dof).  Poder = Phi(e^2*sqrt(dof/2) - z_a)")
print("  N50  = 2(z_a/e^2)^2 ;  N95 = 2((z_a+z_b)/e^2)^2\n")

def poder(g,N,nseed=200):
    r=np.geomspace(3.05,60.0,N); dof=N-2
    C=stats.chi2.isf(ALPHA,dof)/dof          # limiar EXATO
    rg=np.random.default_rng(1234); rej=0
    for _ in range(nseed):
        y=g(r)+rg.normal(0,SIGMA,N)
        p,_=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=200000)
        if np.sum(((y-fam(r,*p))/SIGMA)**2)/dof > C: rej+=1
    return rej/nseed

print(f"{'fisica':<12}{'e':>9}{'N50 pred':>10}{'poder':>7}{'N95 pred':>10}{'poder':>7}")
print("-"*56)
E={}
for n,g in V.items():
    if n=="Schwarz": continue
    e=e_assint(g); E[n]=e
    N50=max(int(2*(ZA/e**2)**2),12); N95=max(int(2*((ZA+ZB)/e**2)**2),20)
    print(f"{n:<12}{e:>9.4f}{N50:>10}{poder(g,N50)*100:>6.0f}%{N95:>10}{poder(g,N95)*100:>6.0f}%")

print("\n=== controle nulo: Schwarzschild nunca deve rejeitar, em qualquer N ===")
for N in (200,5000):
    print(f"  N={N:<6} poder(pseudo-null) = {poder(V['Schwarz'],N,nseed=200)*100:.1f}%  (deve ser ~0.27%)")
