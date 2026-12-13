import numpy as np
from scipy.optimize import curve_fit
import sympy as sp
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))

rr,l=sp.symbols('r l',positive=True); x=sp.symbols('x',positive=True)
F={"Hayward":    (1-3*rr**2/(rr**3+l**3), lambda r: sqv(1-RS*r**2/(r**3+1))),
   "Bardeen":    (1-3*rr**2/(rr**2+l**2)**sp.Rational(3,2), lambda r: sqv(1-RS*r**2/(r**2+1)**1.5)),
   "SimpVisser": (1-3/sp.sqrt(rr**2+l**2), lambda r: sqv(1-RS/np.sqrt(r**2+1))),
   "Exponencial":(1-(3/rr)*sp.exp(-l/rr), lambda r: sqv(1-(RS/r)*np.exp(-0.6/r)))}
def fam(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))

# coeficientes da serie exata de f (l=1)
COEF={}
for n,(fs,_) in F.items():
    s=sp.Poly(sp.expand(sp.series(fs.subs({rr:1/x,l:1}),x,0,10).removeO()),x)
    COEF[n]={k:float(s.coeff_monomial(x**k)) for k in range(1,10)}

r=np.geomspace(3.05,60.0,20000)
print(f"{'fisica':<12}{'termos usados':>14}{'e_anal':>10}{'e_med':>10}{'razao':>8}")
print("-"*56)
for n,(fs,g) in F.items():
    y=g(r); p,_=curve_fit(fam,r,y,p0=[3.0,1.0],maxfev=400000)
    e_me=float(np.sqrt(np.mean((y-fam(r,*p))**2))/SIGMA)
    J=np.column_stack([-1/(2*y*r), 1/(2*y*r**3)])
    for nterm in (1,3,6):
        ks=[k for k in sorted(COEF[n]) if k not in (1,3) and COEF[n][k]!=0][:nterm]
        df=np.zeros_like(r); 
        for k in ks: df+=COEF[n][k]/r**k
        d=(df/(2*y))/SIGMA
        beta,*_=np.linalg.lstsq(J,d,rcond=None); dd=d-J@beta
        e_an=float(np.sqrt(np.mean(dd**2)))
        print(f"{n if nterm==1 else '':<12}{str(ks[:nterm]):>14}{e_an:>10.5f}{e_me:>10.5f}{e_me/e_an:>8.3f}")
