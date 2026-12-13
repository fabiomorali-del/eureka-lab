import numpy as np
from scipy.optimize import curve_fit
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))
V={"Hayward":lambda r: sqv(1-RS*r**2/(r**3+1)),
   "Bardeen":lambda r: sqv(1-RS*r**2/(r**2+1)**1.5),
   "SimpVisser":lambda r: sqv(1-RS/np.sqrt(r**2+1)),
   "Exponencial":lambda r: sqv(1-(RS/r)*np.exp(-0.6/r)),
   "Schwarz":lambda r: sqv(1-RS/r)}
def fam(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))

def e_de(g,N=20000):
    r=np.geomspace(3.05,60.0,N); y=g(r)
    p,_=curve_fit(fam,r,y,p0=[3.0,1.0],maxfev=400000)
    return float(np.sqrt(np.mean((y-fam(r,*p))**2))/SIGMA)

def poder(g,N,nseed=60,z=3.0):
    r=np.geomspace(3.05,60.0,N); rg=np.random.default_rng(808)
    nl=[]
    for _ in range(nseed):
        y=V["Schwarz"](r)+rg.normal(0,SIGMA,N)
        p,_=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=200000)
        nl.append(np.sum(((y-fam(r,*p))/SIGMA)**2)/(N-2))
    # criterio bilateral: 2*(1-Phi(z)) = 0.0027
    C=np.percentile(nl,100*(1-0.0027))
    rej=0
    for _ in range(nseed):
        y=g(r)+rg.normal(0,SIGMA,N)
        p,_=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=200000)
        if np.sum(((y-fam(r,*p))/SIGMA)**2)/(N-2)>C: rej+=1
    return rej/nseed

E={n:e_de(g) for n,g in V.items()}
print("=== LEI chi2_red = 1 + e^2  (verificacao direta, N=5000) ===")
r=np.geomspace(3.05,60.0,5000)
for n,g in V.items():
    y=g(r); p,_=curve_fit(fam,r,y,p0=[3.0,1.0],maxfev=400000)
    chi=float(np.sum(((y-fam(r,*p))/SIGMA)**2))/(len(r)-2)
    print(f"  {n:<12} chi2_red={chi:.5f}  1+e^2={1+E[n]**2:.5f}  erro={abs(chi-(1+E[n]**2)):.2e}")

print("\n=== PREVISAO SELADA: N95 = 2*z^2/e^4 (z=3) vs poder MEDIDO ===")
print("registrada ANTES desta linha: N95=2*9/e^4")
print(f"{'fisica':<12}{'e':>9}{'N_pred':>9}{'poder@N/4':>11}{'poder@N':>10}{'poder@4N':>10}{'veredito':>10}")
print("-"*72)
for n,g in V.items():
    if n=="Schwarz": continue
    Np=max(int(2*9/E[n]**4),16)
    a=poder(g,max(Np//4,10)); b=poder(g,Np); c=poder(g,min(Np*4,200000))
    ok = "OK" if b>=0.5 else "FALHOU"
    print(f"{n:<12}{E[n]:>9.4f}{Np:>9}{a*100:>10.0f}%{b*100:>9.0f}%{c*100:>9.0f}%{ok:>10}")

print("\n=== ordem do primeiro termo AUSENTE da familia 2p explica o custo ===")
import sympy as sp
rr,l=symbols=sp.symbols('r l',positive=True)
casos={"Hayward":1-3*rr**2/(rr**3+l**3),"Bardeen":1-3*rr**2/(rr**2+l**2)**sp.Rational(3,2),
       "SimpVisser":1-3/sp.sqrt(rr**2+l**2),"Exponencial":1-(3/rr)*sp.exp(-l/rr)}
x=sp.symbols('x',positive=True)
print(f"{'fisica':<12}{'1o ausente':>11}{'coef':>10}{'e medido':>11}{'N_pred':>9}")
print("-"*56)
for n,f in casos.items():
    s=sp.Poly(sp.expand(sp.series(f.subs(rr,1/x),x,0,8).removeO()),x)
    aus=None
    for k in range(1,8):
        if k in (1,3): continue
        c=s.coeff_monomial(x**k)
        if c!=0: aus=(k,float(c.subs(l,1))); break
    print(f"{n:<12}{'1/r^'+str(aus[0]):>11}{aus[1]:>10.3f}{E[n]:>11.4f}{2*9/E[n]**4:>9.0f}")
