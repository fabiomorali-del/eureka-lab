import numpy as np
from scipy.optimize import least_squares, curve_fit
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))
r = np.geomspace(3.05,60.0,3000)
G = {"Hayward":  lambda r: sqv(1-RS*r**2/(r**3+1.0**3)),
     "Bardeen":  lambda r: sqv(1-RS*r**2/(r**2+1.0**2)**1.5),
     "SimpVisser":lambda r: sqv(1-RS/np.sqrt(r**2+1.0**2)),
     "Exponencial":lambda r: sqv(1-(RS/r)*np.exp(-0.6/r))}

def model(p, r):
    rs,a,b = p
    return np.sqrt(np.clip(1-rs/r + a/(r-b),0,None))

def fit_rac(g, rs_bounds=(0.1,6.0), b_bounds=(-30,-0.01)):
    y=g(r)
    best=None
    for rs0 in (1.,3.,5.):
        for b0 in (-0.3,-1.,-3.,-10.):
            for a0 in (-10.,-1.,1.):
                try:
                    res=least_squares(lambda p: model(p,r)-y, [rs0,a0,b0],
                        bounds=([rs_bounds[0],-50,b_bounds[0]],[rs_bounds[1],50,b_bounds[1]]),
                        max_nfev=20000)
                    e=np.sqrt(np.mean(res.fun**2))/SIGMA
                    if best is None or e<best[0]: best=(e,res.x)
                except Exception: pass
    return best

print("Fit RACIONAL com fisica preservada: rs>0 e sem polo na janela (b<0).")
print(f"{'fisica':<12}{'e (rs>0)':>11}{'rs':>9}{'a':>9}{'b':>8}{'N95':>11}")
print("-"*62)
for n,g in G.items():
    out=fit_rac(g)
    if out is None: print(f"{n:<12} falhou"); continue
    e,(rs,a,b)=out
    N=2*((3+1.6449)/e**2)**2 if e>1e-9 else np.inf
    print(f"{n:<12}{e:>11.4f}{rs:>9.4f}{a:>9.3f}{b:>8.3f}{N:>11.0f}")

print("\n=== comparacao: Laurent 3p com rs>0 (referencia do #09) ===")
def f_lau(x,rs,a3): return np.sqrt(np.clip(1-rs/x+a3/x**3,0,None))
print(f"{'fisica':<12}{'e Laurent':>11}{'N95':>11}{'razao e':>9}")
print("-"*45)
for n,g in G.items():
    y=g(r); p,_=curve_fit(f_lau,r,y,p0=[3.,0.1],maxfev=400000)
    el=np.sqrt(np.mean((y-f_lau(r,*p))**2))/SIGMA
    out=fit_rac(g); er=out[0]
    Nl=2*((3+1.6449)/el**2)**2
    print(f"{n:<12}{el:>11.4f}{Nl:>11.0f}{el/er:>9.2f}")
