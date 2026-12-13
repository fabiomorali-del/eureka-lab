"""TESTE HONESTO: base racional SEM rs livre.

Se rs satura no limite, ele nao esta sendo medido. Entao fixe rs (dado do
problema) e compare as bases COM O MESMO numero de parametros livres.
"""
import numpy as np
from scipy.optimize import least_squares, curve_fit
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))
R = np.geomspace(3.05,60.0,3000)
G = {"Hayward":  lambda r: sqv(1-RS*r**2/(r**3+1.0**3)),
     "Bardeen":  lambda r: sqv(1-RS*r**2/(r**2+1.0**2)**1.5),
     "SimpVisser":lambda r: sqv(1-RS/np.sqrt(r**2+1.0**2)),
     "Exponencial":lambda r: sqv(1-(RS/r)*np.exp(-0.6/r)),
     "Schwarz":   lambda r: sqv(1-RS/r)}

# Laurent: rs FIXO (dado) + a3 + a4  (2 livres) -- justo contra racional 2 livres
def f_lau2(r,a3,a4): return np.sqrt(np.clip(1-RS/r+a3/r**3+a4/r**4,0,None))
def f_lau1(r,a3):    return np.sqrt(np.clip(1-RS/r+a3/r**3,0,None))
# Racional: rs FIXO
def f_rac2(p,r):
    a,b=p; return np.sqrt(np.clip(1-RS/r+a/(r-b),0,None))
def f_rac1(p,r):
    a=p[0]; b=-1.0
    return np.sqrt(np.clip(1-RS/r+a/(r-b),0,None))

def e_lau(g,np_=1):
    y=g(R)
    if np_==1:
        p,_=curve_fit(f_lau1,R,y,p0=[0.1],maxfev=400000); return float(np.sqrt(np.mean((y-f_lau1(R,*p))**2))/SIGMA),1
    p,_=curve_fit(f_lau2,R,y,p0=[0.1,0.0],maxfev=400000); return float(np.sqrt(np.mean((y-f_lau2(R,*p))**2))/SIGMA),2
def e_rac(g,np_=2):
    y=g(R); best=None
    for a0 in (-20.,-10.,-3.,-1.,1.,10.):
        for b0 in (-0.1,-0.3,-1.,-3.,-10.,-30.):
            try:
                r=least_squares(lambda p:f_rac2(p,R)-y,[a0,b0],
                    bounds=([-100.,-100.],[-1e-6,-1e-4]),max_nfev=40000)
                e=float(np.sqrt(np.mean(r.fun**2))/SIGMA)
                if best is None or e<best[0]: best=(e,r.x)
            except Exception: pass
    return (best if best else (np.nan,None))
def N95(e): return 2*((3+1.6449)/e**2)**2 if e and e>1e-9 else np.inf

print("rs FIXO = %.1f (dado do problema, nao ajustado). Comparacao justa." % RS)
print("Laurent 2 livres (a3,a4)  vs  Racional 2 livres (a,b)\n")
print(f"{'fisica':<12}{'e Lau2':>9}{'N95 Lau':>10}{'e Rac2':>9}{'N95 Rac':>10}{'ganho':>9}{'rs usado?':>11}")
print("-"*72)
for n,g in G.items():
    el,_=e_lau(g,2)
    er,pr=e_rac(g,2)
    Nl,Nr=N95(el),N95(er)
    ganho=(Nl/Nr) if (np.isfinite(Nl) and np.isfinite(Nr) and Nr>0) else np.nan
    print(f"{n:<12}{el:>9.4f}{Nl:>10.0f}{er:>9.4f}{Nr:>10.0f}"
          f"{(f'{ganho:.2f}x' if np.isfinite(ganho) else '-'):>9}{'FIXO':>11}")
print("\n>>> Se o ganho sobrevive com rs FIXO, ele e' real e nao alavancado por")
print("    massa degenerada. Se desaparece, o 'ganho' era o rs virando parametro.")
