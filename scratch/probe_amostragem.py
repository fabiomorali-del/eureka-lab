import numpy as np
from scipy.optimize import curve_fit
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sq(f): return lambda r: np.sqrt(np.clip(f(r),0,None))
def fam(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))
PH = {
 "Hayward":    sq(lambda r: 1-RS*r**2/(r**3+1.0**3)),
 "Bardeen":    sq(lambda r: 1-RS*r**2/(r**2+1.0**2)**1.5),
 "SimpVisser": sq(lambda r: 1-RS/np.sqrt(r**2+1.0**2)),
}

def e_pesos(g, r, w):
    y=g(r)
    try:
        p,_=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=SIGMA/np.sqrt(w),maxfev=400000)
    except Exception: return float('nan')
    res=y-fam(r,*p)
    return float(np.sqrt(np.sum(w*res**2)/np.sum(w))/SIGMA)

N=2000
r_unif=np.geomspace(3.1,60.0,N)

print("=== e com amostragem log-uniforme vs densidade concentrada (w ~ r^-p) ===")
print(f"{'fisica':<12}{'unif':>10}{'otima':>12}{'p':>7}{'ganho e':>10}{'ganho N ~ e^-4':>18}")
print("-"*72)
for nome,g in PH.items():
    core=e_pesos(g,r_unif,np.ones(N))
    best=(core,0.0)
    for p in np.arange(0,4.01,0.25):
        w=r_unif**(-p)*r_unif.size/np.sum(r_unif**(-p))
        e=e_pesos(g,r_unif,w)
        if np.isfinite(e) and e<best[0]: best=(e,p)
    gan=core/best[0]
    print(f"{nome:<12}{core:>10.4f}{best[0]:>12.4f}{best[1]:>7.2f}{gan:>10.2f}x{gan**4:>17.1f}x")

print("\n=== o custo: variancia dos parametros sobe com a concentracao? ===")
print(f"{'fisica':<12}{'p':>5}{'e':>9}{'sigma_alpha':>14}")
print("-"*42)
for nome,g in PH.items():
    for p in (0.0,1.0,2.0,3.0):
        w=r_unif**(-p)*r_unif.size/np.sum(r_unif**(-p))
        y=g(r_unif)
        try:
            pp,C=curve_fit(fam,r_unif,y,p0=[3.0,1.0],sigma=SIGMA/np.sqrt(w),maxfev=400000)
            sa=float(np.sqrt(C[1,1])); e=e_pesos(g,r_unif,w)
            print(f"{nome:<12}{p:>5.1f}{e:>9.4f}{sa:>14.6f}")
        except Exception as ex: print(f"{nome:<12}{p:>5.1f} falhou")
