import numpy as np
from scipy.optimize import curve_fit
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))
V={"Hayward":    (lambda r: sqv(1-RS*r**2/(r**3+1)),     4, +3.0),
   "Bardeen":    (lambda r: sqv(1-RS*r**2/(r**2+1)**1.5),5, -5.625),
   "SimpVisser": (lambda r: sqv(1-RS/np.sqrt(r**2+1)),   5, -1.125),
   "Exponencial":(lambda r: sqv(1-(RS/r)*np.exp(-0.6/r)),2, +3.0)}
def fam(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))

r=np.geomspace(3.05,60.0,20000); N=len(r)

def e_medido(g):
    y=g(r); p,_=curve_fit(fam,r,y,p0=[3.0,1.0],maxfev=400000)
    return float(np.sqrt(np.mean((y-fam(r,*p))**2))/SIGMA)

print("HIPOTESE: e = |c_m| * || P_perp( r^-m ) || / sigma, onde P_perp projeta fora")
print("do espaco tangente span{1/r, 1/r^3} (ponderado, pois residuo e' em y nao em f).\n")

# espaco tangente em y: dy/drs = -1/(2 y r), dy/da = 1/(2 y r^3)
print(f"{'fisica':<12}{'m':>3}{'c_m':>9}{'e_med':>9}{'e_anal':>9}{'razao':>8}")
print("-"*52)
for n,(g,m,c) in V.items():
    y=g(r)
    p,_=curve_fit(fam,r,y,p0=[3.0,1.0],maxfev=400000)
    J=np.column_stack([-1/(2*y*r), 1/(2*y*r**3)])
    # desvio esperado em y: dy/df * (c/r^m) ; y=sqrt(f) -> dy = (c/r^m)/(2y)
    d = (c/r**m)/(2*y) / SIGMA
    # remove a parte no espaco tangente (peso uniforme => lstsq simples)
    beta,*_=np.linalg.lstsq(J,d,rcond=None)
    dperp=d-J@beta
    e_an=float(np.sqrt(np.mean(dperp**2)))
    e_me=e_medido(g)
    print(f"{n:<12}{m:>3}{c:>9.3f}{e_me:>9.5f}{e_an:>9.5f}{e_me/e_an:>8.3f}")
print("\n>>> se razao ~1, e e' PREDITIVEL a priori: nao precisa simular para saber o custo.")
