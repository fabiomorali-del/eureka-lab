import numpy as np
from scipy.optimize import least_squares
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))
R = np.geomspace(3.05,60.0,3000)
G = {"Hayward":  lambda r: sqv(1-RS*r**2/(r**3+1.0**3)),
     "Bardeen":  lambda r: sqv(1-RS*r**2/(r**2+1.0**2)**1.5),
     "SimpVisser":lambda r: sqv(1-RS/np.sqrt(r**2+1.0**2))}
def f_rac(p,r):
    rs,a,b=p; return np.sqrt(np.clip(1-rs/r+a/(r-b),0,None))
print("Os parametros do ajuste racional sao fisicos?")
print(f"{'fisica':<12}{'rs':>9}{'a':>10}{'b':>9}{'e':>9}{'rs no limite?':>15}")
print("-"*66)
for n,g in G.items():
    y=g(R); best=None
    for rs0 in (0.5,1.,2.,3.,4.,5.):
        for b0 in (-0.3,-1.,-3.,-10.,-30.):
            for a0 in (-20.,-10.,-1.,1.,10.):
                try:
                    r=least_squares(lambda p:f_rac(p,R)-y,[rs0,a0,b0],
                        bounds=([0.1,-50.,-50.],[20.,50.,-1e-3]),max_nfev=40000)
                    e=float(np.sqrt(np.mean(r.fun**2))/SIGMA)
                    if best is None or e<best[0]: best=(e,r.x)
                except Exception: pass
    e,(rs,a,b)=best
    lim = "SIM (rs=0.1)" if abs(rs-0.1)<1e-3 else "nao"
    print(f"{n:<12}{rs:>9.4f}{a:>10.4f}{b:>9.4f}{e:>9.4f}{lim:>15}")
print("\nSe rs bate no limite inferior, o ajuste e' degenerado: a 'massa' nao")
print("esta sendo determinada, so usada como alavanca. Reportar rs e' obrigatorio")
print("exatamente para detectar isso -- foi o que fiz no #12 e por isso vi o rs<0.")
