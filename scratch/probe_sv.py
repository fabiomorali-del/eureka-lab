import numpy as np
from scipy.optimize import curve_fit
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def fam(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))
def sv(r,l=1.0):  return np.sqrt(np.clip(1-RS/np.sqrt(r**2+l**2),0,None))
def hay(r,l=1.0): return np.sqrt(np.clip(1-RS*r**2/(r**3+l**3),0,None))
def sch(r):       return np.sqrt(np.clip(1-RS/r,0,None))

for nome,g in (("SV",sv),("Hayward",hay)):
    print(f"--- {nome} ---")
    for N in (300,1000,6000,30000):
        r=np.geomspace(3.1,60.0,N); y0=g(r)
        p,_=curve_fit(fam,r,y0,p0=[3.0,1.0],maxfev=400000)
        res=y0-fam(r,*p); rms=np.sqrt(np.mean(res**2))
        print(f"  N={N:<6} rms={rms/SIGMA:>7.3f}s lambda={N*(rms/SIGMA)**2:>9.2f} rs={p[0]:.5f} a3={p[1]:.5f}")
    # correlacao espacial do residuo: e sistematico ou anti-correlacionado?
    r=np.geomspace(3.1,60.0,3000); y0=g(r)
    p,_=curve_fit(fam,r,y0,p0=[3.0,1.0],maxfev=400000)
    res=(y0-fam(r,*p))/SIGMA
    print(f"  residuo por faixa (3000 pts): ", end="")
    for lo,hi in ((3.1,4),(4,6),(6,10),(10,20),(20,60)):
        m=(r>=lo)&(r<hi)
        print(f"[{lo}-{hi}]={np.mean(res[m]):+.3f}", end=" ")
    print()
