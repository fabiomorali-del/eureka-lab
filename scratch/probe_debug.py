import numpy as np
from scipy.optimize import curve_fit
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))
V={"Hayward":lambda r: sqv(1-RS*r**2/(r**3+1)),
   "Bardeen":lambda r: sqv(1-RS*r**2/(r**2+1)**1.5),
   "SimpVisser":lambda r: sqv(1-RS/np.sqrt(r**2+1)),
   "Schwarz":lambda r: sqv(1-RS/r)}
def fam(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))
N=600; r=np.geomspace(3.05,60.0,N); rg=np.random.default_rng(31)
a0=[]
for _ in range(150):
    y=V["Schwarz"](r)+rg.normal(0,SIGMA,N)
    p,_=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=400000)
    a0.append(p[1])
a0=np.array(a0)
print("null alpha: min",a0.min(),"max",a0.max(),"sd",a0.std(),"median",np.median(a0))
print("outliers >10:",np.sum(np.abs(a0)>10))
sa=a0.std()
for nome in ("Hayward","SimpVisser"):
    vals=[]
    for _ in range(30):
        y=V[nome](r)+rg.normal(0,SIGMA,N)
        p,_=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=400000)
        vals.append(p[1])
    vals=np.array(vals)
    print(f"{nome}: alpha med={np.median(vals):.4f} |alpha|/sa med={np.median(np.abs(vals))/sa:.2f} frac>3={np.mean(np.abs(vals)/sa>3)*100:.0f}%")
