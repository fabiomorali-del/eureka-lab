import numpy as np
from scipy.optimize import curve_fit
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def fam(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))
def sv(r,l=1.0):  return np.sqrt(np.clip(1-RS/np.sqrt(r**2+l**2),0,None))

for N in (300,1000,6000):
    r=np.geomspace(3.1,60.0,N); falhas=0; chis=[]
    rg=np.random.default_rng(99)
    for _ in range(100):
        y=sv(r)+rg.normal(0,SIGMA,N)
        try:
            p,_=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=200000)
            chis.append(float(np.sum(((y-fam(r,*p))/SIGMA)**2))/(N-2))
        except Exception:
            falhas+=1
    chis=np.array(chis)
    print(f"N={N:<5} falhas={falhas:>3}/100  chi2_red min={chis.min():.4f} med={np.median(chis):.4f} max={chis.max():.4f}" if len(chis) else f"N={N} TODAS falharam")
