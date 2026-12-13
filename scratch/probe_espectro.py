import numpy as np
from scipy.optimize import curve_fit
np.seterr(all='ignore')
RS,SIGMA=3.0,0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))
def fam(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))
V={"Hayward":(lambda r: sqv(1-RS*r**2/(r**3+1)),4),
   "Bardeen":(lambda r: sqv(1-RS*r**2/(r**2+1)**1.5),5),
   "SimpVisser":(lambda r: sqv(1-RS/np.sqrt(r**2+1)),5),
   "GaussBonnet":(lambda r: sqv(1-RS/r+2.0/r**4),4)}

def ajusta(g,N,seed):
    r=np.geomspace(3.05,60.0,N)
    rg=np.random.default_rng(seed)
    y=g(r)+rg.normal(0,SIGMA,N)
    p,_=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full(N,SIGMA),maxfev=400000)
    return r,(y-fam(r,*p))/SIGMA

def estima_m(res,r):
    # sistematico esperado ~ df/(2y)/sigma ; y~0.9 -> quase constante
    # ajusta |res| medio em bins como A*r^-m
    edges=np.geomspace(3.05,60,13); xs=[];ys=[]
    for i in range(len(edges)-1):
        m=(r>=edges[i])&(r<edges[i+1])
        if m.sum()<10: continue
        xs.append(np.median(r[m])); ys.append(np.abs(np.mean(res[m])))
    xs=np.array(xs);ys=np.array(ys)
    ok=ys>0
    if ok.sum()<4: return np.nan,np.nan
    sl,ic=np.polyfit(np.log(xs[ok]),np.log(ys[ok]),1)
    return -sl, np.exp(ic)

print(f"{'fisica':<12}{'m_true':>7}{'N':>8}{'m_est':>8}{'sd':>7}{'A':>9}")
print("-"*52)
for nome,(g,mt) in V.items():
    for N in (3000,20000,80000):
        ms=[]
        for s in range(8):
            r,res=ajusta(g,N,1000+s)
            m,A=estima_m(res,r)
            if np.isfinite(m): ms.append(m)
        ms=np.array(ms)
        print(f"{nome:<12}{mt:>7}{N:>8}{np.median(ms):>8.2f}{np.std(ms):>7.2f}{np.median([A]) if False else 0:>9.0f}" if False else
              f"{nome:<12}{mt:>7}{N:>8}{np.median(ms):>8.2f}{np.std(ms):>7.2f}")
