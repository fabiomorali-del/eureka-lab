import numpy as np
from scipy.optimize import curve_fit
np.seterr(all='ignore')
RS,SIGMA=3.0,0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))
V={"Hayward":(lambda r: sqv(1-RS*r**2/(r**3+1)),4),
   "Bardeen":(lambda r: sqv(1-RS*r**2/(r**2+1)**1.5),5),
   "SimpVisser":(lambda r: sqv(1-RS/np.sqrt(r**2+1)),5),
   "GaussBonnet":(lambda r: sqv(1-RS/r+2.0/r**4),4)}
def mk(m):
    def f(r,rs,a3,cm): return np.sqrt(np.clip(1-rs/r+a3/r**3+cm/r**m,0,None))
    return f
def base(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))

print("Margem de identificacao: dBIC(m_true) - max dBIC(m!=true). >10 = decisivo.")
print(f"{'fisica':<12}{'N':>7}{'acerta':>8}{'margem med':>13}{'margem min':>12}{'veredito':>12}")
print("-"*66)
for nome,(g,mt) in V.items():
    for N in (5000,20000,80000):
        margens=[];acertos=0
        for s in range(6):
            r=np.geomspace(3.05,60.0,N); rng=np.random.default_rng(200+s)
            y=g(r)+rng.normal(0,SIGMA,N)
            p0,_=curve_fit(base,r,y,p0=[3.0,1.0],sigma=np.full(N,SIGMA),maxfev=400000)
            bic0=float(np.sum(((y-base(r,*p0))/SIGMA)**2))+2*np.log(N)
            d={}
            for m in range(2,9):
                if m==3: continue
                try:
                    p,_=curve_fit(mk(m),r,y,p0=[3.0,1.0,0.0],sigma=np.full(N,SIGMA),maxfev=400000)
                    chi=float(np.sum(((y-mk(m)(r,*p))/SIGMA)**2))
                    d[m]=bic0-(chi+3*np.log(N))
                except Exception: pass
            if mt not in d or len(d)<3: continue
            best=max(d,key=d.get)
            margens.append(d[mt]-max(v for k,v in d.items() if k!=mt))
            if best==mt: acertos+=1
        if margens:
            m_=np.array(margens)
            ver="DECISIVO" if np.median(m_)>10 else ("AMBIGUO" if np.median(m_)>0 else "FALHA")
            print(f"{nome:<12}{N:>7}{acertos}/{len(m_):>5}{np.median(m_):>13.1f}{m_.min():>12.1f}{ver:>12}")
    print()
