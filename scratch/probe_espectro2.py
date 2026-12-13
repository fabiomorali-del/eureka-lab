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

print("OBJETIVO: identificar QUAL ordem m falta (nao so que falta algo).")
print("Criterio: ajuste base 2p (rs,a3); adicione UM termo c_m/r^m; ganhe BIC.")
print("m verdadeiro deve vencer. Se varios vencerem -> degenerescencia de ordem.\n")
for nome,(g,mt) in V.items():
    for N in (20000,):
        r=np.geomspace(3.05,60.0,N)
        rng=np.random.default_rng(7)
        y=g(r)+rng.normal(0,SIGMA,N)
        # base
        p0,_=curve_fit(lambda r,rs,a3: np.sqrt(np.clip(1-rs/r+a3/r**3,0,None)),
                       r,y,p0=[3.0,1.0],sigma=np.full(N,SIGMA),maxfev=400000)
        chi0=float(np.sum(((y-np.sqrt(np.clip(1-p0[0]/r+p0[1]/r**3,0,None)))/SIGMA)**2))
        bic0=chi0+2*np.log(N)
        print(f"{nome:<12} m_true={mt}  BIC_base={bic0:.1f}")
        res=[]
        for m in range(2,9):
            if m==3: continue
            try:
                p,_=curve_fit(mk(m),r,y,p0=[3.0,1.0,0.0],sigma=np.full(N,SIGMA),maxfev=400000)
                chi=float(np.sum(((y-mk(m)(r,*p))/SIGMA)**2))
                bic=chi+3*np.log(N)
                res.append((m,bic-c0 if False else bic0-bic,p[2]))
            except Exception: pass
        res.sort(key=lambda t:-t[1])
        for m,db,c in res[:3]:
            mark="  <== VERDADEIRO" if m==mt else ""
            print(f"   m={m}: dBIC={db:>14.1f}  c={c:>+12.4f}{mark}")
        print()
