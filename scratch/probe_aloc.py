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
def lam(g, r):
    """residuo sistematico nao-ponderado -> lambda = sum (d/sigma)^2"""
    y=g(r)
    try:
        p,_=curve_fit(fam,r,y,p0=[3.0,1.0],maxfev=400000)
    except Exception: return np.nan
    d=(y-fam(r,*p))/SIGMA
    return float(np.sum(d**2))

N=400
r_uni=np.geomspace(3.1,60.0,N)
print("=== lambda com N fixo=400, alocacao UNIFORME(geom) vs OTIMA(d~|residuo|) ===")
print(f"{'fisica':<12}{'lam unif':>11}{'lam otima':>11}{'ganho':>9}{'N95 unif':>11}{'N95 otimo':>11}{'fator':>8}")
print("-"*75)
for nome,g in PH.items():
    l0=lam(g,r_uni)
    # passo 1: residuo na malha fina
    rf=np.geomspace(3.1,60.0,20000); y=g(rf)
    p,_=curve_fit(fam,rf,y,p0=[3.0,1.0],maxfev=400000)
    dens=np.abs(y-fam(rf,*p))
    dens=dens/dens.sum()
    rng=np.random.default_rng(3)
    idx=rng.choice(len(rf),size=N,p=dens,replace=False)
    r_opt=np.sort(rf[idx])
    l1=lam(g,r_opt)
    N95a=21.6/(l0/N)**2 if l0>0 else np.inf   # pois lam = N e^2 => e^2=lam/N
    N95b=21.6/(l1/N)**2 if l1>0 else np.inf
    print(f"{nome:<12}{l0:>11.2f}{l1:>11.2f}{l1/l0:>8.2f}x{N95a:>11.0f}{N95b:>11.0f}{N95a/N95b:>7.2f}x")

print("\n=== e quando o modelo TEM o termo certo (familia 3p: rs,a3,a5)? ===")
def fam3(r,rs,a3,a5): return np.sqrt(np.clip(1-rs/r+a3/r**3+a5/r**5,0,None))
print(f"{'fisica':<12}{'lam 2p':>10}{'lam 3p':>10}{'razao':>8}  (3p deve zerar Bardeen/SV)")
print("-"*52)
for nome,g in PH.items():
    l0=lam(g,r_uni)
    y=g(r_uni)
    p,_=curve_fit(fam3,r_uni,y,p0=[3.0,1.0,0.0],maxfev=400000)
    d=(y-fam3(r_uni,*p))/SIGMA
    print(f"{nome:<12}{l0:>10.2f}{np.sum(d**2):>10.2f}{np.sum(d**2)/l0:>8.4f}")
