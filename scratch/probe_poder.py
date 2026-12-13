import numpy as np
from scipy.optimize import curve_fit
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sq(f): return lambda r: np.sqrt(np.clip(f(r),0,None))
PH = {
 "Hayward":    sq(lambda r: 1-RS*r**2/(r**3+1.0**3)),
 "Bardeen":    sq(lambda r: 1-RS*r**2/(r**2+1.0**2)**1.5),
 "SimpVisser": sq(lambda r: 1-RS/np.sqrt(r**2+1.0**2)),
 "Exponencial":sq(lambda r: 1-(RS/r)*np.exp(-0.6/r)),
 "Schwarz":    sq(lambda r: 1-RS/r),
}
def fam(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))

def chi2red(r,y):
    try:
        p,_=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=200000)
        return float(np.sum(((y-fam(r,*p))/SIGMA)**2))/(len(r)-2)
    except Exception: return np.nan

# 1) validacao: previsao de lambda vs lambda medido sem ruido
print("=== previsao analitica de lambda (nao-centralidade) ===")
LAM={}
for nome,g in PH.items():
    for N in (300,):
        r=np.geomspace(3.1,60.0,N); y0=g(r)
        p,_=curve_fit(fam,r,y0,p0=[3.0,1.0],maxfev=200000)
        rms=np.sqrt(np.mean((y0-fam(r,*p))**2))
        LAM[nome]=rms
        print(f"  {nome:<12} N={N} rms_sistematico={rms/SIGMA:.4f}s -> lambda={N*(rms/SIGMA)**2:.2f} -> N(5sig)={25/(rms/SIGMA)**2:.0f}")

# 2) curva de poder MEDIDA, limiar calibrado no null
print("\n=== poder MEDIDO no limiar calibrado (99.9% do null), 200 seeds ===")
for N in (300, 1000, 6000):
    r=np.geomspace(3.1,60.0,N); dof=N-2
    rng=np.random.default_rng(7); nulls=[]
    for _ in range(200):
        nulls.append(chi2red(r, PH["Schwarz"](r)+rng.normal(0,SIGMA,N)))
    nulls=np.array(nulls); C=np.nanpercentile(nulls,99.9)
    linha=f"  N={N:<5} C*={C:.4f} |"
    for nome,g in PH.items():
        if nome=="Schwarz": continue
        rg=np.random.default_rng(99); rej=0
        for _ in range(100):
            if chi2red(r, g(r)+rg.normal(0,SIGMA,N)) > C: rej+=1
        lam_pred = N*LAM[nome]**2/SIGMA**2
        linha += f" {nome[:5]}={rej}% (pred {1-0.999 if lam_pred<25 else '>50'})"
    print(linha)
