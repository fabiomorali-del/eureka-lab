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
def fam(r, rs, a3, a5=0.0):
    return np.sqrt(np.clip(1-rs/r+a3/r**3+a5/r**5,0,None))

def residuo(g, janela, ordem):
    r = np.geomspace(*janela, 300)
    y = g(r)
    p0 = [3.0,1.0] if ordem==2 else [3.0,1.0,0.0]
    f = (lambda r,rs,a3: fam(r,rs,a3)) if ordem==2 else fam
    try:
        p,_ = curve_fit(f, r, y, p0=p0, maxfev=200000)
        res = y - f(r,*p)
        return float(np.sqrt(np.mean(res**2))/SIGMA)   # rms em sigmas
    except Exception as e:
        return float('nan')

JANELAS = {"larga [3.1,60]":(3.1,60.0), "estreita [3.05,6]":(3.05,6.0), "estreita [3.05,4]":(3.05,4.0), "media [3.1,12]":(3.1,12.0)}
print(f"{'fisica':<13}{'ordem':>6}", "".join(f"{k:>19}" for k in JANELAS))
print("-"*95)
for nome,g in PH.items():
    for ordem in (2,3):
        linha="".join(f"{residuo(g,j,ordem):>19.2f}" for j in JANELAS.values())
        print(f"{nome:<13}{ordem:>6}", linha)

print("\n=== correlacao rs-alpha (parametros) por janela, familia 2p ===")
for nome,g in PH.items():
    out=[]
    for jn,j in JANELAS.items():
        r=np.geomspace(*j,300); y=g(r)
        try:
            p,C=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=200000)
            corr=C[0,1]/np.sqrt(C[0,0]*C[1,1])
            sig_a=np.sqrt(C[1,1])
            out.append(f"{corr:+.4f} s_a={sig_a:.4f}")
        except Exception: out.append("falhou")
    print(f"{nome:<13}", " | ".join(out))
