import numpy as np
from scipy.optimize import curve_fit
np.seterr(all='ignore')
RS, SIGMA, N = 3.0, 0.0015, 300
def sq(f): return lambda r: np.sqrt(np.clip(f(r),0,None))
PH = {
 "Hayward":    sq(lambda r: 1-RS*r**2/(r**3+1.0**3)),
 "Bardeen":    sq(lambda r: 1-RS*r**2/(r**2+1.0**2)**1.5),
 "SimpVisser": sq(lambda r: 1-RS/np.sqrt(r**2+1.0**2)),
 "Exponencial":sq(lambda r: 1-(RS/r)*np.exp(-0.6/r)),
 "Schwarz":    sq(lambda r: 1-RS/r),
}
def fam(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))
r = np.geomspace(3.1,60.0,N)
dof = N-2

def chi2fit(y):
    try:
        p,_=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=200000)
        return float(np.sum(((y-fam(r,*p))/SIGMA)**2)), p
    except Exception: return float('nan'), None

# --- calibracao do NULL verdadeiro (Schwarzschild), 2000 pseudodados ---
rng=np.random.default_rng(12345)
nulls=[]
for _ in range(2000):
    y=PH["Schwarz"](r)+rng.normal(0,SIGMA,N)
    c,_=chi2fit(y)
    if np.isfinite(c): nulls.append(c/dof)
nulls=np.array(nulls)
print(f"NULL Schwarzschild (2000 sims): chi2_red media={nulls.mean():.4f} sd={nulls.std():.4f}")
for q in (50,95,99,99.9):
    print(f"  quantil {q:>5}% = {np.percentile(nulls,q):.4f}")
CORTE_CAL = np.percentile(nulls,99.9)

print(f"\n{'fisica':<12}{'chi2_red med':>13}{'lambda=N(rms/s)^2':>20}{'p_empirico':>13}{'aceita@1.5':>12}{'aceita@cal':>12}")
print("-"*85)
for nome,g in PH.items():
    cs=[]
    for s in range(10):
        rg=np.random.default_rng(1000+s)
        y=g(r)+rg.normal(0,SIGMA,N)
        c,_=chi2fit(y); cs.append(c/dof if np.isfinite(c) else np.nan)
    cs=np.array(cs); m=np.nanmean(cs)
    # residuo sistematico sem ruido = lambda
    y0=g(r); p,_=curve_fit(fam,r,y0,p0=[3.0,1.0],maxfev=200000)
    rms=np.sqrt(np.mean((y0-fam(r,*p))**2))/SIGMA; lam=N*rms**2
    pemp=float(np.mean(nulls>=m))
    print(f"{nome:<12}{m:>13.4f}{lam:>20.2f}{pemp:>13.4f}{('ACEITA' if m<1.5 else 'rejeita'):>12}{('ACEITA' if m<CORTE_CAL else 'REJEITA'):>12}")
print(f"\ncorte calibrado (99.9% do null) = {CORTE_CAL:.4f}   (o #04 usou 1.5 cego)")

print("\n=== N necessario para Simpson-Visser (o mais fraco), lambda escala linear em N ===")
for nome in ("SimpVisser","Hayward","Bardeen","Exponencial"):
    g=PH[nome]; y0=g(r); p,_=curve_fit(fam,r,y0,p0=[3.0,1.0],maxfev=200000)
    rms=np.sqrt(np.mean((y0-fam(r,*p))**2))/SIGMA
    # lambda necessario p/ 5 sigma: lambda = 25 ; N = 25/rms^2
    print(f"  {nome:<12} rms={rms:.4f}s -> N(5sig)={25/rms**2:.0f}  N(3sig)={9/rms**2:.0f}")
