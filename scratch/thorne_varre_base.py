"""e em funcao da BASE escolhida. Se o ranking de dificuldade inverte,
o 'custo' e' da base, nao da geometria."""
import numpy as np
from scipy.optimize import curve_fit
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))
V = {"Hayward":  lambda r: sqv(1-RS*r**2/(r**3+1.0**3)),
     "Bardeen":  lambda r: sqv(1-RS*r**2/(r**2+1.0**2)**1.5),
     "SimpVisser":lambda r: sqv(1-RS/np.sqrt(r**2+1.0**2)),
     "Exponencial":lambda r: sqv(1-(RS/r)*np.exp(-0.6/r))}

def base(potencias):
    """f = sqrt(1 - rs/r + sum_k c_k / r^k), potencias fixas."""
    def f(r, *p):
        rs = p[0]; v = 1.0 - rs/r
        for i,k in enumerate(potencias):
            v = v + p[1+i]/r**k
        return np.sqrt(np.clip(v,0,None))
    return f

BASES = {
 "1/r^2      (RN, fisica)":       [2],
 "1/r^3      (a do #04)":         [3],
 "1/r^2,1/r^4":                   [2,4],
 "1/r^3,1/r^5":                   [3,5],
 "1/r^2,1/r^3":                   [2,3],
}
r = np.geomspace(3.05,60.0,20000)
print("e = rms(residuo)/sigma SEM RUIDO. Cinco bases, quatro geometrias.")
print("Se e depende da base, o 'custo de informacao' nao e' da geometria.\n")
hdr = f"{'fisica':<12}" + "".join(f"{k.split()[0]:>13}" for k in BASES)
print(hdr); print("-"*len(hdr))
TAB={}
for n,g in V.items():
    y=g(r); linha=f"{n:<12}"; row={}
    for bn,b in BASES.items():
        f=base(b); p0=[3.0]+[0.1]*len(b)
        try:
            p,_=curve_fit(f,r,y,p0=p0,maxfev=400000)
            e=float(np.sqrt(np.mean((y-f(r,*p))**2))/SIGMA)
        except Exception: e=np.nan
        row[bn]=e; linha+=f"{e:>13.4f}"
    TAB[n]=row; print(linha)

print("\n=== N95 = 2*((3+1.645)/e^2)^2 por base ===")
hdr=f"{'fisica':<12}"+"".join(f"{k.split()[0]:>13}" for k in BASES)
print(hdr); print("-"*len(hdr))
for n in V:
    linha=f"{n:<12}"
    for bn in BASES:
        e=TAB[n][bn]
        linha += f"{2*((3+1.6449)/e**2)**2:>13.0f}" if e>1e-9 else f"{'inf':>13}"
    print(linha)

print("\n=== O ranking muda? (ordem de dificuldade por base) ===")
for bn in BASES:
    ordem=sorted(V, key=lambda n: TAB[n][bn])
    print(f"  {bn:<28} facil->dificil: {' < '.join(ordem)}")
print("\n>>> Se as ordens diferem, 'qual geometria e dificil' nao e' propriedade")
print("    da geometria. E' da geometria x base.")
