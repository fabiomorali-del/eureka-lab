"""A base racional que a L13 tratou como FALHA pode ser CAPACIDADE?

Pergunta: para a mesma geometria, a base racional da e menor que a de Laurent?
Se sim, o teto de custo era imposto pela escolha polinomial.
"""
import numpy as np
from scipy.optimize import curve_fit
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))
G = {"Hayward":  lambda r: sqv(1-RS*r**2/(r**3+1.0**3)),
     "Bardeen":  lambda r: sqv(1-RS*r**2/(r**2+1.0**2)**1.5),
     "SimpVisser":lambda r: sqv(1-RS/np.sqrt(r**2+1.0**2)),
     "Exponencial":lambda r: sqv(1-(RS/r)*np.exp(-0.6/r))}
r = np.geomspace(3.05,60.0,20000)

# --- bases ---
def f_laurent(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))
def f_racional(r,rs,a,b):
    # a/(r-b) + c : forma da L13, com c livre
    return np.sqrt(np.clip(1-rs/r + a/(r-b),0,None))
def f_racional2(r,rs,a,b,c):
    return np.sqrt(np.clip(1-rs/r + a/(r-b) + c,0,None))

def e_de(g,f,p0,npar):
    y=g(r)
    try:
        p,_=curve_fit(f,r,y,p0=p0,maxfev=400000)
    except Exception: return np.nan,None
    return float(np.sqrt(np.mean((y-f(r,*p))**2))/SIGMA), p

print("e = rms(residuo)/sigma, SEM ruido, N=20000. Bases com o MESMO numero")
print("de parametros (3) para comparacao justa.\n")
print(f"{'fisica':<12}{'Laurent 3p':>12}{'Racional 3p':>13}{'razao':>8}{'veredito':>14}")
print("-"*62)
for n,g in G.items():
    e1,p1=e_de(g,f_laurent,[3.0,0.1],3)
    # racional 3p: rs, a, b  (c fixo em 0)
    e2,p2=e_de(g,f_racional,[3.0,-1.0,-1.0],3)
    razao=e1/e2 if (np.isfinite(e1) and np.isfinite(e2) and e2>0) else np.nan
    v = "RACIONAL ganha" if e2<e1 else "Laurent ganha"
    print(f"{n:<12}{e1:>12.4f}{e2:>13.4f}{razao:>8.2f}{v:>14}")

print("\n=== e a forma da L13 exata: a/(r-b) + c, com 4 parametros ===")
print(f"{'fisica':<12}{'Laurent 2p':>12}{'Rat a/(r-b)+c':>15}{'razao':>8}")
print("-"*50)
for n,g in G.items():
    e1,_=e_de(g,f_laurent,[3.0,0.1],2)
    e3,p3=e_de(g,f_racional2,[3.0,-1.0,-1.0,0.9],4)
    print(f"{n:<12}{e1:>12.4f}{e3:>15.4f}{(e1/e3 if np.isfinite(e3) and e3>0 else np.nan):>8.2f}")
