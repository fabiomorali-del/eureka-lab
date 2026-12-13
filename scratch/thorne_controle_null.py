"""CONTROLE DECISIVO: a base que 'melhora' a deteccao tambem rejeita o nulo?

Se e_schwarz tambem sobe, a base nao discrimina: ela rejeita TUDO.
"""
import numpy as np
from scipy.optimize import least_squares, curve_fit
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))
R = np.geomspace(3.05,60.0,3000)
G = {"Hayward":  lambda r: sqv(1-RS*r**2/(r**3+1.0**3)),
     "Bardeen":  lambda r: sqv(1-RS*r**2/(r**2+1.0**2)**1.5),
     "SimpVisser":lambda r: sqv(1-RS/np.sqrt(r**2+1.0**2)),
     "Exponencial":lambda r: sqv(1-(RS/r)*np.exp(-0.6/r)),
     "SCHWARZSCHILD (nulo)": lambda r: sqv(1-RS/r)}

def f_lau(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))
def f_rac(p,r):
    rs,a,b=p; return np.sqrt(np.clip(1-rs/r+a/(r-b),0,None))

def e_lau(g):
    y=g(R); p,_=curve_fit(f_lau,R,y,p0=[3.,0.1],maxfev=400000)
    return np.sqrt(np.mean((y-f_lau(R,*p))**2))/SIGMA

def e_rac(g,constrained=True):
    y=g(R); best=None
    for rs0 in (0.5,1.,3.,5.):
        for b0 in (-0.3,-1.,-3.,-10.,0.5,2.):
            for a0 in (-10.,-1.,1.):
                lb=[0.1,-50.,-50.] if constrained else [-50.]*3
                ub=[20.,50.,-1e-3] if constrained else [50.]*3
                try:
                    res=least_squares(lambda p:f_rac(p,R)-y,[rs0,a0,b0],
                        bounds=(lb,ub),max_nfev=20000)
                    e=np.sqrt(np.mean(res.fun**2))/SIGMA
                    if best is None or e<best: best=e
                except Exception: pass
    return best

def N95(e): return 2*((3+1.6449)/e**2)**2 if e and e>1e-9 else np.inf

print("e por base. O NULO (Schwarzschild) e' o teste: se ele TAMBEM sobe,")
print("a base nao discrimina -- rejeita tudo, inclusive o modelo certo.\n")
print(f"{'fisica':<22}{'e Laurent':>11}{'e Rac(rs>0)':>13}{'razao':>8}{'N95 Lau':>11}{'N95 Rac':>11}")
print("-"*78)
for n,g in G.items():
    el=e_lau(g); er=e_rac(g,True)
    print(f"{n:<22}{el:>11.4f}{er:>13.4f}{el/er:>8.3f}{N95(el):>11.0f}{N95(er):>11.0f}")

print("\n=== O TESTE QUE DECIDE: poder versus falso positivo ===")
el_null=e_lau(G["SCHWARZSCHILD (nulo)"]); er_null=e_rac(G["SCHWARZSCHILD (nulo)"],True)
print(f"  Nulo Schwarzschild: e_Lau={el_null:.2e}  e_Rac={er_null:.4f}")
print()
print("  Com a base racional (rs>0), o nulo NAO e' mais zero: ele tem e=%.4f." % er_null)
print("  Isso significa que a base racional esta SEMPRE 'errada' -- inclusive")
print("  no caso correto. Entao 'e' alto nao e' evidencia contra a geometria:")
print("  e' evidencia de que a base e' ruim.")

print("\n  N95 comparavel: um detector util precisa N95(fisica) mas NAO detectar")
print("  o nulo em N95(fisica).")
for n in ("Hayward","Bardeen","SimpVisser","Exponencial"):
    e_f=e_rac(G[n],True); N=N95(e_f)
    if not np.isfinite(N) or N>1e15: print(f"    {n}: N95 infinito, nada a checar"); continue
    # o nulo teria e=er_null -> detectado?
    lam_null=N*er_null**2
    z=lam_null/np.sqrt(2*N)
    from scipy.stats import norm
    pfp=1-norm.cdf(z-3.0)   # prob de rejeitar o nulo (falso positivo)
    print(f"    {n:<12} N95={N:>8.0f}  e_nulo={er_null:.4f}  lambda_nulo={lam_null:>10.1f}  "
          f"rejeita nulo a {z:.1f} sigma -> FPR~{pfp*100:.0f}%")
