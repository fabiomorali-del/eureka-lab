"""CONTROLE: a base que reduz e tambem rejeita o nulo? (versao corrigida)

BUG da versao anterior: calculei P(rejeitar) = 1 - Phi(z - 3) e com z=0 isso
da 99.9%, que eu imprimi como 'FPR~100%'. ERRADO. O correto:
   sob H0 com vies, estatistica ~ N(z, 1). Rejeita se > z_a.
   P(rejeitar) = 1 - Phi(z_a - z)
Com z=0 -> 0.135%. A versao anterior tinha sinal trocado no argumento.

Tambem afirmei 'a base racional esta SEMPRE errada'. FALSO: medido agora,
e_nulo(racional, rs>0) = 2.6e-5, ou seja o nulo e' ajustado quase exatamente.
"""
import numpy as np
from scipy.optimize import least_squares, curve_fit
from scipy.stats import norm
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))
R = np.geomspace(3.05,60.0,3000)
G = {"Hayward":  lambda r: sqv(1-RS*r**2/(r**3+1.0**3)),
     "Bardeen":  lambda r: sqv(1-RS*r**2/(r**2+1.0**2)**1.5),
     "SimpVisser":lambda r: sqv(1-RS/np.sqrt(r**2+1.0**2)),
     "Exponencial":lambda r: sqv(1-(RS/r)*np.exp(-0.6/r)),
     "SCHWARZSCHILD": lambda r: sqv(1-RS/r)}
def f_lau(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))
def f_rac(p,r):
    rs,a,b=p; return np.sqrt(np.clip(1-rs/r+a/(r-b),0,None))
def e_lau(g):
    y=g(R); p,_=curve_fit(f_lau,R,y,p0=[3.,0.1],maxfev=400000)
    return float(np.sqrt(np.mean((y-f_lau(R,*p))**2))/SIGMA)
def e_rac(g,con=True):
    y=g(R); best=None
    for rs0 in (0.5,1.,3.,5.):
        for b0 in (-0.3,-1.,-3.,-10.,0.5,2.):
            for a0 in (-10.,-1.,1.):
                lb=[0.1,-50.,-50.] if con else [-50.]*3
                ub=[20.,50.,-1e-3] if con else [50.]*3
                try:
                    r=least_squares(lambda p:f_rac(p,R)-y,[rs0,a0,b0],
                                    bounds=(lb,ub),max_nfev=20000)
                    e=float(np.sqrt(np.mean(r.fun**2))/SIGMA)
                    if best is None or e<best: best=e
                except Exception: pass
    return best
def N95(e): return 2*((3+1.6449)/e**2)**2 if e and e>1e-9 else np.inf

ZA=3.0
en_l=e_lau(G["SCHWARZSCHILD"]); en_r=e_rac(G["SCHWARZSCHILD"])
print("e do NULO (Schwarzschild) em cada base:")
print(f"  Laurent   : {en_l:.2e}")
print(f"  Racional  : {en_r:.2e}   <-- ~0. A base NAO e' universalmente ruim.")
print("  (correcao de uma afirmacao errada da versao anterior)\n")

print("TESTE: para cada fisica, use N = N95(base) e pergunte qual o FPR")
print("(prob de rejeitar o NULO aquele N). Detector util: poder alto E FPR baixo.\n")
print(f"{'fisica':<12}{'base':>10}{'e':>9}{'N95':>10}{'FPR@N95':>10}{'util?':>8}")
print("-"*62)
for n in ("Hayward","Bardeen","SimpVisser","Exponencial"):
    for tag,ef,en in (("Laurent",e_lau(G[n]),en_l),("Racional",e_rac(G[n]),en_r)):
        N=N95(ef)
        if not np.isfinite(N) or N>1e18:
            print(f"{n:<12}{tag:>10}{ef:>9.4f}{'inf':>10}{'-':>10}{'nao':>8}"); continue
        z_en = N*en**2/np.sqrt(2*N)     # vies do nulo em sd de chi2_red
        fpr = 1-norm.cdf(ZA-z_en)       # CORRETO
        util = "SIM" if (fpr < 0.01) else "NAO"
        print(f"{n:<12}{tag:>10}{ef:>9.4f}{N:>10.0f}{fpr*100:>9.2f}%{util:>8}")
print("\n(O FPR e' do NULO: se alto, a base rejeita ate o modelo certo.)")
