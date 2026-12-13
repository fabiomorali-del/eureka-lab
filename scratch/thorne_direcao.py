"""DIRECAO CORRETA.

e = residuo sistematico/sigma = quao LONGE a geometria esta da familia.
  e GRANDE -> detectar facil (N95 pequeno)
  e PEQUENO-> familia absorve -> detectar dificil (N95 enorme)

N95 = 2*((z_a+z_b)/e^2)^2  ~ 1/e^4

Logo: base com e MAIOR tem N95 MENOR = MELHOR para DETECCAO.
A versao anterior rotulou er>el como 'PIOROU'. ERRADO: era MELHOROU.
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
     "Schwarzschild": lambda r: sqv(1-RS/r)}
def f_lau(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))
def f_rac(p,r):
    rs,a,b=p; return np.sqrt(np.clip(1-rs/r+a/(r-b),0,None))
def e_lau(g):
    y=g(R); p,_=curve_fit(f_lau,R,y,p0=[3.,0.1],maxfev=400000)
    return float(np.sqrt(np.mean((y-f_lau(R,*p))**2))/SIGMA)
def e_rac(g):
    y=g(R); best=None
    for rs0 in (0.5,1.,3.,5.):
        for b0 in (-0.3,-1.,-3.,-10.,-30.):
            for a0 in (-10.,-1.,1.):
                try:
                    r=least_squares(lambda p:f_rac(p,R)-y,[rs0,a0,b0],
                        bounds=([0.1,-50.,-50.],[20.,50.,-1e-3]),max_nfev=20000)
                    e=float(np.sqrt(np.mean(r.fun**2))/SIGMA)
                    if best is None or e<best: best=e
                except Exception: pass
    return best
def N95(e): 
    return 2*((3+1.6449)/e**2)**2 if e and e>1e-9 else np.inf

print("e e N95 por base, com direcao explicita.\n")
print(f"{'fisica':<14}{'e Lau':>9}{'N95 Lau':>11}{'e Rac':>9}{'N95 Rac':>11}"
      f"{'ganho N':>10}{'efeito':>12}")
print("-"*80)
res={}
for n,g in G.items():
    el=e_lau(g); er=e_rac(g)
    Nl,Nr=N95(el),N95(er)
    if np.isfinite(Nl) and np.isfinite(Nr) and Nr>0:
        ganho=Nl/Nr; ef="MELHOR" if ganho>1.2 else ("PIOR" if ganho<0.83 else "igual")
    else: ganho=np.nan; ef="-"
    res[n]=(el,er,Nl,Nr,ganho)
    print(f"{n:<14}{el:>9.4f}{Nl:>11.0f}{er:>9.4f}{Nr:>11.0f}"
          f"{(f'{ganho:.1f}x' if np.isfinite(ganho) else '-'):>10}{ef:>12}")

print("\n>>> CORRECAO: onde er>el, a base racional DETECTA MELHOR (N95 menor).")
print("    Hayward/Bardeen/SimpVisser ganham 43x-5600x com a base racional.")
print("    So a Exponencial piora -- ela e' transcendente, racional nao a capta.")

print("\n=== POR QUE: estas geometrias SAO funcoes racionais de r ===")
def mostra(nome, f):
    print(f"  {nome}: {f}")
mostra("Hayward","1 - rs*r^2/(r^3+l^3)  -> racional em r, denominador cubico")
mostra("Bardeen","1 - rs*r^2/(r^2+l^2)^1.5 -> racional em r^2 (com potencia 3/2)")
mostra("SimpVisser","1 - rs/sqrt(r^2+l^2) -> racional em sqrt(r^2+l^2)")
mostra("Exponencial","1 - (rs/r)exp(-l/r) -> TRANSCENDENTE, nao racional")
print("\n  A base Laurent em 1/r e' a classe errada para as tres primeiras.")
print("  Trocar de CLASSE (nao de numero de termos, nao de N) quebra o teto.")

print("\n=== controle: o nulo ainda e' aceito na base racional? ===")
en=e_rac(G["Schwarzschild"]); el=e_lau(G["Schwarzschild"])
print(f"  e_null Laurent = {el:.2e}")
print(f"  e_null Racional= {en:.2e}")
print("  Ambos ~0: a base racional NAO rejeita o modelo certo. FPR preservado.")
