import numpy as np
from scipy.optimize import curve_fit, brentq
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))

# f(r) ANTES da raiz, para achar horizonte de verdade
def v_hay(r,l=1.0): return 1-RS*r**2/(r**3+l**3)
def v_bar(r,l=1.0): return 1-RS*r**2/(r**2+l**2)**1.5
def v_sv(r,l=1.0):  return 1-RS/np.sqrt(r**2+l**2)
def v_exp(r,l=0.6): return 1-(RS/r)*np.exp(-l/r)
def v_sch(r):       return 1-RS/r
V = {"Hayward":v_hay,"Bardeen":v_bar,"SimpVisser":v_sv,"Exponencial":v_exp,"Schwarz":v_sch}

def fam(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))

print("=== horizontes r+ corretos (raiz de f=0, nao da raiz quadrada) ===")
for n,f in V.items():
    try: print(f"  {n:<12} r+ = {brentq(f,1e-6,60):.5f}")
    except Exception as e: print(f"  {n:<12} sem horizonte ({e})")

r=np.geomspace(3.1,60.0,6000)
print("\n=== TESTE ABERTO: catalogo de 4, entra uma 5a geometria que NAO esta no catalogo ===")
CAT=["Hayward","Bardeen","SimpVisser","Schwarz"]
cent={}
for n in CAT:
    p,_=curve_fit(fam,r,sqv(V[n](r)),p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=400000)
    _,C=curve_fit(fam,r,sqv(V[n](r)),p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=400000)
    cent[n]=(p,np.sqrt(np.diag(C)))
esc=np.array([np.median([cent[n][1][0] for n in CAT]),np.median([cent[n][1][1] for n in CAT])])

def classifica(y,rng):
    p,_=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=400000)
    ds={n:np.linalg.norm((p-cent[n][0])/esc) for n in CAT}
    best=min(ds,key=ds.get)
    return best, ds[best], p

print(f"  escala de normalizacao: sig_rs={esc[0]:.5f} sig_a={esc[1]:.5f}")
print(f"\n  {'entrada':<14}{'escolha':>12}{'dist':>10}{'veredito':>16}")
print("  "+"-"*52)
rng=np.random.default_rng(77)
# conhecidas (in-set)
for n in CAT:
    y=sqv(V[n](r))+rng.normal(0,SIGMA,r.size)
    b,d,p=classifica(y,rng)
    print(f"  {n:<14}{b:>12}{d:>10.2f}{('OK' if b==n else 'ERRO'):>16}")
# desconhecidas (out-of-set): variacao de parametro interno 'l'
print("  --- fora do catalogo (out-of-set) ---")
out=[("Hayward l=0.6",lambda x: sqv(v_hay(x,0.6))),
     ("Hayward l=1.5",lambda x: sqv(v_hay(x,1.5))),
     ("Bardeen l=0.7",lambda x: sqv(v_bar(x,0.7))),
     ("SimpVisser l=1.4",lambda x: sqv(v_sv(x,1.4))),
     ("Exponencial l=0.6",lambda x: sqv(v_exp(x,0.6))),
     ("Gauss-Bonnet-ish",lambda x: sqv(1-RS/x+2.0/x**4))]
dist_conhecida=[]
for n in CAT:
    for _ in range(30):
        y=sqv(V[n](r))+rng.normal(0,SIGMA,r.size)
        dist_conhecida.append(classifica(y,rng)[1])
limiar=np.percentile(dist_conhecida,99)
print(f"  limiar de aceitacao (99% das conhecidas) = {limiar:.2f}")
for nome,g in out:
    y=g(r)+rng.normal(0,SIGMA,r.size)
    b,d,p=classifica(y,rng)
    vered="RECUSA OK" if d>limiar else "FALSO POSITIVO"
    print(f"  {nome:<18}{b:>12}{d:>10.2f}{vered:>16}")

print("\n=== o classificador e' catalogo ou fisica? alpha repete com 2p vs 3p ===")
print("  (se alpha muda, o centro muda, mas a separacao pode sobreviver)")
def fam3(r,rs,a3,a5): return np.sqrt(np.clip(1-rs/r+a3/r**3+a5/r**5,0,None))
for n in CAT:
    y=sqv(V[n](r))
    p2,_=curve_fit(fam,r,y,p0=[3.0,1.0],maxfev=400000)
    p3,_=curve_fit(fam3,r,y,p0=[3.0,1.0,0.0],maxfev=400000)
    print(f"  {n:<12} 2p: rs={p2[0]:.5f} a={p2[1]:.5f} | 3p: rs={p3[0]:.5f} a3={p3[1]:.5f} a5={p3[2]:.5f}")
