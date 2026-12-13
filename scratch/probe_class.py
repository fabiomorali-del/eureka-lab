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
 "Schwarz":    sq(lambda r: 1-RS/r),
}
N=6000
r=np.geomspace(3.1,60.0,N)
print("=== assinatura (rs, alpha) sem ruido + incerteza esperada com N=6000 ===")
print(f"{'fisica':<12}{'rs':>10}{'alpha':>10}{'sig_rs':>10}{'sig_a':>10}{'sep(rs)':>9}{'sep(a)':>9}")
print("-"*72)
SIG={}
for nome,g in PH.items():
    y=g(r)
    p,C=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=400000)
    sr,sa=np.sqrt(C[0,0]),np.sqrt(C[1,1])
    SIG[nome]=(p[0],p[1],sr,sa)
    print(f"{nome:<12}{p[0]:>10.5f}{p[1]:>10.5f}{sr:>10.5f}{sa:>10.5f}")

print("\n=== Poder de CLASSIFICAR: Monte Carlo, 200 realizações por fisica, N=6000 ===")
print("regra: vizinho mais proximo em (rs,alpha) normalizado pelas sigmas")
nomes=[k for k in PH if k!="Schwarz"]
centros={k:np.array(SIG[k][:2]) for k in PH}
esc=np.array([np.mean([SIG[k][2] for k in PH]), np.mean([SIG[k][3] for k in PH])])
conf=np.zeros((len(nomes),len(nomes)),int)
for i,verdade in enumerate(nomes):
    rg=np.random.default_rng(500+i)
    for _ in range(200):
        y=PH[verdade](r)+rg.normal(0,SIGMA,N)
        p,_=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=400000)
        d=[np.linalg.norm((p-centros[k])/esc) for k in nomes]
        conf[i,int(np.argmin(d))]+=1
print(f"{'verdade\\escolha':<15}"+"".join(f"{k[:9]:>10}" for k in nomes))
for i,k in enumerate(nomes):
    print(f"{k:<15}"+"".join(f"{conf[i,j]:>10}" for j in range(len(nomes))))
acc=np.trace(conf)/conf.sum()
print(f"\n  acuracia de classificacao = {acc*100:.1f}%")

print("\n=== quanto N para separar Hayward de Bardeen (ambos c1=-3) ===")
# separacao em sigmas entre os dois centros, escalando com sqrt(N)
d=np.linalg.norm((centros['Hayward']-centros['Bardeen'])/esc)
print(f"  distancia normalizada @N=6000 = {d:.2f} sigma")
for Nn in (6000,25000,100000,250000):
    print(f"  N={Nn:<7} -> separacao = {d*np.sqrt(Nn/6000):.1f} sigma")
