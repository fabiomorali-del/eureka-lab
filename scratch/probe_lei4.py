import numpy as np
from scipy.optimize import curve_fit
from scipy import stats
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sq(f): return lambda r: np.sqrt(np.clip(f(r),0,None))
PH = {
 "Hayward":    sq(lambda r: 1-RS*r**2/(r**3+1.0**3)),
 "Bardeen":    sq(lambda r: 1-RS*r**2/(r**2+1.0**2)**1.5),
 "SimpVisser": sq(lambda r: 1-RS/np.sqrt(r**2+1.0**2)),
 "Exponencial":sq(lambda r: 1-(RS/r)*np.exp(-0.6/r)),
}
def fam(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))

def e_de(g,N=3000):
    r=np.geomspace(3.1,60.0,N); y=g(r)
    p,_=curve_fit(fam,r,y,p0=[3.0,1.0],maxfev=400000)
    return float(np.sqrt(np.mean((y-fam(r,*p))**2))/SIGMA)

print("LEI: chi2_red = 1 + lam/dof, lam=N*e^2 ; flutuacao do null = sqrt(2/dof)")
print("deteccao em z sigma exige  lam > z*sqrt(2*dof)  =>  N > 2*z^2/e^4\n")
print(f"{'fisica':<12}{'e=rms/s':>10}{'N(z=3)':>12}{'N(z=5)':>12}{'N(z=5) antigo(e^-2)':>22}{'razao':>8}")
print("-"*78)
E={}
for nome,g in PH.items():
    e=e_de(g); E[nome]=e
    print(f"{nome:<12}{e:>10.4f}{2*9/e**4:>12.0f}{2*25/e**4:>12.0f}{25/e**2:>22.0f}{(2*25/e**4)/(25/e**2):>7.1f}x")

print("\n=== validacao direta: poder medido vs N previsto para 95% de deteccao ===")
print(f"{'fisica':<12}", "".join(f"{'N='+str(N):>12}" for N in (3000,6000,12000,30000)))
print("-"*64)
for nome,g in PH.items():
    linha=f"{nome:<12}"
    for N in (3000,6000,12000,30000):
        r=np.geomspace(3.1,60.0,N)
        rg=np.random.default_rng(4242)
        # null calibrado
        nulls=np.array([ ]
        )
        n_l=[]
        for _ in range(50):
            y=PH["Hayward"](r) if False else sq(lambda x:1-RS/x)(r)
            y=y+rg.normal(0,SIGMA,N)
            p,_=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=200000)
            n_l.append(np.sum(((y-fam(r,*p))/SIGMA)**2)/(N-2))
        C=np.percentile(n_l,95)
        rej=0
        for _ in range(50):
            y=g(r)+rg.normal(0,SIGMA,N)
            p,_=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=200000)
            if np.sum(((y-fam(r,*p))/SIGMA)**2)/(N-2) > C: rej+=1
        linha += f"{rej*2:>11}%"
    print(linha)
