import numpy as np
from scipy.optimize import curve_fit
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))
V={"Hayward":lambda r: sqv(1-RS*r**2/(r**3+1)),
   "Bardeen":lambda r: sqv(1-RS*r**2/(r**2+1)**1.5),
   "SimpVisser":lambda r: sqv(1-RS/np.sqrt(r**2+1)),
   "Schwarz":lambda r: sqv(1-RS/r)}
def fam(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))

print("Pergunta: o corte FIXO chi2_red>1.5 equivale a que sensibilidade em e?")
print("chi2_red = 1 + lam/dof, lam = N e^2  =>  e_min = sqrt(0.5*dof/N)\n")
print(f"{'N':>8}{'e_min @corte 1.5':>19}{'null 99.9%':>13}{'z efetivo':>12}{'e_min @z=3':>13}")
print("-"*67)
for N in (200,500,2000,6000,20000,100000):
    dof=N-2
    e15=np.sqrt(0.5*dof/N)
    sd=np.sqrt(2/dof)
    q999=1+3.09*sd
    z=(1.5-1)/sd
    e3=np.sqrt(3*np.sqrt(2*dof)/N)
    print(f"{N:>8}{e15:>19.4f}{q999:>13.4f}{z:>11.1f}s{e3:>13.4f}")

print("\n>>> Confirma: e_min do corte 1.5 e' ~constante (0.71 sigma) em qualquer N.")
print("    O corte calibrado fica MAIS sensivel com N (e_min ~ N^-1/4).")
print("    Logo: corte fixo = detector de e fixo, que nao aproveita mais dados.\n")

print("=== e medido (assintotico, N=30000) ===")
r=np.geomspace(3.05,60.0,30000)
E={}
for n,g in V.items():
    p,_=curve_fit(fam,r,g(r),p0=[3.0,1.0],maxfev=400000)
    e=float(np.sqrt(np.mean(((g(r)-fam(r,*p))/SIGMA)**2)))
    E[n]=e
    print(f"  {n:<12} e={e:.4f}s  -> N95(z=3)=2*9/e^4={2*9/e**4:>10.0f}  N@corte1.5={(0.5*E[n]**2 and 0):>0}  por e: e>0.71? {'DETECTA' if e>0.707 else 'NAO DETECTA'}")

print("\n=== previsao selada: e^-4 vs medicao direta do poder ===")
def poder(g,N,nseed=60,z=3.0):
    r=np.geomspace(3.05,60.0,N); rg=np.random.default_rng(808)
    nl=[]
    for _ in range(nseed):
        y=V["Schwarz"](r)+rg.normal(0,SIGMA,N)
        p,_=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=200000)
        nl.append(np.sum(((y-fam(r,*p))/SIGMA)**2)/(N-2))
    C=np.percentile(nl,100*(1-2*(1-0.99865)))
    rej=0
    for _ in range(nseed):
        y=g(r)+rg.normal(0,SIGMA,N)
        p,_=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=200000)
        if np.sum(((y-fam(r,*p))/SIGMA)**2)/(N-2)>C: rej+=1
    return rej/nseed,C
print(f"{'fisica':<12}{'N_pred(z=3)':>13}{'poder@N/4':>11}{'poder@N':>10}{'poder@4N':>10}")
print("-"*58)
for n,g in V.items():
    if n=="Schwarz": continue
    Np=max(int(2*9/E[n]**4),10)
    p4,_,p1,p4x=[None]*4
    r1,_,_=poder(g,max(Np//4,8))
    r2,_,_=poder(g,Np)
    r3,_,_=poder(g,Np*4)
    print(f"{n:<12}{Np:>13}{r1*100:>10.0f}%{r2*100:>9.0f}%{r3*100:>9.0f}%")
