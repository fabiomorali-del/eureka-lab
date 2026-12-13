import numpy as np
from scipy.optimize import curve_fit
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))
V={"Hayward":lambda r: sqv(1-RS*r**2/(r**3+1)),
   "Bardeen":lambda r: sqv(1-RS*r**2/(r**2+1)**1.5),
   "SimpVisser":lambda r: sqv(1-RS/np.sqrt(r**2+1)),
   "Exponencial":lambda r: sqv(1-(RS/r)*np.exp(-0.6/r)),
   "Schwarz":lambda r: sqv(1-RS/r)}
def fam(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))

def ajusta(r,y):
    p,C=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=400000)
    chi2=float(np.sum(((y-fam(r,*p))/SIGMA)**2))
    return p,float(np.sqrt(C[1,1])),chi2

def dois_testes(N,nseed=120,z=3.0):
    """Retorna (poder_teste_chi2, poder_teste_alpha) com FPR calibrado em z sigma."""
    r=np.geomspace(3.1,60.0,N); dof=N-2
    rg=np.random.default_rng(2024)
    # calibra AMBOS no null (Schwarzschild): quantil para FPR=0.27% (z=3 bilateral)
    chi_null=[]; al_null=[]
    for _ in range(nseed):
        y=V["Schwarz"](r)+rg.normal(0,SIGMA,N)
        p,sa,c=ajusta(r,y); chi_null.append(c/dof); al_null.append(p[1]/sa)
    chi_null=np.array(chi_null); al_null=np.array(al_null)
    Cchi=np.percentile(chi_null,100*(1-0.0027))
    Cal=np.percentile(np.abs(al_null),100*(1-0.0027))
    res={}
    for nome,g in V.items():
        if nome=="Schwarz": continue
        pc=pa=0
        for _ in range(nseed):
            y=g(r)+rg.normal(0,SIGMA,N)
            p,sa,c=ajusta(r,y)
            if c/dof>Cchi: pc+=1
            if abs(p[1]/sa)>Cal: pa+=1
        res[nome]=(pc/nseed,pa/nseed)
    return res,Cchi,Cal

print("FPR fixado em 0.27% (3 sigma bilateral) para OS DOIS testes, calibrado no null.")
print(f"{'N':>7} {'fisica':<12}{'poder chi2':>12}{'poder alpha':>13}{'razao':>9}")
print("-"*55)
for N in (200,500,1500,4000):
    res,Cc,Ca=dois_testes(N)
    for nome,(pc,pa) in res.items():
        raz=f"{pa/max(pc,1e-9):.1f}x" if pa>0 else "-"
        print(f"{N:>7} {nome:<12}{pc*100:>11.0f}%{pa*100:>12.0f}%{raz:>9}")
    print()

print("=== N para 50% de poder em cada teste (interpolando) ===")
print(f"{'fisica':<12}{'N50 chi2':>11}{'N50 alpha':>12}{'fator':>8}")
print("-"*45)
import numpy as np
for nome in ("Hayward","Bardeen","SimpVisser","Exponencial"):
    Ns=[100,300,1000,3000,10000,30000]
    pcs=[];pas=[]
    for N in Ns:
        res,_,_=dois_testes(N,nseed=40)
        pcs.append(res[nome][0]); pas.append(res[nome][1])
    def n50(Ns,ps):
        for i in range(1,len(ps)):
            if ps[i]>=0.5:
                if ps[i-1]<0.5:
                    return Ns[i-1]*(Ns[i]/Ns[i-1])**(0.5-ps[i-1])/(ps[i]-ps[i-1])
                return Ns[i]
        return float('inf')
    a=n50(Ns,pas); b=n50(Ns,pcs)
    print(f"{nome:<12}{b:>11.0f}{a:>12.0f}{(b/a if a and np.isfinite(a) and a>0 else np.nan):>7.1f}x")
