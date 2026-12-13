import numpy as np
from scipy.optimize import curve_fit
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sq(f): return lambda r: np.sqrt(np.clip(f(r),0,None))
def fam(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))

def e_de(g,N=20000):
    r=np.geomspace(3.1,60.0,N); y=g(r)
    p,_=curve_fit(fam,r,y,p0=[3.0,1.0],maxfev=400000)
    return float(np.sqrt(np.mean((y-fam(r,*p))**2))/SIGMA)

# fisica sintetica com e controlado: 1 + A/r^k  fora da familia
def faz(A,k):
    return sq(lambda r: 1-RS/r+A/r**k)

print("=== e medido vs A, para ordens k fora da familia (k=4 e k=5) ===")
print(f"{'k':>3}{'A':>10}{'e':>10}{'e/A':>9}  (linearidade em A?)")
for k in (4,5):
    ref=None
    for A in (0.5,1.0,2.0,4.0):
        e=e_de(faz(A,k)); 
        if ref is None: ref=e/A
        print(f"{k:>3}{A:>10.1f}{e:>10.4f}{e/A:>9.5f}")
    print()

print("=== teste do expoente: e deve escalar como A^1, entao N95=21.6/e^4 ~ A^-4 ===")
print(f"{'A':>6}{'e':>10}{'N95=21.6/e^4':>15}{'log':>8}")
es=[]
for A in (0.3,0.6,1.2,2.4,4.8):
    e=e_de(faz(A,4)); es.append((A,e))
    print(f"{A:>6.1f}{e:>10.4f}{21.6/e**4:>15.0f}{np.log10(21.6/e**4):>8.2f}")
A_=np.array([a for a,_ in es]); E_=np.array([e for _,e in es])
slope=np.polyfit(np.log(A_),np.log(E_),1)[0]
print(f"\n  inclinacao log(e) vs log(A) = {slope:.4f}  (previsto 1.0 -> N ~ A^-4)")
print(f"  inclinacao log(N95) vs log(A) = {-4*slope:.4f}  (previsto -4.0)")

print("\n=== validacao direta das curvas de poder nos N previstos ===")
def poder(g,N,nseed=40):
    r=np.geomspace(3.1,60.0,N); rg=np.random.default_rng(11)
    nl=[]
    for _ in range(nseed):
        y=sq(lambda x:1-RS/x)(r)+rg.normal(0,SIGMA,N)
        p,_=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=200000)
        nl.append(np.sum(((y-fam(r,*p))/SIGMA)**2)/(N-2))
    C=np.percentile(nl,95); rej=0
    for _ in range(nseed):
        y=g(r)+rg.normal(0,SIGMA,N)
        p,_=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=200000)
        if np.sum(((y-fam(r,*p))/SIGMA)**2)/(N-2)>C: rej+=1
    return rej/nseed

print(f"{'A':>6}{'e':>10}{'N50=5.4/e^4':>14}{'poder@N50':>11}{'N95=21.6/e^4':>15}{'poder@N95':>11}")
for A in (0.6,1.2,2.4):
    e=e_de(faz(A,4)); N50=max(int(5.4/e**4),5); N95=max(int(21.6/e**4),8)
    print(f"{A:>6.1f}{e:>10.4f}{N50:>14}{poder(faz(A,4),N50)*100:>10.0f}%{N95:>15}{poder(faz(A,4),N95)*100:>10.0f}%")
