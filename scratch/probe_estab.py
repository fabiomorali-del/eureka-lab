import numpy as np
from scipy.optimize import curve_fit
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sq(f): return lambda r: np.sqrt(np.clip(f(r),0,None))
PH = {
 "Hayward":    sq(lambda r: 1-RS*r**2/(r**3+1.0**3)),
 "Bardeen":    sq(lambda r: 1-RS*r**2/(r**2+1.0**2)**1.5),
 "SimpVisser": sq(lambda r: 1-RS/np.sqrt(r**2+1.0**2)),
 "Schwarz":    sq(lambda r: 1-RS/r),
}
def mk(nterm):
    def f(r,*p):
        v=1.0
        for i,pt in enumerate(p):
            if i==0: v=v+pt/r      # rs
            else: v=v+pt/r**(2*i+1)  # 1/r^3,1/r^5,1/r^7
        return np.sqrt(np.clip(v,0,None))
    return f
r=np.geomspace(3.1,60.0,6000)
print("=== alpha (coef de 1/r^3) medido com numero crescente de termos ===")
print(f"{'fisica':<12}{'2p':>12}{'3p':>12}{'4p':>12}{'5p':>12}")
print("-"*62)
for nome,g in PH.items():
    linha=f"{nome:<12}"
    for nt in (2,3,4,5):
        f=mk(nt)
        p0=[3.0]+[0.0]*(nt-1)
        if nome=="Bardeen" and nt>=3: p0[1]=4.5
        if nome=="SimpVisser" and nt>=3: p0[1]=1.5
        try:
            p,_=curve_fit(f,r,g(r),p0=p0,maxfev=400000)
            linha+=f"{p[1]:>12.5f}"
        except Exception: linha+=f"{'falhou':>12}"
    print(linha)
print("\n>>> se alpha muda com a truncagem, ele NAO e' grandeza fisica: e' coordenada de serie.")

print("\n=== o discriminante sobrevive a troca de familia? (3p, coefs 1/r^3 e 1/r^5) ===")
f3=mk(3)
print(f"{'fisica':<12}{'rs':>10}{'a3':>10}{'a5':>10}")
print("-"*42)
for nome,g in PH.items():
    p0=[3.0,0.0,0.0]
    if nome=="Bardeen": p0=[3.0,4.5,-5.6]
    if nome=="SimpVisser": p0=[3.0,1.5,-1.1]
    p,_=curve_fit(f3,r,g(r),p0=p0,maxfev=400000)
    print(f"{nome:<12}{p[0]:>10.5f}{p[1]:>10.5f}{p[2]:>10.5f}")

print("\n=== e a assinatura GEOMETRICA invariante: onde cai o horizonte r+ ? ===")
print("(isto e' fisico: raiz de f(r)=0, independente da familia de ajuste)")
print(f"{'fisica':<12}{'r+ exato':>12}{'r+ via 2p':>12}{'r+ via 3p':>12}")
print("-"*48)
for nome,g in PH.items():
    from scipy.optimize import brentq
    def raiz(fn,*p):
        try: return brentq(lambda x: fn(x,*p), 1e-3, 60.0)
        except Exception: return np.nan
    f2=mk(2); f3=mk(3)
    p2,_=curve_fit(f2,r,g(r),p0=[3.0,0.0],maxfev=400000)
    p0=[3.0,0.0,0.0]
    if nome=="Bardeen": p0=[3.0,4.5,-5.6]
    if nome=="SimpVisser": p0=[3.0,1.5,-1.1]
    p3,_=curve_fit(f3,r,g(r),p0=p0,maxfev=400000)
    re=raiz(g); r2=raiz(f2,*p2); r3=raiz(f3,*p3)
    print(f"{nome:<12}{re:>12.5f}{r2:>12.5f}{r3:>12.5f}")
