import numpy as np
from scipy.optimize import curve_fit, brentq
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))
def v_hay(r,l=1.0): return 1-RS*r**2/(r**3+l**3)
def v_bar(r,l=1.0): return 1-RS*r**2/(r**2+l**2)**1.5
def v_sv(r,l=1.0):  return 1-RS/np.sqrt(r**2+l**2)
def v_sch(r):       return 1-RS/r
V={"Hayward":v_hay,"Bardeen":v_bar,"SimpVisser":v_sv,"Schwarz":v_sch}

def raizes(f):
    xs=np.linspace(0.2,30,200000); ys=f(xs); out=[]
    for i in range(len(xs)-1):
        if ys[i]==0: out.append(xs[i])
        elif ys[i]*ys[i+1]<0:
            out.append(brentq(f,xs[i],xs[i+1]))
    return out

print("=== horizontes reais (raizes de f=0, bracketing correto) ===")
H={}
for n,f in V.items():
    rs=raizes(f); H[n]=rs
    print(f"  {n:<12} r+ = {rs[0]:.5f}   (todas: {[f'{x:.4f}' for x in rs]})")

print("\n=== r+ via AJUSTE (familia 2p), invertendo y^2=1-rs/r+a/r^3 ===")
def fam(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))
r=np.geomspace(3.1,60.0,6000)
def rmais_modelo(rs,a):
    # resolve 1-rs/r+a/r^3=0 -> r^3-rs r^2+a=0
    co=[1.0,-rs,0.0,a]
    rr=np.roots(co)
    real=[x.real for x in rr if abs(x.imag)<1e-9 and x.real>0.5]
    return min(real) if real else np.nan
print(f"{'fisica':<12}{'r+ exato':>11}{'r+ 2p':>11}{'erro':>11}")
print("-"*46)
for n,f in V.items():
    p,_=curve_fit(fam,r,sqv(f(r)),p0=[3.0,1.0],maxfev=400000)
    rm=rmais_modelo(*p); re=H[n][0]
    print(f"{n:<12}{re:>11.5f}{rm:>11.5f}{rm-re:>11.5f}")

print("\n=== r+ e' estavel com a truncagem? (2p vs 3p vs 4p) ===")
def mk(nt):
    def f(r,*p):
        v=1.0
        for i,pt in enumerate(p):
            v+=pt/r if i==0 else pt/r**(2*i+1)
        return np.sqrt(np.clip(v,0,None))
    return f
def rp(fn,p):
    c=[1.0]+[0.0]*0
    # v(r)=0 -> sum p_i r^{-(2i+1)} + 1 =0 ; multiplica por r^(2nt-1)
    nt=len(p); coef=[0.0]*(2*nt-1)+[1.0]
    # 1 term
    coef[2*nt-2]=1.0
    for i,pt in enumerate(p):
        e=0 if i==0 else 2*i+1
        coef[(2*nt-1-1)-e+0]=0
    # faz direito: potencias de r: 0..(2nt-1)
    coef=[0.0]*(2*nt)
    coef[2*nt-1]=1.0
    for i,pt in enumerate(p):
        e=1 if i==0 else 2*i+1
        coef[2*nt-1-e]=pt
    rr=np.roots(coef)
    real=[x.real for x in rr if abs(x.imag)<1e-9 and x.real>0.5]
    return min(real) if real else np.nan
print(f"{'fisica':<12}{'exato':>10}{'2p':>10}{'3p':>10}{'4p':>10}")
print("-"*42)
for n,f in V.items():
    linha=f"{n:<12}{H[n][0]:>10.5f}"
    for nt in (2,3,4):
        fn=mk(nt); p0=[3.0]+[0.0]*(nt-1)
        if n=="Bardeen" and nt>=3: p0[1]=4.5
        if n=="SimpVisser" and nt>=3: p0[1]=1.5
        try:
            p,_=curve_fit(fn,r,sqv(f(r)),p0=p0,maxfev=400000)
            linha+=f"{rp(fn,p):>10.5f}"
        except Exception: linha+=f"{'falhou':>10}"
    print(linha)
