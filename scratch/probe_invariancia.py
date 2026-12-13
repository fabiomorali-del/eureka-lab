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
JAN=[(3.05,8.0),(3.05,15.0),(5.0,25.0),(8.0,40.0),(3.05,60.0)]
print("=== alpha medido por JANELA (noise-free). Se varia -> artefato de serie ===")
print(f"{'fisica':<12}"+"".join(f"{f'[{a}-{b}]':>13}" for a,b in JAN)+f"{'amplitude':>12}")
print("-"*105)
INV={}
for n,g in V.items():
    al=[]
    for a,b in JAN:
        r=np.geomspace(a,b,2000)
        p,_=curve_fit(fam,r,g(r),p0=[3.0,1.0],maxfev=400000)
        al.append(p[1])
    INV[n]=(al,max(al)-min(al))
    print(f"{n:<12}"+"".join(f"{x:>13.5f}" for x in al)+f"{max(al)-min(al):>12.5f}")

print("\n=== TESTE DE INVARIANCIA: qual estatistica tem mais poder @ FPR fixo? ===")
print("T1: alpha global > 3sigma (1 gl)   T2: chi2_red (dof gl)")
print("T3: AMPLITUDE de alpha entre janelas > 3sigma (deteccao de inconsistencia)")
N=600
r=np.geomspace(3.05,60.0,N)
rg=np.random.default_rng(31)

def stats(y):
    p,_=curve_fit(fam,r,y,p0=[3.0,1.0],sigma=np.full_like(r,SIGMA),maxfev=400000)
    chi=float(np.sum(((y-fam(r,*p))/SIGMA)**2))/(N-2)
    als=[]
    for a,b in JAN:
        m=(r>=a)&(r<=b)
        if m.sum()<50: als.append(np.nan); continue
        try:
            pp,_=curve_fit(fam,r[m],y[m],p0=[3.0,1.0],sigma=np.full_like(r[m],SIGMA),maxfev=400000)
            als.append(pp[1])
        except Exception: als.append(np.nan)
    als=np.array(als)
    amp=np.nanmax(als)-np.nanmin(als)
    return p[1], chi, amp

# calibrar no null
a0,c0,m0=[],[],[]
for _ in range(150):
    y=V["Schwarz"](r)+rg.normal(0,SIGMA,N)
    a,c,m=stats(y); a0.append(a); c0.append(c); m0.append(m)
a0=np.array(a0);c0=np.array(c0);m0=np.array(m0)
sa=np.std(a0); Cc=np.percentile(c0,99.73); Cm=np.percentile(m0,99.73)
print(f"  null: sd(alpha)={sa:.5f}  C_chi={Cc:.4f}  C_amp={Cm:.5f}")
print(f"\n{'fisica':<12}{'T1 a/sa':>11}{'T2 chi2':>10}{'T3 amp/C':>11}{'T1 sig':>9}{'T2 sig':>9}{'T3 sig':>9}")
print("-"*70)
for n,g in V.items():
    if n=="Schwarz": continue
    t1=t2=t3=0; v1=v2=v3=[]
    for _ in range(100):
        y=g(r)+rg.normal(0,SIGMA,N)
        a,c,m=stats(y)
        v1.append(abs(a)/sa); v2.append(c); v3.append(m)
        if abs(a)/sa>3: t1+=1
        if c>Cc: t2+=1
        if m>Cm: t3+=1
    print(f"{n:<12}{np.median(v1):>11.1f}{np.median(v2):>10.4f}{np.median(v3)/Cm:>11.2f}{t1:>8}%{t2:>8}%{t3:>8}%")
