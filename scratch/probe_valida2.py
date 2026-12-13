import numpy as np
from scipy import stats
M,A,EPS = 1.5,0.8,1e-5
ALPHA=2.7e-3; ZA=float(stats.norm.isf(ALPHA/2)); ZB=float(stats.norm.isf(0.05))
RMIN,RMAX=3.2,200.0; REFF=1.065*RMIN
def om_kerr(r): return np.sqrt(M)/(r**1.5 + A*np.sqrt(M))
def pi_m(m):
    rr=np.geomspace(RMIN,RMAX,400); X=np.column_stack([rr**1.5,np.ones_like(rr)])
    f=1.0/rr**m; w=om_kerr(rr)**4; sw=np.sqrt(w/w.max())
    b,*_=np.linalg.lstsq(X*sw[:,None],f*sw,rcond=None); res=f-X@b
    return float(np.sqrt(np.sum(w*res**2)/np.sum(w*f**2)))
def n95(m,Aamp):
    p=pi_m(m); e=(Aamp*M/EPS)*p*REFF**(-m)
    return max(int(2*((ZA+ZB)/e**2)**2),20)
def poder(m,Aamp,N,nseed=200,seed=7):
    r=np.geomspace(RMIN,RMAX,N); dof=N-2
    X=np.column_stack([r**1.5,np.ones_like(r)])
    crit=stats.chi2.isf(ALPHA,dof); rng=np.random.default_rng(seed); rej=0
    u0=1.0/om_kerr(r)
    for _ in range(nseed):
        om=1.0/(u0+Aamp/r**m)+rng.normal(0,EPS,N)
        y=1.0/om; su=EPS*y**2
        w=1.0/su**2; sw=np.sqrt(w/w.max())
        b,*_=np.linalg.lstsq(X*sw[:,None],y*sw,rcond=None)
        chi=float(np.sum(((y-X@b)/su)**2))
        if chi>crit: rej+=1
    return rej/nseed
print("="*74)
print("VALIDACAO: amplitude escolhida para N na faixa 100-10000")
print("="*74)
print(f"  {'m':>3}{'pi(m)':>9}{'amp':>10}{'N lei':>9}{'poder':>8}{'ok?':>7}")
res=[]
for m in (2,3,4,5,6):
    # escolhe amp para N ~ 2000
    amp=1.0
    while n95(m,amp)<1500 and amp>1e-12: amp*=0.5
    N=n95(m,amp)
    if N>30000: print(f"  {m:>3}{pi_m(m):>9.4f}{amp:>10.1e}{N:>9}{'--':>8}{'caro':>7}"); continue
    p=poder(m,amp,N)
    ok="OK" if 0.85<=p<=1.0 else "FALHOU"
    print(f"  {m:>3}{pi_m(m):>9.4f}{amp:>10.1e}{N:>9}{p*100:>7.0f}%{ok:>7}")
    res.append((m,N,p))
print()
if res:
    print(f"  poder medio = {np.mean([r[2] for r in res])*100:.0f}%  (alvo 95%)")
