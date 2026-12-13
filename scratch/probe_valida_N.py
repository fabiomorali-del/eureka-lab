"""VALIDACAO DECISIVA: a lei N ∝ rmin^(4m)/pi(m)^4 prediz poder medido?
Teste honesto: fixa poder alvo 95%, calcula N da lei, mede com Monte Carlo.
Se a lei estiver certa, o poder medido cai em ~95% para TODOS os m.
"""
import numpy as np
from scipy import stats
M,A,EPS = 1.5,0.8,1e-5
ALPHA = 2.7e-3; ZA=float(stats.norm.isf(ALPHA/2)); ZB=float(stats.norm.isf(0.05))
RMIN,RMAX = 3.2,200.0
def om_kerr(r): return np.sqrt(M)/(r**1.5 + A*np.sqrt(M))
def om_def(r,Aamp,m): return 1.0/(1.0/om_kerr(r) + Aamp/r**m)

def pi_m(m):
    rr = np.geomspace(RMIN,RMAX,400)
    X = np.column_stack([rr**1.5, np.ones_like(rr)])
    f = 1.0/rr**m; w = om_kerr(rr)**4; sw=np.sqrt(w/w.max())
    b,*_ = np.linalg.lstsq(X*sw[:,None], f*sw, rcond=None)
    res = f-X@b
    return float(np.sqrt(np.sum(w*res**2)/np.sum(w*f**2)))

def n95(m, Aamp):
    """N previsto pela lei para poder 95%."""
    p = pi_m(m)
    e = (Aamp*M/EPS) * p * (1.065*RMIN)**(-m)
    return max(int(2*((ZA+ZB)/e**2)**2), 20)

def poder(m, Aamp, N, nseed=150, seed=42):
    r = np.geomspace(RMIN,RMAX,N)
    dof = N-2
    X = np.column_stack([r**1.5, np.ones_like(r)])
    crit = stats.chi2.isf(ALPHA,dof)
    rng = np.random.default_rng(seed)
    rej=0
    for _ in range(nseed):
        om = om_def(r,Aamp,m) + rng.normal(0,EPS,N)
        y = 1.0/om; u = 1.0/y
        w = u**4            # peso correto (Omega^4)
        sw = np.sqrt(w/w.max())
        b,*_ = np.linalg.lstsq(X*sw[:,None], y*sw, rcond=None)
        res = (y - X@b)*sw
        chi = float(np.sum(res**2)/np.sum(w/w.max())*1.0)
        # chi2 ponderado normalizado: usa residuos ponderados padrao
        chi = float(np.sum((res/np.sqrt(w/w.max()*w/w.max()))**0))*0
        # mais simples: chi2 = sum(w*(y-Xb)^2)/sigma_u^2 com sigma_u=eps/Omega^2
        rr = y - X@b
        chi = float(np.sum((rr/(EPS/u**2))**2))
        if chi > crit: rej+=1
    return rej/nseed

print("="*76)
print("VALIDACAO: N da lei -> poder medido deve dar ~95%")
print("="*76)
print(f"  ZA={ZA:.3f} ZB={ZB:.3f} | rmin={RMIN} | r_eff=1.065*rmin={1.065*RMIN:.3f}")
print(f"\n  {'m':>3}{'pi(m)':>9}{'A amp':>9}{'N lei':>10}{'poder':>9}{'ok?':>6}")
for Aamp in (2.0,):
    for m in (2,3,4,5,6):
        N = n95(m,Aamp)
        if N>40000:
            print(f"  {m:>3}{pi_m(m):>9.4f}{Aamp:>9.1f}{N:>10}{'--':>9}{'N alto':>6}")
            continue
        p = poder(m,Aamp,N)
        ok = "OK" if p>=0.85 else "FALHOU"
        print(f"  {m:>3}{pi_m(m):>9.4f}{Aamp:>9.1f}{N:>10}{p*100:>8.0f}%{ok:>6}")
print()
print("  Se todos derem ~95%, a lei de escala esta VALIDADA.")
