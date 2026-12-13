"""CRITICO: peso 'errado' pode dar mais e^2 mas DESCALIBRAR o nulo.
Se o nulo nao for chi2(dof), o 'ganho' e' falso positivo, nao poder.
Testa: (a) nulo calibrado com c != 6?  (b) poder real por Monte Carlo.
"""
import numpy as np
from scipy import stats
M,A,EPS=1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0; ALPHA=2.7e-3
def om_kerr(r): return np.sqrt(M)/(r**1.5+A*np.sqrt(M))

def prepara(N):
    r=np.geomspace(RMIN,RMAX,N); u0=1.0/om_kerr(r); su=EPS*u0**2
    X=np.column_stack([r**1.5,np.ones_like(r)])
    return r,u0,su,X

print("="*78)
print("(a) NULO: deformacao ZERO, ajuste com peso c. chi2/dof deve dar ~1")
print("="*78)
N=400; r,u0,su,X=prepara(N)
print(f"  {'c':>5}{'chi2/dof':>12}{'FP @2.7e-3':>14}{'veredito':>12}")
for c in (0,2,4,6,8,12,20):
    w=r**(-float(c))
    rng=np.random.default_rng(3); chis=[]; rej=0
    crit=stats.chi2.isf(ALPHA,N-2)
    for _ in range(400):
        om=1.0/u0+rng.normal(0,EPS,N)   # deformacao ZERO
        y=1.0/om
        b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(y*w))
        chi=float(np.sum(((y-X@b)/su)**2))
        chis.append(chi); rej += (chi>crit)
    m=float(np.mean(chis))
    print(f"  {c:>5}{m/(N-2):>12.4f}{rej/400:>13.2%}"
          f"{'OK' if abs(m/(N-2)-1)<0.15 else 'DESCALIBRADO':>12}")

print()
print("="*78)
print("(b) PODER REAL: deformacao presente, limiar calibrado POR c")
print("="*78)
def poder(m_def,c,N,nseed=300,seed=17):
    r,u0,su,X=prepara(N); w=r**(-float(c))
    # limiar empírico do nulo (calibra para este c)
    rng=np.random.default_rng(999)
    null=[]
    for _ in range(300):
        y=1.0/(u0+rng.normal(0,EPS,N))
        b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(y*w))
        null.append(float(np.sum(((y-X@b)/su)**2)))
    crit=float(np.quantile(null,1-ALPHA))
    # amp que da e^2 ~ 0.5 no c de referencia
    amp=0.3
    rng=np.random.default_rng(seed); rej=0
    for _ in range(nseed):
        u=u0+amp/r**m_def
        y=1.0/(u+rng.normal(0,EPS,N))
        b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(y*w))
        if float(np.sum(((y-X@b)/su)**2))>crit: rej+=1
    return rej/nseed,crit

print("  amostra N=400, amp=0.3, limiar calibrado por c")
print(f"  {'m':>3}" + "".join(f"{'c='+str(c):>9}" for c in (0,2,4,6,8,12)))
for m_def in (2,4,6):
    linha=[]
    for c in (0,2,4,6,8,12):
        p,_=poder(m_def,c,400)
        linha.append(f"{p*100:>8.0f}%")
    print(f"  {m_def:>3}"+"".join(linha))
print()
print("  Se poder(c!=6) > poder(c=6), o ganho e' REAL.")
