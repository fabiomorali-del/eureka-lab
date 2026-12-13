"""L30: todo codigo de metrica precisa reproduzir um caso conhecido primeiro.
Testa: com deformacao ZERO, a estatistica chi2 deve ser ~dof (nulo correto).
Se nao for, o teste esta quebrado.
"""
import numpy as np
from scipy import stats
M,A,EPS = 1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0
def om_kerr(r): return np.sqrt(M)/(r**1.5 + A*np.sqrt(M))

N=200; r=np.geomspace(RMIN,RMAX,N); dof=N-2
X=np.column_stack([r**1.5,np.ones_like(r)])
u0=1.0/om_kerr(r)

print("="*70)
print("NULO: deformacao ZERO. chi2 medio deve ser ~dof =",dof)
print("="*70)
rng=np.random.default_rng(3)
chis=[]
for _ in range(300):
    om=1.0/u0 + rng.normal(0,EPS,N)   # <-- deformacao zero
    y=1.0/om; su=EPS*y**2
    w=1.0/su**2; sw=np.sqrt(w/w.max())
    b,*_=np.linalg.lstsq(X*sw[:,None],y*sw,rcond=None)
    chi=float(np.sum(((y-X@b)/su)**2))
    chis.append(chi)
chis=np.array(chis)
print(f"  chi2 medio = {chis.mean():.1f}  (esperado ~{dof})")
print(f"  chi2/dof   = {chis.mean()/dof:.3f}  (esperado ~1)")
print(f"  fracao > crit = {(chis>stats.chi2.isf(2.7e-3,dof)).mean()*100:.1f}% (esperado 0.27%)")
print()
if abs(chis.mean()/dof-1)>0.2:
    print("  BUG no teste: o nulo nao esta calibrado. Investiga antes de medir poder.")
    print("  Hipótese: su=EPS*y^2 usa y medido (ruidoso) -> chi2 inflado.")
    print("  Correcao: usar u0 (verdadeiro) no peso, nao y medido.")
    print()
    chis2=[]
    for _ in range(300):
        om=1.0/u0 + rng.normal(0,EPS,N)
        y=1.0/om; su=EPS*u0**2      # <-- usa u0 verdadeiro
        w=1.0/su**2; sw=np.sqrt(w/w.max())
        b,*_=np.linalg.lstsq(X*sw[:,None],y*sw,rcond=None)
        chi=float(np.sum(((y-X@b)/su)**2))
        chis2.append(chi)
    chis2=np.array(chis2)
    print(f"  Com su de u0: chi2 medio={chis2.mean():.1f} chi2/dof={chis2.mean()/dof:.3f}")
    print(f"    fracao > crit = {(chis2>stats.chi2.isf(2.7e-3,dof)).mean()*100:.2f}%")
else:
    print("  Nulo OK. O teste e' valido.")
