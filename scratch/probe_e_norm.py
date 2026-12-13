"""e esta em unidades de sigma_u, MAS o chi2 nao e' sum(e^2):
e^2 = (1/N) sum d_i^2. chi2 = sum d_i^2 = N*e^2.
Entao lambda = N*e^2 e N95=2((za+zb)/e^2)^2 -- mas e^2 aqui e' MEDIA.
Teste: mede chi2 nulo vs chi2 com deformacao e compara com N*e^2.
"""
import numpy as np
from scipy import stats
M,A,EPS=1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0; REFF=3.4246
def om_kerr(r): return np.sqrt(M)/(r**1.5+A*np.sqrt(M))
def setup(r):
    u0=1.0/om_kerr(r); su=EPS*u0**2; w=1.0/su**2
    X=np.column_stack([r**1.5,np.ones_like(r)]); return u0,su,w,X
N=500; r=np.geomspace(RMIN,RMAX,N); u0,su,w,X=setup(r)
amp=1e-3; m=2
t=amp/r**m
b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t*w))
dev=(t-X@b)/su
e2_mean=float(np.mean(dev**2)); chi2_sys=float(np.sum(dev**2))
print("="*70)
print("e^2 (media) vs chi2 sistematico (soma)")
print("="*70)
print(f"  e^2 medio      = {e2_mean:.4e}")
print(f"  N * e^2        = {N*e2_mean:.4e}")
print(f"  chi2 sistem.   = {chi2_sys:.4e}")
print(f"  razao          = {chi2_sys/(N*e2_mean):.6f}  (deve ser 1)")
print()
print("  chi2_medio observado = dof + chi2_sistematico")
print(f"  = {N-2} + {chi2_sys:.1f} = {N-2+chi2_sys:.1f}")
print(f"  chi2_red = {1+chi2_sys/(N-2):.4f} = 1 + {(chi2_sys/(N-2)):.4f}")
print(f"  e^2 esperado (=chi2_red-1) = {chi2_sys/(N-2):.4f}")
print()
print("="*70)
print("VALIDACAO Monte Carlo: chi2_red medido bate com 1+chi2_sys/dof?")
print("="*70)
rng=np.random.default_rng(5)
for amp_ in (0.0, 1e-4, 1e-3, 3e-3):
    t_=amp_/r**m
    bb=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t_*w))
    sys_=float(np.sum(((t_-X@bb)/su)**2))
    obs=[]
    for _ in range(200):
        om=1.0/(u0+amp_/r**m)+rng.normal(0,EPS,N)
        y=1.0/om
        b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(y*w))
        obs.append(float(np.sum(((y-X@b)/su)**2))/(N-2))
    print(f"  amp={amp_:.0e}: chi2_red med={np.mean(obs):.4f} | "
          f"prev=1+{sys_/(N-2):.4f}={1+sys_/(N-2):.4f}")
