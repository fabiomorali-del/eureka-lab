"""Meu fator analitico esta errado. Mede o coeficiente empirico.
Lei medida: e = C * pi(m) * REFF^(-m). Acha C por minimos quadrados.
"""
import numpy as np
M,A,EPS=1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0; REFF=1.065*RMIN
def om_kerr(r): return np.sqrt(M)/(r**1.5 + A*np.sqrt(M))
def pi_m(m):
    rr=np.geomspace(RMIN,RMAX,400); X=np.column_stack([rr**1.5,np.ones_like(rr)])
    f=1.0/rr**m; w=om_kerr(rr)**4; sw=np.sqrt(w/w.max())
    b,*_=np.linalg.lstsq(X*sw[:,None],f*sw,rcond=None); res=f-X@b
    return float(np.sqrt(np.sum(w*res**2)/np.sum(w*f**2)))
def e_exato(m,amp,N=4000):
    """e = rms do desvio sistematico / sigma_u, SEM ruido."""
    r=np.geomspace(RMIN,RMAX,N)
    u0=1.0/om_kerr(r)
    u=u0+amp/r**m                # deformacao em u
    y=1.0/u; su=EPS*u0**2        # peso no verdadeiro
    X=np.column_stack([r**1.5,np.ones_like(r)])
    w=1.0/su**2; sw=np.sqrt(w/w.max())
    b,*_=np.linalg.lstsq(X*sw[:,None],y*sw,rcond=None)
    dev=(y-X@b)/su
    return float(np.sqrt(np.mean(dev**2)))

print("="*74)
print("Mede e/pi(m) para achar o coeficiente e o expoente em REFF")
print("="*74)
amp=1e-3
print(f"  amp={amp}")
print(f"  {'m':>3}{'pi(m)':>9}{'e medido':>13}{'e/pi':>13}{'REFF^-m':>12}{'C=e/(pi*REFF^-m)':>19}")
for m in range(2,8):
    e=e_exato(m,amp); p=pi_m(m); rm=REFF**(-m)
    print(f"  {m:>3}{p:>9.4f}{e:>13.4e}{e/p:>13.4e}{rm:>12.4e}{e/(p*rm):>19.4e}")
print()
print("  Se C for ~constante, a lei e(m)=C*pi(m)*REFF^-m esta VALIDADA")
print("  e C e' o coeficiente que minha derivacao errou.")
print()
print("="*74)
print("Checa linearidade em amp (deve ser exata: e ~ amp)")
print("="*74)
print(f"  {'amp':>10}{'e(m=2)':>13}{'e/amp':>13}")
for a in (1e-4,3e-4,1e-3,3e-3,1e-2):
    print(f"  {a:>10.1e}{e_exato(2,a):>13.4e}{e_exato(2,a)/a:>13.4e}")
