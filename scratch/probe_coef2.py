"""BUG: sw=sqrt(w/w.max()) normaliza os pesos E a y, mas a estatistica
e=(y-Xb)/su deveria usar su ABSOLUTO. Normalizar cancela amp.
Corrige: nao normalizar (usa w direto), ou normaliza su consistente.
"""
import numpy as np
M,A,EPS=1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0
def om_kerr(r): return np.sqrt(M)/(r**1.5 + A*np.sqrt(M))

def e_exato(m,amp,N=4000):
    r=np.geomspace(RMIN,RMAX,N)
    u0=1.0/om_kerr(r); u=u0+amp/r**m
    y=1.0/u; su=EPS*u0**2
    X=np.column_stack([r**1.5,np.ones_like(r)])
    # WLS com pesos ABSOLUTOS (sem normalizar)
    w=1.0/su**2
    XtWX=X.T@(X*w[:,None]); XtWy=X.T@(y*w)
    b=np.linalg.solve(XtWX,XtWy)
    dev=(y-X@b)/su
    return float(np.sqrt(np.mean(dev**2)))
def pi_m(m):
    rr=np.geomspace(RMIN,RMAX,400); X=np.column_stack([rr**1.5,np.ones_like(rr)])
    f=1.0/rr**m; w=om_kerr(rr)**4      # peso relativo
    b=np.linalg.solve(X.T@(X*w[:,None]), X.T@(f*w))
    res=f-X@b
    return float(np.sqrt(np.sum(w*res**2)/np.sum(w*f**2)))

print("Teste 1: e deve ser LINEAR em amp")
print(f"  {'amp':>10}{'e(m=2)':>13}{'e/amp':>13}")
for a in (1e-4,3e-4,1e-3,3e-3,1e-2):
    e=e_exato(2,a); print(f"  {a:>10.1e}{e:>13.4e}{e/a:>13.4e}")
print()
print("Teste 2: e~pi(m)*REFF^-m com C constante?")
print(f"  {'m':>3}{'pi(m)':>9}{'e':>12}{'e/pi':>12}{'C':>14}")
for m in range(2,8):
    e=e_exato(m,1e-3); p=pi_m(m)
    for REFF in (3.408,):
        print(f"  {m:>3}{p:>9.4f}{e:>12.4e}{e/p:>12.4e}{e/(p*REFF**(-m)):>14.4e}")
