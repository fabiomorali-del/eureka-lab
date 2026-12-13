"""O 'stealth' de 2.9e-19 e' real ou ruido numerico?
Gram tem condicao 2.6e20 > 1/eps. Suspeito.
Teste correto: NORMALIZA cada t_m para norma unitaria. A Gram vira matriz de
CORRELACAO (diagonal 1, |entrada|<=1). Ai a condicao e' significativa.
"""
import numpy as np
M,A,EPS=1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0
def om_kerr(r): return np.sqrt(M)/(r**1.5+A*np.sqrt(M))
ms=list(range(2,11))

def gram(N, normaliza=True):
    r=np.geomspace(RMIN,RMAX,N); u0=1.0/om_kerr(r); su=EPS*u0**2
    w=1.0/su**2; X=np.column_stack([r**1.5,np.ones_like(r)])
    P=[]
    for m in ms:
        t=1.0/r**m
        b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t*w))
        d=t-X@b
        n=np.sqrt((d*w)@d)
        P.append(d/n if normaliza else d)
    P=np.array(P)
    return (P*w)@P.T/N

print("="*74)
print("Gram NORMALIZADA (correlacao) -- diagonal 1")
print("="*74)
Gn=gram(800)
print("  diagonal:",np.round(np.diag(Gn),10)[:5],"...")
print("  max off-diagonal:",np.max(np.abs(Gn-np.diag(np.diag(Gn)))))
print("  condicao:",f"{np.linalg.cond(Gn):.3e}")
ev=np.linalg.eigvalsh(Gn)
print("  autovalores:",np.array2string(ev,precision=4))
print()
if np.linalg.cond(Gn)<1e12:
    print("  condicao OK -> autovalores sao confiaveis.")
else:
    print("  condicao ALTA -> autovalores pequenos sao RUIDO.")

print()
print("="*74)
print("Teste de ESTABILIDADE: o 'stealth' sobrevive a N e a perturbacao?")
print("="*74)
for N in (400,800,1600,3200):
    G=gram(N); e=np.linalg.eigvalsh(G)
    print(f"  N={N:>5}: menor autovalor = {e[0]:.6e}  condicao={np.linalg.cond(G):.2e}")
print()
print("  Se o menor autovalor muda de ordem de grandeza com N, e' ruido.")
