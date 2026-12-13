"""c e' o expoente do PESO (w=r^-c). O peso "correto" (eficiente) e' c=6,
porque sigma_u ~ r^3 => w=1/sigma_u^2 ~ r^-6.

MAS: para DETECTAR um termo especifico 1/r^m, o peso otimo pode ser outro.
Isso e' a questao do FILTRO CASADO (matched filter): um estimador eficiente
para os parametros (alfa,beta) nao e' necessariamente o mais potente para
detectar um termo FORA do modelo.

Teste: para cada m, varre c e mede e^2 com amp fixo.
   e^2 = (1/N) sum w d^2 / sigma_u^2  -- ATENCAO: o denominador e' SEMPRE o
   sigma_u verdadeiro; c so muda o AJUSTE (que t_sobra), nao a metrica.
"""
import numpy as np
M,A,EPS=1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0; N=1200
def om_kerr(r): return np.sqrt(M)/(r**1.5+A*np.sqrt(M))
r=np.geomspace(RMIN,RMAX,N); u0=1.0/om_kerr(r); su=EPS*u0**2
X=np.column_stack([r**1.5,np.ones_like(r)])

def e2_com_c(m,c,amp=1.0):
    """Ajusta com pesos w=r^-c, mas MEDE o desvio com o sigma_u verdadeiro."""
    w=r**(-float(c))
    t=amp/r**m
    b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t*w))
    d=t-X@b
    return float(np.mean((d/su)**2))

print("="*78)
print("e^2(m,c) normalizado pelo maximo em c -- existe c otimo != 6?")
print("="*78)
cs=[0,2,4,5,6,7,8,10,12,16]
print("  m\\c " + "".join(f"{c:>8}" for c in cs))
for m in (2,3,4,6,8):
    vals=[e2_com_c(m,c) for c in cs]
    mx=max(vals)
    print(f"  {m:>3} " + "".join(f"{v/mx:>8.4f}" for v in vals))

print()
print("="*78)
print("c otimo por m (busca fina)")
print("="*78)
print(f"  {'m':>3}{'c otimo':>10}{'e^2 max':>14}{'e^2 em c=6':>15}{'ganho':>9}")
for m in (2,3,4,5,6,8,10):
    best=(-1,None)
    for c in np.arange(0,20.01,0.25):
        v=e2_com_c(m,c)
        if v>best[0]: best=(v,c)
    v6=e2_com_c(m,6)
    print(f"  {m:>3}{best[1]:>10.2f}{best[0]:>14.4e}{v6:>15.4e}{best[0]/v6:>9.3f}x")
print()
print("  ganho > 1 => o peso eficiente NAO e' o mais potente para detectar")
print("  um termo fora do modelo. Isso e' o filtro casado vs estimador eficiente.")
