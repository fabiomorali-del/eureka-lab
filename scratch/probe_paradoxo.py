"""PARADOXO: adicionar dados NUNCA reduz a informacao de Fisher (teorema).
Mas eu medi que e^2 CAI quando adiciono pontos em r grande. Contradica?

I(A) = ||M_w f||^2_w = informacao de Fisher sobre a amplitude A.
Fórmula de posto-1 exata ao adicionar um ponto:
   I_novo = I_velho + w*(f_n - x_n'b)^2/(1 + w*x_n'(X'WX)^-1 x_n)  >= I_velho
Entao I cresce SEMPRE. Se e^2 cai, e' porque e^2 = I/(N sigma^2) -- MEDIA.
O teste usa z = e^2 sqrt(N/2) = I/(sigma^2 sqrt(2N)). Nao e' monotonico!
"""
import numpy as np
M,A,EPS = 1.5,0.8,1e-5
def om(r): return np.sqrt(M)/(r**1.5 + A*np.sqrt(M))
def wts(r): return om(r)**4          # 1/sigma_u^2 (x1/eps^2)

def I_info(r, m=2):
    """Informacao de Fisher sobre A: ||M_w f||^2_w (SOMA, nao media)."""
    X = np.column_stack([r**1.5, np.ones_like(r)])
    f = 1.0/r**m
    w = wts(r)
    sw = np.sqrt(w/w.max())
    b,*_ = np.linalg.lstsq(X*sw[:,None], f*sw, rcond=None)
    res = f - X@b
    return float(np.sum(w*res**2))

RMIN = 3.2
print("="*78)
print("Adicionar pontos SEMPRE aumenta I. Mas z = I/(sigma^2 sqrt(2N)) NAO.")
print("="*78)
print(f"  {'r_max':>7}{'N':>7}{'I_total':>14}{'e^2=I/(N s^2)':>16}{'z=I/(s^2 sqrt2N)':>18}")
t = np.linspace(0,1,1)
prev = None
for rmax in (4.5,6,8,10,15,20,30,50,100,200,400,800,1600):
    N = 120
    r = RMIN + (rmax-RMIN)*np.linspace(0,1,N)**6
    I = I_info(r)
    e2 = I/(N*EPS**2)
    z = I/(EPS**2*np.sqrt(2*N))
    growth = "" if prev is None else f" I x{I/prev:.3f}"
    print(f"  {rmax:>7.1f}{N:>7}{I:>14.6e}{e2:>16.1f}{z:>18.6e}{growth}")
    prev = I
print()
print("  I cresce? Se sim, o teorema vale e e^2 cai so porque divide por N.")

print()
print("="*78)
print("N OTIMO com faixa FIXA: z = I(N)/(s^2 sqrt(2N)) tem maximo?")
print("="*78)
print(f"  {'N':>6}{'I_total':>14}{'e^2':>12}{'z':>16}")
zs=[]
for N in (20,40,60,120,240,480,960,1920,3840,7680):
    r = RMIN + (200.0-RMIN)*np.linspace(0,1,N)**6
    I = I_info(r); z = I/(EPS**2*np.sqrt(2*N))
    zs.append((N,z,I))
    print(f"  {N:>6}{I:>14.6e}{I/(N*EPS**2):>12.1f}{z:>16.6e}")
best = max(zs,key=lambda x:x[1])
print(f"\n  z MAXIMO em N={best[0]}. Adicionar pontos alem disso PIORA.")
print("  I cresceu monotonico? ", all(zs[i][2]<=zs[i+1][2] for i in range(len(zs)-1)))
