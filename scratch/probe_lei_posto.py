"""A LEI DO POSTO: quantas ordens o dado REALMENTE separa?

posto = numero de valores singulares acima de limiar*sigma_1
       do problema branqueado A = sqrt(w)*proj(1/r^m)

Achado: saturado em 7 (limiar 1e-8), independente de n.
Depende da razao r_max/r_min.
"""
import numpy as np

def posto_ratio(rmin,rmax,C_W=6.0,ms=None,limiar=1e-8,N=1000,base_pow=1.5):
    ms=np.arange(2,2+20) if ms is None else ms
    r=np.geomspace(rmin,rmax,N); w=r**(-C_W)
    X=np.column_stack([r**base_pow,np.ones_like(r)])
    A=X.T@(X*w[:,None])
    T=[]
    for m in ms:
        t=r**(-float(m)); b=np.linalg.solve(A,X.T@(t*w)); T.append(t-X@b)
    T=np.column_stack(T); s=np.linalg.svd(np.sqrt(w)[:,None]*T,compute_uv=False)
    return int(np.sum(s>limiar*s[0])), s

print("="*84)
print("posto vs razao de escalas r_max/r_min")
print("="*84)
print(f"  {'r_min':>7}{'r_max':>9}{'razao':>10}{'ln razao':>10}{'posto':>8}{'posto/ln':>10}")
d=[]
for rmin in (1.0,1.5,2.0,2.5,3.2,5.0):
    for rmax in (30.0,100.0,300.0,1000.0):
        ratio=rmax/rmin
        p,s=posto_ratio(rmin,rmax)
        d.append((ratio,p))
        print(f"  {rmin:>7.1f}{rmax:>9.0f}{ratio:>10.1f}{np.log(ratio):>10.3f}{p:>8}"
              f"{p/np.log(ratio):>10.3f}")

print()
print("="*84)
print("ajuste: posto = a + b*ln(razao)?")
print("="*84)
X=np.array([np.log(x[0]) for x in d]); Y=np.array([x[1] for x in d])
A=np.column_stack([np.ones_like(X),X])
co,*_=np.linalg.lstsq(A,Y,rcond=None); res=Y-A@co
print(f"  posto = {co[0]:.3f} + {co[1]:.3f} ln(razao)   R^2={1-np.sum(res**2)/np.sum((Y-Y.mean())**2):.4f}")
print(f"  residuo max = {np.max(np.abs(res)):.2f}")
print()
print("  previsao para o nosso caso (razao=62.5):",
      f"{co[0]+co[1]*np.log(62.5):.2f}")
print("  medido: 7")

print()
print("="*84)
print("o que RAZAO quer dizer fisicamente")
print("="*84)
print("  r_max/r_min e' a faixa de raios observada. Para separar mais ordens")
print("  precisa de mais decades de raio -- mas a razao entrou LOG.")
print(f"  {'razao':>9}{'licoes':>9}{'posto':>8}{'ganho/posto':>13}")
prev=None
for razao in (10,30,100,300,1000,3000,10000):
    p,_=posto_ratio(1.0,1.0*razao)
    g=(razao/prev) if prev else float('nan')
    print(f"  {razao:>9}{razao:>9}{p:>8}{g:>13.1f}x")
    prev=razao
print()
print("  Cada posto adicional custa MULTIPLICAR a razao de raios por ~e^(1/b).")
