"""A INVARIANTE DE VERDADE: razao dos valores singulares branqueados.

A = sqrt(w) * T  (T = deformacoes projetadas)
A'A = G = Gram. Valores singulares de A = sqrt(autovalores de G).
Estes NAO dependem da parametrizacao.

Hipotese: s_{k+1}/s_k -> constante, independente de span e de n.
E a constante e' (2+sqrt3)?  Porque 2*arccosh(2) = ln(2+sqrt3)*2.
"""
import numpy as np

def prepara(RMIN,RMAX,N,C_W,ms):
    r=np.geomspace(RMIN,RMAX,N); w=r**(-C_W)
    X=np.column_stack([r**1.5,np.ones_like(r)])
    A=X.T@(X*w[:,None])
    T=[]
    for m in ms:
        t=r**(-float(m)); b=np.linalg.solve(A,X.T@(t*w)); T.append(t-X@b)
    T=np.column_stack(T)
    s=np.linalg.svd(np.sqrt(w)[:,None]*T,compute_uv=False)
    return s

print("="*84)
print("razao s_{k+1}/s_k  -- independe de parametrizacao")
print("="*84)
print(f"  {(2+np.sqrt(3)):.6f} = 2+sqrt3   |   (2+sqrt3)^2 = {(2+np.sqrt(3))**2:.4f}")
print()
for rmim,rmax,N in ((3.2,200.0,400),(3.2,200.0,1200),(3.2,50.0,400),(5.0,200.0,800)):
    s=prepara(rmim,rmax,N,6.0,np.arange(2,14))
    rr=s[1:]/s[:-1]
    print(f"  r=[{rmim},{rmax}] N={N}: razoes = " + " ".join(f"{x:.2f}" for x in rr[:9]))
    print(f"      ultimas 4: {' '.join(f'{x:.3f}' for x in rr[-4:])}")

print()
print("="*84)
print("a razao converge? span menor = decaimento mais suave")
print("="*84)
print(f"  {'span (rmax)':>12}{'razao final':>13}{'ln':>9}{'2*arccosh(2)':>14}")
for rmax in (10.0,20.0,50.0,100.0,200.0,500.0):
    s=prepara(3.2,rmax,600,6.0,np.arange(2,16))
    rr=(s[1:]/s[:-1])[-3:]
    print(f"  {rmax:>12.0f}{np.mean(rr):>13.3f}{np.log(np.mean(rr)):>9.4f}"
          f"{2*np.arccosh(2):>14.4f}")
print()
print(f"  2*arccosh(2) = {2*np.arccosh(2):.6f} = ln(2+sqrt3)+ln(2+sqrt3) = {2*np.log(2+np.sqrt(3)):.6f}")
print(f"  exp(2*arccosh(2)) = 2+sqrt3 ao quadrado? {np.exp(2*np.arccosh(2)):.6f} vs {(2+np.sqrt(3))**2:.6f}")

print()
print("="*84)
print("O NUMERO DE ORDENS RESOLVIVEIS (invariante): posto numerico")
print("="*84)
print(f"  {'span':>7}{'n':>4}{'s1/s_n':>13}{'modos s>1e-8 s1':>17}{'modos s>1e-11 s1':>18}{'ln(1e8)/ln(ratio)':>20}")
for rmax in (10.0,20.0,50.0,200.0):
    for n in (8,12,16):
        s=prepara(3.2,rmax,800,6.0,np.arange(2,2+n))
        ratio=np.mean((s[1:]/s[:-1])[-2:])
        m8=int(np.sum(s>1e-8*s[0])); m11=int(np.sum(s>1e-11*s[0]))
        pred=np.log(1e8)/np.log(ratio)+1
        print(f"  {rmax:>7.0f}{n:>4}{s[0]/s[-1]:>13.2e}{m8:>17}{m11:>18}{pred:>20.2f}")
