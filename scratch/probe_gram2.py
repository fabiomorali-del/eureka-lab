"""A Gram normalizada tem off-diagonal MAXIMO 0.00125 -- e a DIAGONAL tambem
0.00125. Ou seja a matriz e' quase DIAGONAL. Isso muda a historia:
nao ha interferencia forte; as ordens sao quase ORTOGONAIS entre si.
Vamos ver a matriz inteira e o que isso significa.
"""
import numpy as np
M,A,EPS=1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0
def om_kerr(r): return np.sqrt(M)/(r**1.5+A*np.sqrt(M))
ms=list(range(2,12))

def parts(N=1600):
    r=np.geomspace(RMIN,RMAX,N); u0=1.0/om_kerr(r); su=EPS*u0**2
    w=1.0/su**2; X=np.column_stack([r**1.5,np.ones_like(r)])
    P=[]
    for m in ms:
        t=1.0/r**m
        b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t*w))
        P.append(t-X@b)
    return np.array(P), w, N

P,w,N=parts()
# correlacao normalizada por 1/sqrt(e2_m e2_n)
e2=[np.mean((p*w)@p*w)/1 for p in P]     # = w-weighted mean
e2=np.array([float(np.mean(w*p**2)) for p in P])
R=np.zeros((len(ms),len(ms)))
for i in range(len(ms)):
    for j in range(len(ms)):
        R[i,j]=float(np.mean(w*P[i]*P[j]))/np.sqrt(e2[i]*e2[j])

print("="*74)
print("Matriz de CORRELACAO das deformacoes projetadas (1=identicas)")
print("="*74)
print("      "+"".join(f"m={m:<5}" for m in ms[:8]))
for i,m in enumerate(ms[:8]):
    print(f"m={m:<3} "[:-1]+" "+"".join(f"{R[i,j]:+.3f} " for j in range(8)))
print()
off=[R[i,j] for i in range(len(ms)) for j in range(len(ms)) if i!=j]
print(f"  off-diagonal: max|R| = {max(abs(x) for x in off):.4f}")
print(f"  vizinhos (m,m+1): ", [f"{R[i,i+1]:+.3f}" for i in range(len(ms)-1)])
print()
print("  |R| ~ 0.9 -> deformacoes quase identicas (nao separam)")
print("  |R| ~ 0.0 -> ortogonais (separam perfeitamente)")
print("  |R| ~ -0.9 -> anti-correlacionadas (uma cancela a outra)")
