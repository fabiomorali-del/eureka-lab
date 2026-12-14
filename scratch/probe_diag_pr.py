"""DIAGNOSTICO: por que PR(span=50,N=600) deu 12.88 e 16.32?

Compara as duas formas da matriz e checa a precisao dos autovalores.
"""
import numpy as np
span, N = 50.0, 600
u = np.linspace(0, span, N)

# forma 1: via x=exp(u)
x = np.exp(u)
R1 = 2*np.sqrt(np.outer(x,x))/(x[:,None]+x[None,:])
# forma 2: via dl (assumidamente identica)
dl = u[:,None]-u[None,:]
R2 = 2.0/np.sqrt(np.exp(dl)+np.exp(-dl))
print("max|R1-R2| =", np.max(np.abs(R1-R2)))
print("R1[0,0], R1[-1,-1] =", R1[0,0], R1[-1,-1])
print("R1[0,-1] =", R1[0,-1], " R2[0,-1] =", R2[0,-1])
print("simetria R1: max|R1-R1.T| =", np.max(np.abs(R1-R1.T)))
print()

for nome, R in (("R1", R1), ("R2", R2)):
    ev = np.linalg.eigvalsh(R)[::-1]
    for thr in (1e-10, 1e-12, 1e-13, 1e-14, 0):
        e = ev[ev > thr] if thr else ev
        pr = (e.sum()**2)/np.sum(e**2)
        print(f"  {nome} thr={thr:>8.0e}: n_eig>thr={len(e):>4}  PR={pr:>9.4f}")
    print(f"  {nome} lambda_max={ev[0]:.4f} lambda_min={ev[-1]:.3e} "
          f"cond={ev[0]/max(ev[-1],1e-300):.2e}")
    print()

print("=> se PR muda com o threshold, a medida NAO esta resolvida.")
print()
print("TESTE ANALITICO (independe de diagonalizar):")
print("  tr(R)=N ; tr(R^2)=sum_ij R_ij^2")
print("  PR = (tr R)^2 / tr(R^2)")
R = R1
t1 = np.trace(R); t2 = np.sum(R*R)
print(f"  tr R   = {t1:.6f}  (N={N})")
print(f"  tr R^2 = {t2:.6e}")
print(f"  PR analitico = {t1**2/t2:.4f}")
print(f"  previsao span/4 = {span/4:.4f}")
