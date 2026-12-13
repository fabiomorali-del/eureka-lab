import numpy as np
M, A = 1.5, 0.8
def om(r): return np.sqrt(M)/(r**1.5 + A*np.sqrt(M))
r = np.geomspace(3.2, 200.0, 6)
u = 1/om(r)
print("r      :", np.array2string(r, precision=2))
print("Omega  :", np.array2string(om(r), precision=4))
print("u=1/Om :", np.array2string(u, precision=3))
print("sig_u=eps/Om^2 (rel):", np.array2string(om(r)**-2/om(r[0])**-2, precision=3))
print()
print("peso CORRETO  1/sig_u^2 = Om^4/eps^2, rel:", np.array2string((om(r)**4)/(om(r[0])**4), precision=4))
print("peso do meu codigo u^4, rel               :", np.array2string((u**4)/(u[0]**4), precision=4))
print()
print("=> CORRETO concentra em r PEQUENO (Om^4 grande). Meu codigo faz o OPOSTO.")
