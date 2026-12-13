"""A INTERFERENCIA ENTRE ORDENS DEPENDE DO DESENHO?

O #15 derivou R(m,m+1) = sqrt(1-1/(2m+7)^2) assumindo densidade uniforme em
log r. Se R depende do desenho, a ambiguidade de m do #09 e' do desenho.

densidade: n(r) dr ~ r^-(q+1) dr     q=1 => uniforme em log r (= #15)
"""
import numpy as np
np.seterr(all='ignore')
M, A = 1.5, 0.8
RMIN, RMAX = 3.2, 200.0

def om(r):
    return np.sqrt(M)/(r**1.5 + A*np.sqrt(M))

def amostra(q, N=4000):
    if abs(q) < 1e-9:
        return np.geomspace(RMIN, RMAX, N)
    lo, hi = RMIN**(-q), RMAX**(-q)
    u = (np.arange(N)+0.5)/N
    return (lo + u*(hi-lo))**(-1.0/q)

def resid(m, r, w, X):
    t = 1.0/r**m
    b = np.linalg.solve(X.T@(X*w[:,None]), X.T@(t*w))
    d = t - X@b
    n = np.sqrt(abs(np.mean(w*d**2)))
    return d/n

def R_of(m, q, N=4000):
    r = amostra(q, N)
    u0 = om(r); su = 1e-5*u0**2
    w = 1.0/su**2
    X = np.column_stack([r**1.5, np.ones_like(r)])
    d1 = resid(m, r, w, X); d2 = resid(m+1, r, w, X)
    return float(np.mean(w*d1*d2))

print("R(m,m+1) em funcao do DESENHO q  [q=1 => uniforme em log r, o do #15]")
print(f"{'q':>5}" + "".join(f"{'m='+str(m):>9}" for m in range(2,9)))
print("-"*68)
best = {}
for q in (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0):
    linha = f"{q:>5.1f}"
    for m in range(2,9):
        v = R_of(m, q)
        linha += f"{v:>9.4f}"
        if m not in best or v < best[m][0]: best[m] = (v, q)
    print(linha)

print("\nMINIMO por ordem (desenho otimo, sem penalizar custo de pontos):")
for m in range(2,9):
    v,q = best[m]
    print(f"  m={m}: R_min={v:.4f} em q={q:.1f}  (q=1: {R_of(m,1.0):.4f})")

print("\n=== validacao da formula do #15 ===")
print(f"{'m':>3}{'formula #15':>14}{'q=1 medido':>13}{'acordo':>9}")
for m in range(2,9):
    f15 = np.sqrt(1-1/(2*m+7)**2)
    med = R_of(m, 1.0)
    print(f"{m:>3}{f15:>14.4f}{med:>13.4f}{abs(f15-med)/f15*100:>8.2f}%")

print("\n=== o desenho quebra a interferencia? ===")
print("Se R_max(q) < R(q=1), entao a ambiguidade pode ser comprada com")
print("redistribuicao de pontos a custo total FIXO -- sem mais pontos.")
for m in (5,6,7,8):
    r1 = R_of(m,1.0); rm,q = best[m]
    print(f"  m={m}: R(q=1)={r1:.4f} -> R(otimo)={rm:.4f} (q={q})"
          f" | 1-R cai de {1-r1:.4f} a {1-rm:.4f}")
