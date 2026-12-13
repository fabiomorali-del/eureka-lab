"""A INTERFERENCIA ENTRE ORDENS DEPENDE DO DESENHO? (v2 -- bug do peso corrigido)

BUG da v1: usei u0 = omega(r) quando o #15 usa u0 = 1/omega(r).
O peso w = 1/sigma_u^2 saiu errado por omega^4, e R(m=2) deu 0.7156 contra
0.9959 do #15. Corrigido abaixo; primeiro VALIDO contra a formula do #15.

desenho: densidade n(r) dr ~ r^-(q+1) dr     q=1 -> uniforme em log r
"""
import numpy as np
np.seterr(all='ignore')
MOM, ASPIN, EPS = 1.5, 0.8, 1e-5
RMIN, RMAX = 3.2, 200.0

def om_kerr(r):
    return np.sqrt(MOM)/(r**1.5 + ASPIN*np.sqrt(MOM))

def amostra(q, N):
    if abs(q) < 1e-12:
        return np.geomspace(RMIN, RMAX, N)
    lo, hi = RMIN**(-q), RMAX**(-q)
    u = (np.arange(N)+0.5)/N
    return (lo + u*(hi-lo))**(-1.0/q)

def resid(m, r, w, X):
    t = 1.0/r**m
    b = np.linalg.solve(X.T@(X*w[:,None]), X.T@(t*w))
    d = t - X@b
    return d/np.sqrt(abs(np.mean(w*d**2)))

def R_of(m, q, N=20000):
    r = amostra(q, N)
    u0 = 1.0/om_kerr(r)              # <-- CORRIGIDO
    su = EPS*u0**2
    w = 1.0/su**2
    X = np.column_stack([r**1.5, np.ones_like(r)])
    return float(np.mean(w*resid(m,r,w,X)*resid(m+1,r,w,X)))

def R15(m):
    return float(np.sqrt(1-1/(2*m+7)**2))

print("=== VALIDACAO contra o #15 (q=1, o desenho dele) ===")
print(f"{'m':>3}{'R medido':>12}{'R #15':>10}{'dif':>11}")
print("-"*36)
for m in range(2,9):
    a,b = R_of(m,1.0), R15(m)
    print(f"{m:>3}{a:>12.6f}{b:>10.6f}{a-b:>11.2e}")
print("  (se bate, o setup esta correto e posso varrer o desenho)")

print("\n=== R(m,m+1) vs DESENHO q ===")
print(f"{'q':>5}" + "".join(f"{'m='+str(m):>9}" for m in range(2,9)))
print("-"*68)
best = {}
for q in (0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0):
    linha = f"{q:>5.2f}"
    for m in range(2,9):
        v = R_of(m,q)
        linha += f"{v:>9.4f}"
        if m not in best or v < best[m][0]: best[m]=(v,q)
    print(linha)

print("\n=== MINIMO por ordem (desenho otimo em q) ===")
print(f"{'m':>3}{'R(q=1)':>10}{'R_min':>9}{'q_opt':>7}{'1-R(q=1)':>11}{'1-R_min':>11}{'ganho':>9}")
print("-"*62)
for m in range(2,9):
    r1 = R_of(m,1.0); rm,qopt = best[m]
    g = (1-r1)/(1-rm) if (1-rm)>1e-15 else np.nan
    print(f"{m:>3}{r1:>10.5f}{rm:>9.5f}{qopt:>7.2f}{1-r1:>11.2e}{1-rm:>11.2e}{g:>9.3f}x")

print("\n>>> Se 'ganho' ~ 1, o desenho NAO compra separacao: a ambiguidade")
print("    de ordem do #09 e' estrutural, nao artefato de amostragem.")
