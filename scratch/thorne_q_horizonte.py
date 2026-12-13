"""INVARIANTE DE FORMA DO HORIZONTE -- numerico, sem sympy.

    q = (1/2) r+ f''(r+) / f'(r+)

Perto do horizonte:  f(r) ~ f'(r+)(r-r+) [ 1 + q (r-r+)/r+ + ... ]

q e' adimensional, definido SO no horizonte, e NAO depende de expansao
em 1/r. Teste: a geometria pode ser classificada por q sem ajustar base?
"""
import numpy as np
from scipy.optimize import brentq
np.seterr(all='ignore')
RS = 3.0
L = 1.0

F = {
 "Schwarzschild": lambda r: 1 - RS/r,
 "Hayward":       lambda r: 1 - RS*r**2/(r**3+L**3),
 "Bardeen":       lambda r: 1 - RS*r**2/(r**2+L**2)**1.5,
 "SimpVisser":    lambda r: 1 - RS/np.sqrt(r**2+L**2),
 "Exponencial":   lambda r: 1 - (RS/r)*np.exp(-L/r),
}

def acha_rp(f):
    a, b = RS*0.05, RS*3.0
    fa, fb = f(a), f(b)
    if fa*fb > 0: return np.nan
    return brentq(f, a, b, xtol=1e-14, rtol=1e-15)

def deriv(f, x, h=None):
    h = h or max(1e-7, abs(x)*1e-7)
    return (f(x+h)-f(x-h))/(2*h)

def deriv2(f, x, h=None):
    h = h or max(1e-6, abs(x)*1e-6)
    return (f(x+h)-2*f(x)+f(x-h))/h**2

print("="*80)
print("INVARIANTE DE FORMA DO HORIZONTE  q = (1/2) r+ f''(r+)/f'(r+)")
print("="*80)
print(f"{'geometria':<15}{'r+':>9}{'2kappa=f(r+)':>14}{'q':>10}{'q_normalizado':>15}")
print("-"*64)
Q = {}
for n, f in F.items():
    rp = acha_rp(f)
    if not np.isfinite(rp):
        print(f"{n:<15}{'sem r+':>9}")
        continue
    f1 = deriv(f, rp); f2 = deriv2(f, rp)
    q = 0.5*rp*f2/f1
    Q[n] = (rp, f1, q)
    print(f"{n:<15}{rp:>9.5f}{f1:>14.5f}{q:>10.4f}{q/(q if n=='Schwarzschild' else 1):>15.4f}")

print("\n" + "="*80)
print("q SEPARA? Cada geometria tem q distinto?")
print("="*80)
ks = list(Q)
for i,a in enumerate(ks):
    for b in ks[i+1:]:
        qa, qb = Q[a][2], Q[b][2]
        d = abs(qa-qb)
        rel = d/max(abs(qa),abs(qb),1e-12)
        flag = "DISTINGUIVEL" if rel>0.05 else "colapsados"
        print(f"  q({a:<14}) - q({b:<14}) = {d:>7.4f}  rel={rel*100:>6.2f}%  {flag}")

print("\n" + "="*80)
print("O TESTE DECISIVO: q vs parametro l (q muda com l, ou e' universal?)")
print("="*80)
print(f"{'l':>6}" + "".join(f"{n[:9]:>11}" for n in ("Hayward","Bardeen","SimpViss","Expon")))
print("-"*50)
for lv in (0.3, 0.5, 1.0, 2.0, 4.0):
    FF = {
     "Hayward":  lambda r, lv=lv: 1 - RS*r**2/(r**3+lv**3),
     "Bardeen":  lambda r, lv=lv: 1 - RS*r**2/(r**2+lv**2)**1.5,
     "SimpViss": lambda r, lv=lv: 1 - RS/np.sqrt(r**2+lv**2),
     "Expon":    lambda r, lv=lv: 1 - (RS/r)*np.exp(-lv/r),
    }
    linha = f"{lv:>6.1f}"
    for n,f in FF.items():
        rp = acha_rp(f)
        if not np.isfinite(rp): linha += f"{'--':>11}"; continue
        q = 0.5*rp*deriv2(f,rp)/deriv(f,rp)
        linha += f"{q:>11.4f}"
    print(linha)

print("\n>>> Se q varia com l, ele carrega a informacao do parametro de escala")
print("    numa UNICA leitura no horizonte -- sem ajuste de base.")
