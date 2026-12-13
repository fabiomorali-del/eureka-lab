"""O SINAL ESTA NO HORIZONTE? Parametro de forma do horizonte.

Qualquer f com zero simples em r+ tem, perto de r+:
    f(r) ~ f'(r+)(r-r+) + (1/2)f''(r+)(r-r+)^2
O primeiro coeficiente e' 2*kappa (gravidade de superficie). O SEGUNDO e' o
que distingue as geometrias. Defino o invariante adimensional:

    q = (1/2) * r+ * f''(r+) / f'(r+)

f(r) ~ f'(r+) * [ x + q x^2/r+ ],  x = r - r+

q e' adimensional, depende so de f e r+ -> independente de base de expansao.
"""
import numpy as np
import sympy as sp

r, rs, l = sp.symbols('r r_s l', positive=True)

M = {
 "Hayward":    1 - rs*r**2/(r**3+l**3),
 "Bardeen":    1 - rs*r**2/(r**2+l**2)**sp.Rational(3,2),
 "SimpVisser": 1 - rs/sp.sqrt(r**2+l**2),
 "Exponencial":1 - (rs/r)*sp.exp(-l/r),
 "Schwarz":    1 - rs/r,
}
RS_V, L_V = 3.0, 1.0

print("="*76)
print("1. q = (1/2) r+ f''(r+)/f'(r+)  --  invariante de forma do horizonte")
print("="*76)
print(f"{'geometria':<13}{'r+ (km)':>10}{'f(r+)':>11}{'f(r+) km':>11}{'q':>10}")
print("-"*56)
Q = {}
for n, f in M.items():
    fs = sp.simplify(f.subs({rs: RS_V, l: L_V}))
    rp = None
    try:
        sols = sp.solve(sp.Eq(fs,0), r)
        real = [s for s in sols if s.is_real and float(s) > 1.0]
        rp = float(min(real)) if real else float('nan')
    except Exception:
        rp = float('nan')
    if not np.isfinite(rp):
        print(f"{n:<13}{'nan':>10}")
        continue
    f1 = float(sp.diff(fs,r).subs(r,rp))
    f2 = float(sp.diff(fs,r,2).subs(r,rp))
    q = 0.5*rp*f2/f1
    Q[n] = (rp, f1, f2, q)
    print(f"{n:<13}{rp:>10.4f}{0.0:>11.5f}{f1:>11.4f}{q:>10.4f}")

print("\n  (f(r+) km = f'(r+) e' a gravidade de superficie 2*kappa, em 1/km)")

print("\n" + "="*76)
print("2. q SEPARA as geometrias? (diferenca relativa)")
print("="*76)
nomes = [n for n in M if n in Q]
vals = {n: Q[n][3] for n in nomes}
for i, a in enumerate(nomes):
    for b in nomes[i+1:]:
        d = vals[a]-vals[b]
        rel = abs(d)/max(abs(vals[a]),abs(vals[b]),1e-12)
        print(f"  q({a:<12}) - q({b:<12}) = {d:>+8.4f}   rel = {rel*100:>6.1f}%")
