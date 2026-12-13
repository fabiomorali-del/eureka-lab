import sympy as sp

r, l, RS = sp.symbols('r l RS', positive=True)
x = sp.symbols('x', positive=True)   # x = 1/r

def serie(expr, n=7):
    return sp.series(expr.subs(r, 1/x), x, 0, n).removeO().expand()

casos = {
 "Hayward":    1 - RS*r**2/(r**3+l**3),
 "Bardeen":    1 - RS*r**2/(r**2+l**2)**sp.Rational(3,2),
 "SimpVisser": 1 - RS/sp.sqrt(r**2+l**2),
 "Exponencial":1 - (RS/r)*sp.exp(-l/r),
 "Schwarz":    1 - RS/r,
}
print("Coeficientes de f(r) = 1 + c1/r + c2/r^2 + c3/r^3 + c4/r^4 + c5/r^5 + c6/r^6")
print(f"{'fisica':<12}{'c1':>12}{'c2':>8}{'c3':>10}{'c4':>10}{'c5':>10}{'c6':>12}")
print("-"*76)
for nome,f in casos.items():
    s = serie(f)
    p = sp.Poly(s, x)
    coefs=[]
    for k in range(1,7):
        c = p.coeff_monomial(x**k)
        coefs.append(sp.simplify(c) if c!=0 else 0)
    linha = f"{nome:<12}"
    for k,c in enumerate(coefs,1):
        if c==0: linha += f"{'0':>8}" if k!=1 else f"{'0':>12}"
        else:
            cs = str(sp.nsimplify(c))
            linha += f"{cs[:11]:>12}" if k==1 else f"{cs[:9]:>10}"[:10].rjust(10)
    print(linha)

print("\n=== coeficientes NUMERICOS (l=1, RS=3) e residuo esperado ===")
print("Familia 2p ajusta c1 (r_s) e c3 (alpha). Erro residual = termos c2, c4, c5, c6...")
for nome,f in casos.items():
    s = serie(f).subs({l:1.0, RS:3.0})
    p = sp.Poly(sp.expand(s), x)
    c = {k: float(p.coeff_monomial(x**k)) for k in range(1,8)}
    # familia 2p aceita c1 e c3. Falta c2, c4, c5...
    falta = [k for k in range(1,8) if k not in (1,3) and abs(c[k])>1e-12]
    print(f"  {nome:<12} c1={c[1]:+.4f} c2={c[2]:+.4f} c3={c[3]:+.4f} c4={c[4]:+.4f} c5={c[5]:+.4f} c6={c[6]:+.4f}")
    print(f"  {'':12} -> 1o termo AUSENTE da familia 2p: 1/r^{falta[0]} com coef {c[falta[0]]:+.4f}")
