"""Interpretacao fisica de alpha: o que ele E', em cada forma que usamos.

Nao e' Monte Carlo. E' algebra + conversao de unidades + condicao de horizonte.
"""
import sympy as sp
import numpy as np

r, rs, Q, a, M, G, c = sp.symbols('r r_s Q alpha M G c', positive=True)

print("="*78)
print("1. AS DUAS FORMAS SAO GRANDEZAS DIFERENTES")
print("="*78)
f_exp02 = 1 - rs/r + a*(rs/r)**2
f_exp04 = 1 - rs/r + a/r**3
print("  exp02 (#02, #08): f =", sp.expand(f_exp02), "  -> termo alpha*r_s^2/r^2")
print("  exp04 (#04,#09) : f =", f_exp04, "  -> termo alpha/r^3")
print("  #04 chama a segunda de 'a familia do #02'. NAO E'.")
print()
# conversao
print("  Convertendo: alpha/r^3 = alpha02*r_s^2/r^2  =>  alpha = alpha02*r_s^2*r")
print("  O coeficiente de 1/r^3 TEM DIMENSAO [alpha] = L^3 (se alpha02 adimensional).")
print("  Logo: o mesmo fisico lido nas duas bases da NUMEROS DIFERENTES,")
print("  e o numero de 1/r^3 depende de r_s:")
for rs_v in (3.0, 6.0):
    print(f"    r_s={rs_v}: alpha02=0.0619 -> alpha_1/r3 @r=6: {0.0619*rs_v**2*6:.4f}")
print("  >>> Um 'alpha' sem dizer a BASE e' adimensional-so-no-nome.\n")

print("="*78)
print("2. O QUE alpha E' FISICAMENTE NA BASE 1/r^2")
print("="*78)
print("  Reissner-Nordstrom: f = 1 - r_s/r + Q^2/r^2   (G=c=1, geom. unidades)")
f_rn = 1 - rs/r + Q**2/r**2
ratio = sp.simplify(f_exp02.subs(a, a) - (1 - rs/r)) / (f_rn - (1 - rs/r))
print("  Identificando termo a termo:", sp.simplify(ratio), "= alpha*r_s^2/Q^2")
sol = sp.solve(sp.Eq(a*rs**2, Q**2), Q)
print("  => Q^2 = alpha*r_s^2  =>  Q =", sol)
print()
# Q "em unidades de massa" para alfa selado
alpha_selado = 0.06185823479810308
rs_val = 3.0
Q2 = alpha_selado*rs_val**2
print(f"  Com o alpha SELADO ({alpha_selado:.6f}) e r_s={rs_val} km:")
print(f"    Q^2 = {Q2:.6f} km^2  ->  Q = {np.sqrt(Q2):.6f} km")
print(f"    Q/M = 2Q/r_s = {2*np.sqrt(Q2)/rs_val:.6f}  (razao carga/massa, G=c=1)")
print("  Interpretacao: alpha e' o QUADRADO da razao carga/massa, nao 'uma deformacao'.")
print("  alpha>0 <-> carga (RN-like). alpha<0 <-> Q^2<0: NAO e' RN (e' carga de mare).\n")

print("="*78)
print("3. ONDE DEIXA DE SER REALIDADE: HORIZONTE E EXTREMALIDADE")
print("="*78)
s = sp.symbols('s', positive=True)
# f(r)=0 -> s^2 - s + alpha = 0, s=r/rs
disc = sp.discriminant(s**2 - s + a, s)
print("  f(r)=0 com s=r/r_s:", sp.Eq(s**2 - s + a, 0))
print("  discriminante =", disc)
print("  raizes:", sp.solve(s**2 - s + a, s))
a_ext = sp.solve(sp.Eq(disc, 0), a)[0]
print(f"  extremal em alpha = {a_ext}")
print("  r+ = (r_s/2)(1 + sqrt(1-4*alpha)),  r- = (r_s/2)(1 - sqrt(1-4*alpha))")
print()
print("  Regimes:")
print("    alpha < 0        : 1-4a>1, r- <0  -> um unico horizonte; r+ > r_s")
print("    alpha = 0        : Schwarzschild, r+=r_s")
print("    0 < alpha < 1/4  : dois horizontes, r+ < r_s (RN nao-extremo)")
print("    alpha = 1/4      : EXTREMAL, r+ = r- = r_s/2")
print("    alpha > 1/4      : NENHUM horizonte -> naked singularity")
print()
for av in (-0.03, 0.0, alpha_selado, 0.2, 0.25, 0.30):
    d = 1-4*av
    if d < 0:
        print(f"    alpha={av:>8.5f}: sem horizonte (naked)   r+ nao existe")
    else:
        rp = rs_val*(1+np.sqrt(d))/2; rm = rs_val*(1-np.sqrt(d))/2
        print(f"    alpha={av:>8.5f}: r+={rp:.5f} km  r-={rm:.5f} km  "
              f"{'r+ DENTRO da zona cega [3.12,5.91]' if 3.12<=rp<=5.91 else ''}")

print()
print("="*78)
print("4. O PRIOR DO #02 ESTAVA CORRETO NESTE PONTO")
print("="*78)
print("  O #02 fixou U(-0.03, +0.12) e justificou: alpha<-0.0345 poe r+ > 3.1 km,")
print("  invadindo a zona cega. Conferindo a formula acima:")
for av in (-0.0345, -0.03):
    d=1-4*av; rp=rs_val*(1+np.sqrt(d))/2
    print(f"    alpha={av:+.4f} -> r+ = {rp:.4f} km")
print("  Confere. O prior nao era arbitrario; era a condicao de r+ ficar fora da")
print("  janela de validacao. Isso esta certo e sustenta o #02.")
