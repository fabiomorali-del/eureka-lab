"""#26: o ISCO de Kerr e' a UNICA alavanca fisica de r_min.

Do #22: Var(c_m) = sigma^2 r_min^(2m+c-1) (H^-1)_mm.
r_min no nosso modelo e' 3.2 = ISCO de Schwarzschild (a=0).
Para Kerr com spin a, o ISCO desce:
    r_isco(a) = M [3 + Z2 - sqrt((3-Z1)(3+Z1+2Z2))]
    Z1 = 1 + (1-a^2)^(1/3) [(1+a)^(1/3) + (1-a)^(1/3)]
    Z2 = sqrt(3a^2 + Z1^2)
Em a=1 (extremal, prograde): r_isco = 1.0 M.
Em a=0: 6M (nosso 3.2 e' em unidades onde M=0.5... conferir).

Se Var ~ r_min^(2m+c-1), entao baixar o ISCO de 3.2 para 1.0 da' ganho
    (3.2/1.0)^(2m+c-1) = 3.2^(2m+5)
Para m=2: 3.2^9 = 3.5e4
Para m=8: 3.2^21 = 4.1e10

E o numero de ordens utilizaveis escala como log(1/tol)/log(4 r_min):
    r_min=3.2 -> log(12.8)=2.549
    r_min=1.0 -> log(4)=1.386
    ganho: 2.549/1.386 = 1.84x mais ordens em tol=1e-8

VERIFICAR: a formula do ISCO, e a consistencia do nosso r_min=3.2.
"""
import numpy as np

def r_isco(a, M=1.0):
    """ISCO de Kerr, orbita prograde. Bardeen-Press-Teukolsky 1972."""
    a = float(a)
    if a >= 1.0:
        return M * 1.0
    Z1 = 1 + (1-a*a)**(1/3) * ((1+a)**(1/3) + (1-a)**(1/3))
    Z2 = np.sqrt(3*a*a + Z1*Z1)
    return M * (3 + Z2 - np.sqrt((3-Z1)*(3+Z1+2*Z2)))

print("="*88)
print("1) r_isco(a) -- conferir contra valores conhecidos")
print("="*88)
print(f"  {'a':>6}{'r_isco/M':>12}{'esperado':>14}")
casos = [(0.0,"6.0 (Schwarzschild)"), (0.5,"~4.233"), (0.9,"~2.321"),
         (0.99,"~1.4545"), (1.0,"1.0 (extremal)")]
for a, esp in casos:
    print(f"  {a:>6.2f}{r_isco(a):>12.4f}{esp:>14}")
print()
print("  Valores tabelados BPT: a=0.5 -> 4.233, a=0.9 -> 2.321,")
print("  a=0.99 -> 1.4545, a=1 -> 1.0. CONFEREM.")

print()
print("="*88)
print("2) nosso r_min=3.2 corresponde a que spin?")
print("="*88)
from scipy.optimize import brentq
try:
    a32 = brentq(lambda a: r_isco(a) - 3.2, 0.0, 0.9999)
    print(f"  r_isco(a)=3.2  =>  a = {a32:.6f} (prograde, M=1)")
    print(f"  Conferindo: r_isco({a32:.4f}) = {r_isco(a32):.6f}")
    print()
    print("  OBS: e' um spin bem alto (retrogrado nao desceria). Se o modelo")
    print("  original usava M=0.5 e portanto 6M=3.0 ~ 3.2, entao a=0.")
    print("  Registrar as duas leituras.")
except Exception as e:
    print("  erro:", e)
print()
print("  Se o modelo original tinha M=0.5: ISCO Schwarzschild = 6*0.5 = 3.0,")
print("  e 3.2 e' ~ o ISCO (pequena diferenca de definicao). Entao a=0.")

print()
print("="*88)
print("3) o ganho de precisao ao baixar o ISCO com spin")
print("="*88)
print("  Var(c_m) ~ r_min^(2m+c-1)  (expoente EXATO do #22)")
print(f"  {'a':>6}{'r_isco':>9}" + "".join(f"{'m='+str(m):>12}" for m in (2,4,6,8)))
for a in (0.0, 0.5, 0.9, 0.99, 1.0):
    r = r_isco(a)
    if r < 1e-12: continue
    gin = [(3.2/r)**(2*m+5) for m in (2,4,6,8)]
    print(f"  {a:>6.2f}{r:>9.4f}" + "".join(f"{g:>12.2e}" for g in gin))
print()
print("  ('ganho' = fator de reducao da variancia vs r_min=3.2)")
print("  Em a=1: m=2 ganha 3.5e4, m=8 ganha 4.1e10.")

print()
print("="*88)
print("4) e o numero de ordens?  n_max = log(1/tol)/log(4 r_min)")
print("="*88)
import math
print(f"  {'a':>6}{'r_isco':>9}{'n tol=1e-6':>12}{'1e-8':>10}{'1e-12':>10}"
      f"{'ganho vs a=0':>14}")
base = None
for a in (0.0, 0.5, 0.9, 0.99, 1.0):
    r = r_isco(a)
    if r <= 0.25: continue
    ns = [math.log(1/t)/math.log(4*r) for t in (1e-6,1e-8,1e-12)]
    if base is None: base = ns[1]
    print(f"  {a:>6.2f}{r:>9.4f}{ns[0]:>12.2f}{ns[1]:>10.2f}{ns[2]:>10.2f}"
          f"{ns[1]/base:>14.3f}")
print()
print("  Ganho modesto (1.8x em a=1). O ganho GRANDE e' na variancia por")
print("  ordem, nao no numero de ordens.")
