"""#28f: a formula com p LOCAL de u prediz a deriva?

DESCOBERTA CRITICA: o sweep do #28 mede o MESMO objeto que o #27. Verificar
9.70 contra o #27 com ele mesmo e' CIRCULAR. O que e' verificacao real e'
o caso PURO (W = r^-a exata), onde ha' forma fechada:

    Var = 1/ int_{rmin}^inf r^{-(a+2m)} dr = (a+2m-1) rmin^{a+2m-1}

Testar se a formula local
    beta(r) = 2*c*p_local(r) + 2*m - 1
prediz a deriva medida no projeto. Se predisser, a formula e' certa e o
9.70 e' p_local < p_max (a constante achata u em r moderado).
"""
import math
import numpy as np

EPS = 1e-5
def u_de(r, m, k0=1e-3):
    return r**1.5 + 0.8 + k0*r**(-m)

def p_local(r, m):
    """expoente local d ln u / d ln r"""
    h = 1e-6
    return (math.log(u_de(r*(1+h), m)) - math.log(u_de(r*(1-h), m)))/(2*h)

def var_modelo(rmin, m, c=2.0, rmax=1e5, N=6000, proj=True, k0=1e-3):
    r = np.geomspace(rmin, rmax, N)
    u = u_de(r, m, k0)
    lu = np.log(u); lW = -2*c*lu; lW = lW - lW[-1]
    W = np.exp(lW)
    cols = ([r**1.5, np.ones_like(r)] if proj else []) + [r**(-m)]
    X = np.column_stack(cols)
    return float(np.linalg.inv(X.T@(X*W[:,None]))[-1,-1])

print("="*88)
print("1) CASO PURO: a forma fechada bate com a medicao numerica?")
print("="*88)
def var_puro(rmin, a, m, rmax=1e7, N=20000):
    r = np.geomspace(rmin, rmax, N)
    return 1.0/np.trapezoid(r**(-a)*r**(-2*m), r)
def var_puro_fechada(rmin, a, m):
    P = a+2*m
    return (P-1)/rmin**(1-P)      # rmax->inf
print(f"  {'a':>4}{'m':>3}{'P-1':>6}{'numerico':>16}{'fechado':>16}{'razao':>10}")
for a in (3.0, 6.0, 7.0):
    for m in (2, 3):
        vn = var_puro(1e3, a, m)
        vf = var_puro_fechada(1e3, a, m)
        print(f"  {a:>4.0f}{m:>3}{a+2*m-1:>6.0f}{vn:>16.6e}{vf:>16.6e}"
              f"{vn/vf:>10.6f}")
print()
print("  Razao ~1.000000 => Var = (2c p + 2m - 1) rmin^(2c p+2m-1) EXATO")
print("  (rmax->inf; com rmax finito ha' correcao de janela)")

print()
print("="*88)
print("2) a formula LOCAL prediz a deriva do projeto?")
print("="*88)
print("  beta_predito(r) = 2c p_local(r) + 2m - 1")
print(f"  {'m':>3}{'r':>8}{'p_local':>10}{'beta_pred':>11}"
      f"{'beta_medido':>13}{'erro':>8}")
M_ = 2
# beta medido em janelas
def beta_jan(lo, hi, m):
    return math.log(var_modelo(hi,m)/var_modelo(lo,m))/math.log(hi/lo)
for lo, hi in ((1e1,1e2),(1e2,1e3),(1e3,1e4)):
    rm = math.sqrt(lo*hi)
    pl = p_local(rm, M_)
    bp = 2*2*pl + 2*M_ - 1
    bm = beta_jan(lo,hi,M_)
    print(f"  {M_:>3}{f'{lo:.0e}-{hi:.0e}':>8}{pl:>10.4f}{bp:>11.4f}"
          f"{bm:>13.4f}{bm-bp:>8.4f}")
print()
print("  p_local de u = r^1.5+0.8: se p_local=1.5 puro daria 9.0.")
print("  Se p_local > 1.5 em algum r, beta > 9 -- e' o que explicaria 9.70.")

print()
print("="*88)
print("3) onde p_local excede 1.5?")
print("="*88)
print(f"  {'r':>10}{'p_local':>10}")
for r in (1,2,3,5,10,30,100,1000):
    print(f"  {r:>10.0f}{p_local(float(r), M_):>10.4f}")
print()
print("  ATENCAO: r^1.5 domina para r grande => p_local -> 1.5.")
print("  Para r pequeno, a constante domina => p_local -> 0.")
print("  p_local NUNCA excede 1.5 no maximo de duas potencias...")
print("  exceto se o termo k0 r^-m (negativo) reduz u e aumenta p_local.")

print()
print("="*88)
print("4) honestidade: o '9.70' do #27 e o deste #28 sao o MESMO numero?")
print("="*88)
v27 = 9.7041
a = math.log(var_modelo(1e4,2)/var_modelo(1e3,2))/math.log(10)
b = math.log(var_modelo(1e4,2,N=4000)/var_modelo(1e3,2,N=4000))/math.log(10)
print(f"  #27 reportou        : {v27}")
print(f"  este probe (N=6000) : {a:.4f}")
print(f"  este probe (N=4000) : {b:.4f}")
print()
print("  Se sao o mesmo numero, o #28 NAO validou nada -- so' recalculou.")
print("  A unica validacao independente e' o caso PURO (secao 1).")
