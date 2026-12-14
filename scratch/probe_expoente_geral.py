"""#28: de onde vem o "+1" no expoente limite 10?

HIPOTESE: o expoente limite de Var(k) em r_min e'
    beta_lim = (2m+c-1) + q
onde q = numero de regressores NOS QUAIS a deformacao e' projetada.

Se q=0 (crua, #22): beta = 9. Medido no #27 (q=2): beta -> 10 = 9+1?!?
Opa: q=2 daria 11, nao 10. Entao a hipotese q e' ERRADA -- o ganho e' 1,
nao 2. Testar VARIAS configuracoes para descobrir a regra real.

Configuracoes a testar, todas com deformacao r^-m e base de q regressores
{r^p1..r^pq}:
  A) embaralhar m (deformacao) e a base
  B) medir beta_lim (expoente local em r_min grande, onde converge)
  C) comparar beta_lim com 2m+c-1, 2m+c-1+q, 2m+c, 2m+c+1

Se beta_lim depender so' de m e c, e' lei. Se depender da base, nao e'.

CUIDADO: medir o expoente em r_min GRANDE (onde converge) e no mesmo grid.
"""
import numpy as np, math

EPS = 1e-5
M, A, R0, C_W = 1.5, 0.8, 10.0, 6.0

def build(m, q, rmax=1e4, dens=40.0, rmin=0.0):
    """Modelo: 1/Omega = sum_{j}e_j r^{p_j} + k r^-m, com q regressores base.
    Usa expoentes do projeto: p = [1.5, 0] (q=2). Generaliza."""
    if q == 0: ps = []
    elif q == 1: ps = [1.5]
    elif q == 2: ps = [1.5, 0.0]
    elif q == 3: ps = [1.5, 0.0, -0.5]
    else: raise ValueError
    return ps

def f_model(r, m, q, k=0.013):
    """1/Omega com coeficientes fixos (nao importa o valor, so' a estrutura)."""
    ps = build(m, q)
    tot = np.zeros_like(r)
    coefs = {1.5: 1.0/np.sqrt(M), 0.0: A, -0.5: 0.0}
    for p in ps:
        tot += coefs[p]*r**p
    tot += k*A*R0**m * r**(-m)
    return tot

def var_k_proj(rmin, m, q, rmax=1e4, k=0.013, dens=40.0):
    """Var do coeficiente de r^-m estimado JUNTO com os q regressores."""
    N = max(30, int(dens*math.log(rmax/rmin)))
    r = np.geomspace(rmin, rmax, N)
    u = f_model(r, m, q, k)
    # sigma_u = EPS/Omega^2 e Omega ~ 1/u => sigma_u = EPS*u^2
    su = EPS*u**2
    W = 1.0/su**2
    ps = build(m, q)
    cols = [r**p for p in ps] + [r**(-m)]
    X = np.column_stack(cols)
    cov = np.linalg.inv(X.T @ (X*W[:,None]))
    return float(cov[-1,-1])

def expoente_local(rmin1, rmin2, m, q, rmax=1e4):
    v1 = var_k_proj(rmin1, m, q, rmax)
    v2 = var_k_proj(rmin2, m, q, rmax)
    return math.log(v2/v1)/math.log(rmin2/rmin1)

print("="*94)
print("1) o expoente CONVERGE para que, quando r_min e' grande?")
print("    (2m+c-1 com c=6 e' 2m+5)")
print("="*94)
print(f"  {'m':>2}{'q':>2}{'2m+c-1':>9}", end="")
for faixa in ((100,200),(200,400),(400,800),(800,1600)):
    print(f"{f'{faixa[0]}-{faixa[1]}':>16}", end="")
print()
for m in (2,3,4):
    for q in (0,1,2):
        print(f"  {m:>2}{q:>2}{2*m+5:>9}", end="")
        for (a,b) in ((100,200),(200,400),(400,800),(800,1600)):
            e = expoente_local(a,b,m,q)
            print(f"{e:>16.4f}", end="")
        print()
print()
print("  Se converge para 2m+5+q => dependencia na base. Para 2m+5+1 => +1 fixo.")

print()
print("="*94)
print("2) teste de hipoteses: qual formula bate com o limite medido?")
print("="*94)
print(f"  {'m':>2}{'q':>2}{'beta_lim':>11}{'2m+5':>8}{'2m+5+q':>9}"
      f"{'2m+6':>8}{'2m+5+2q?':>11}{'melhor':>9}")
res=[]
for m in (2,3,4,5):
    for q in (0,1,2):
        b = expoente_local(800,1600,m,q)
        cand = {"2m+5": 2*m+5, "2m+5+q": 2*m+5+q, "2m+6": 2*m+6}
        melhor = min(cand, key=lambda k: abs(cand[k]-b))
        err = min(abs(v-b) for v in cand.values())
        print(f"  {m:>2}{q:>2}{b:>11.4f}{2*m+5:>8}{2*m+5+q:>9}"
              f"{2*m+6:>8}{2*m+5+2*q:>11}{melhor:>9}")
        res.append({"m":m,"q":q,"beta_lim":b,"melhor":melhor,"err":err})
print()
print("  Se 'melhor' for o mesmo em todas as linhas, achamos a lei.")
