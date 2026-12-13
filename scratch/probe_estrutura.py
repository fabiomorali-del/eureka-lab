"""A ESTRUTURA COMPLETA. Nao so vizinhos: a matriz R(m,n) inteira.

Gram assintotica das potencias (peso w=r^-c, medida dlnr):
    G_mn = int_a^b r^-(m+n+c) dlnr = (a^-p - b^-p)/p,  p = m+n+c
    b>>a  =>  G_mn ~ a^-(m+n+c)/(m+n+c)

Fatorando G = D C D com D=diag(a^-m):
    C_mn = a^-c/(m+n+c)        <- MATRIZ DE CAUCHY PURA
Cauchy tem determinante e inversa explicitos. Logo R tambem.

R_mn = G_mn/sqrt(G_mm G_nn) = sqrt[(2m+c)(2n+c)]/(m+n+c)
     = sech( (1/2) ln((2m+c)/(2n+c)) )
"""
import numpy as np
from math import comb

C_W = 6.0

def R_formula(m, n, c=C_W):
    return np.sqrt((2*m+c)*(2*n+c))/(m+n+c)

def gram_exata(ms, a, b, c=C_W, npts=40000):
    """Gram EXATA (integral) das potencias r^-m, peso r^-c, medida dlnr,
    e os residuos da projecao em span{r^1.5, 1}."""
    r = np.geomspace(a, b, npts)
    dln = np.log(b/a)/(npts-1)
    w = r**(-c)*dln
    X = np.column_stack([r**1.5, np.ones_like(r)])
    # projecao ponderada
    A = X.T@(X*w[:,None])
    def proj(m):
        t = r**(-float(m))
        beta = np.linalg.solve(A, X.T@(t*w))
        return t - X@beta
    T = np.column_stack([proj(m) for m in ms])
    Traw = np.column_stack([r**(-float(m)) for m in ms])
    def corr(Mtx):
        G = Mtx.T@(Mtx*w[:,None])
        d = np.sqrt(np.diag(G))
        return G/np.outer(d, d)
    return corr(T), corr(Traw)

print("="*80)
print("1) R(m,n) PARA TODOS OS PARES -- nao so vizinhos")
print("="*80)
ms = list(range(2, 9))
Rp, Rr = gram_exata(ms, 3.2, 200.0)
F = np.array([[R_formula(m,n) for n in ms] for m in ms])
print("  m\\n  " + "".join(f"{n:>9}" for n in ms))
for i, m in enumerate(ms):
    print(f"  {m:>3} " + "".join(f"{Rp[i,j]:>9.5f}" for j in range(len(ms))))
print("\n  formula:")
print("  m\\n  " + "".join(f"{n:>9}" for n in ms))
for i, m in enumerate(ms):
    print(f"  {m:>3} " + "".join(f"{F[i,j]:>9.5f}" for j in range(len(ms))))
print(f"\n  max|projetado - formula| = {np.max(np.abs(Rp-F)):.2e}")
print(f"  max|bruto     - formula| = {np.max(np.abs(Rr-F)):.2e}")
print("\n  A PROJECAO NAO MUDA A CORRELACAO a esta ordem. Estrutura bruta.")

print()
print("="*80)
print("2) A IDENTIDADE sech: R(m,n) = sech( (1/2) ln((2m+c)/(2n+c)) )")
print("="*80)
for m, n in ((2,2),(2,5),(2,8),(4,7),(5,5)):
    R = R_formula(m,n)
    s = 1.0/np.cosh(0.5*np.log((2*m+C_W)/(2*n+C_W)))
    print(f"  m={m} n={n}: R={R:.10f}  sech={s:.10f}  dif={R-s:.2e}")
print("\n  => a correlacao e' um SECH do log-razao. Familia hiperbolica,")
print("     nao algebrica. Longe: R ~ sqrt(2(2m+c))/sqrt(n) -> 0 como n^-1/2.")

print()
print("="*80)
print("3) O DETERMINANTE EM FORMA FECHADA (Cauchy) -- a prova de quantas")
print("   ordens sao de fato independentes")
print("="*80)
def det_formula(ms, c=C_W):
    """det R = prod_{m<n}(m-n)^2 prod_m (2m+c) / prod_{m,n}(m+n+c)."""
    num = 1.0
    for i in range(len(ms)):
        for j in range(i+1, len(ms)):
            num *= (ms[i]-ms[j])**2
    for m in ms:
        num *= (2*m+c)
    den = 1.0
    for m in ms:
        for n in ms:
            den *= (m+n+c)
    return num/den

print(f"  {'ordens':>22}{'det numerico':>16}{'det formula':>16}{'razao':>10}")
for M in (2,3,4,5,6,7):
    ms2 = list(range(2, 2+M))
    Rp2, _ = gram_exata(ms2, 3.2, 200.0)
    dn = np.linalg.det(Rp2); df = det_formula(ms2)
    print(f"  m={ms2[0]}..{ms2[-1]:<2} (M={M})      {dn:>16.6e}{df:>16.6e}{dn/df:>10.5f}")
print("\n  Independencia de a e b (formula nao contem nenhum dos dois):")
for a, b in ((3.2,200.0),(5.0,200.0),(3.2,5000.0),(2.0,1e4)):
    Rp3, _ = gram_exata(list(range(2,7)), a, b)
    print(f"    a={a:<5} b={b:<8} det_num={np.linalg.det(Rp3):>13.6e}"
          f"  formula={det_formula(list(range(2,7))):>13.6e}")

print()
print("="*80)
print("4) POSTO EFETIVO -- quantas ordens o dado separa de verdade")
print("="*80)
ms4 = list(range(2, 12))
Rp4, _ = gram_exata(ms4, 3.2, 200.0)
ev = np.linalg.eigvalsh(Rp4)[::-1]
print(f"  {'i':>3}{'autovalor':>14}{'fracao':>11}{'acum':>10}")
tot = ev.sum()
for i, e in enumerate(ev, 1):
    print(f"  {i:>3}{e:>14.3e}{e/tot:>11.4f}{np.sum(ev[:i])/tot:>10.4f}")
