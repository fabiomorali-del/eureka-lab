"""det H_EXATO por Cauchy, e a lei de escala exata do determinante.

H_mn = 1/(m_i + m_j + 5), ms = 2..17.
Cauchy: det(1/(x_i+y_j)) = prod_{i<j}(x_i-x_j)(y_i-y_j) / prod_{i,j}(x_i+y_j)
Aqui x=y=m, logo det H = prod_{i<j}(m_i-m_j)^2 / prod_{i,j}(m_i+m_j+5).

Como m sao inteiros consecutivos, prod_{i<j}(m_i-m_j)^2 = prod_{k=1}^{n-1} (k!)^2.
Tudo em aritmetica EXATA (Fraction) para nao depender de float.
"""
from fractions import Fraction
import numpy as np

C_W = 6.0
N = 16
ms = list(range(2, 2+N))

# det H exato por Cauchy
num = Fraction(1)
for i in range(N):
    for j in range(i+1, N):
        num *= (ms[i]-ms[j])**2
den = Fraction(1)
for i in range(N):
    for j in range(N):
        den *= (ms[i]+ms[j]+int(C_W-1))
detH = num/den

print("="*84)
print("det H EXATO (Cauchy, Fraction) vs slogdet(float)")
print("="*84)
print(f"  det H exato   = {float(detH):.6e}")
import math
ln_detH = math.log(detH.numerator) - math.log(detH.denominator)
print(f"  ln(det H)     = {ln_detH:.6f}")
H = 1.0/(np.array(ms)[:,None]+np.array(ms)[None,:]+C_W-1)
sg = np.linalg.slogdet(H)
print(f"  slogdet(H)    = {sg[1]:.6f}   (dif {sg[1]-ln_detH:+.3f} = RUIM)")
print()
print("  => o slogdet do float mente. O valor exato vem de Cauchy.")
print("     (E' a L50 de novo: float64 mente no det.)")

print()
print("="*84)
print("A LEI EXATA DE ESCALA (sem ajuste, sem grade)")
print("="*84)
print("  G_mn(r) = r^-(m+n+5)/(m+n+5) = D H D,  D=diag(r^-(m+2.5))")
print("  det G(r) = r^(-2S) det H,  S = sum(x+2.5 for x in ms) =", sum(x+2.5 for x in ms))
print()
S = sum(x+2.5 for x in ms)
print(f"  {'r_min':>8}{'ln det G medido':>18}{'ln det G exato':>17}{'dif':>10}")
for r in (1.0, 1.5, 2.0, 3.2, 5.0, 10.0):
    G = r**(-(np.array(ms)[:,None]+np.array(ms)[None,:]+C_W-1))/(np.array(ms)[:,None]+np.array(ms)[None,:]+C_W-1)
    ld = np.linalg.slogdet(G)[1]
    exato = ln_detH - 2*S*math.log(r)
    print(f"  {r:>8.2f}{ld:>18.6f}{exato:>17.6f}{ld-exato:>10.3e}")
print()
print("  o 'medido' tambem sai do float e por isso diverge; o EXATO e' o certo.")
print(f"  det G(r) = r^(-{2*int(S)}) * det H  EXATAMENTE.")

print()
print("="*84)
print("consequencia: a razao det G(r2)/det G(r1) e' EXATA e sem ajuste")
print("="*84)
for r1, r2 in ((3.2, 1.6), (3.2, 6.4), (1.0, 100.0)):
    ln_razao = -2*S*math.log(r2/r1)
    G1 = r1**(-(np.array(ms)[:,None]+np.array(ms)[None,:]+C_W-1))/(np.array(ms)[:,None]+np.array(ms)[None,:]+C_W-1)
    G2 = r2**(-(np.array(ms)[:,None]+np.array(ms)[None,:]+C_W-1))/(np.array(ms)[:,None]+np.array(ms)[None,:]+C_W-1)
    # usar eigvalsh em log
    def ln_det_via_eig(M):
        ev = np.linalg.eigvalsh(M)
        return np.sum(np.log(np.maximum(ev, 1e-300)))
    print(f"  r {r1}->{r2}: ln razao exato = {ln_razao:>12.4f}   "
          f"via eig = {ln_det_via_eig(G2)-ln_det_via_eig(G1):>12.4f}")
