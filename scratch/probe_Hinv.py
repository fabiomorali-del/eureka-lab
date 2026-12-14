"""H^-1 em FORMA FECHADA. Se verdade, o estimador otimo nao precisa de inversao.

H_mn = 1/(m+n+c-1), m,n = m0..m0+N-1 (inteiros consecutivos) => Cauchy.
Cauchy com x_i+y_j tem inversa com a estrutura

    (C^-1)_ij = (x_j + y_i) * u_i * v_j

(teste: o inverso tem essa forma fatorada). Se sim, u e v saem de C C^-1 = I.

Para x_i = y_i = m_i consecutivos, os produtos viram fatoriais/gamma:
    prod_{k != i} (m_i + m_k + c - 1)  =>  (m_i + m0 + c-1)_{i} * (m_i+m0+c)_{N-1-i}
"""
import numpy as np
from fractions import Fraction

C_W = 6.0
m0, N = 2, 10
ms = np.arange(m0, m0+N, dtype=float)
e = ms[:,None] + ms[None,:] + C_W - 1
H = 1.0/e
Hi = np.linalg.inv(H)

print("="*84)
print("1) o inverso tem a forma (C^-1)_ij = (x_j + y_i) * u_i * v_j ?")
print("="*84)
# se sim, entao log|Hi_ij| - log|x_j+y_i| e' separavel: u_i + v_j
X = ms[:,None] + ms[None,:] + C_W - 1
ratio = Hi / X
# checar separabilidade por SVD de posto 1
U,S,Vt = np.linalg.svd(ratio)
print(f"  valores singulares de Hi_ij/(x_j+y_i):")
for k,v in enumerate(S[:5]):
    print(f"    S[{k}] = {v:>14.8e}   S/S0 = {v/S[0]:.3e}")
print(f"  posto efetivo (S>1e-12 S0) = {int(np.sum(S>1e-12*S[0]))} de {len(S)}")
print("  => se posto 1, a forma fatorada u_i*v_j esta' CONFIRMADA")

print()
print("="*84)
print("2) forma fechada de u e v (com fatorial/gamma)")
print("="*84)
# hipotese classica: (C^-1)_ij = (x_j+y_i) * A_i * B_j com
#   A_i = 1/( prod_{k!=i}(x_k - x_i) ... ) -- para x=y=m consecutivos
from math import prod, factorial
def A_teo(i, ms, c):
    """1/(prod_{k!=i}(m_k - m_i)) * 1/prod_k(m_k + m_i + c-1) * ... tentativa"""
    return 1.0

# Derivar de C C^-1 = I diretamente: assumir Hi_ij = (x_j+y_i) u_i v_j
# e resolver. Se SVD posto 1, u*v = U[:,0]*S0*Vt[0,:] ate escala.
u_raw = U[:,0]*np.sqrt(S[0]); v_raw = Vt[0,:]*np.sqrt(S[0])
# normalizar: u_i v_j = ratio_ij
print(f"  {'i':>3}{'m':>5}{'u_i':>16}{'v_i':>16}{'u_i/v_i':>12}")
for i in range(min(6,N)):
    print(f"  {i:>3}{ms[i]:>5.0f}{u_raw[i]:>16.6e}{v_raw[i]:>16.6e}{u_raw[i]/v_raw[i]:>12.5f}")
print()
print("  Verificar contra produtos fechados:")
print(f"  {'i':>3}{'prod_k!=i|m_i-m_k|':>22}{'prod_k(m_i+m_k+c-1)':>24}")
for i in range(min(5,N)):
    d = prod(abs(ms[i]-ms[k]) for k in range(N) if k!=i)
    s = prod(ms[i]+ms[k]+C_W-1 for k in range(N))
    print(f"  {i:>3}{d:>22.6e}{s:>24.6e}")

print()
print("="*84)
print("3) TESTE DEFINITIVO: formula classica de Cauchy para a inversa")
print("="*84)
print("  (C^-1)_ij = (x_j + y_i) / [ (prod_{k!=i}(x_i-x_k))(prod_{l!=j}(y_j-y_l))")
print("                            * (x_i+y_i)... ]  -- vou testar a forma de Schechter")
# Schechter: para C_ij = 1/(x_i+y_j),
# (C^-1)_ij = (x_j+y_i) * l_i(x) * l_j(y) / ((x_j+y_i)) ... melhor testar numericamente
# forma conhecida: (C^-1)_ij = (x_j+y_i) * P_i * Q_j com
#   P_i = 1/prod_{k!=i}(x_k-x_i) * 1/prod_k(y_k+x_i)   (variante)
Pi = np.array([1.0/(prod([ms[k]-ms[i] for k in range(N) if k!=i]) *
                   prod([ms[k]+ms[i]+C_W-1 for k in range(N)])) for i in range(N)])
Qj = np.array([1.0/(prod([ms[k]-ms[j] for k in range(N) if k!=j]) *
                   prod([ms[k]+ms[j]+C_W-1 for k in range(N)])) for j in range(N)])
Hi_teo = X * np.outer(Pi, Qj) * (-1)
# ajustar escala global
alpha = np.sum(Hi*Hi_teo)/np.sum(Hi_teo*Hi_teo)
print(f"  escala ajustada alpha = {alpha:.6e}")
print(f"  max|Hi - alpha*Hi_teo| / max|Hi| = {np.max(np.abs(Hi-alpha*Hi_teo))/np.max(np.abs(Hi)):.3e}")
if np.max(np.abs(Hi-alpha*Hi_teo))/np.max(np.abs(Hi)) > 1e-6:
    print("  => forma de Schechter NAO bate nesta normalizacao. Tentar outra.")
