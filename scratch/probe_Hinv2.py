"""Derivar H^-1 EXATO, sem adivinhar.

H_mn = 1/(m+n+e),  m,n inteiros consecutivos m0..m0+N-1, e = c-1.

Ideia: H e' Cauchy. Ha' uma representacao conhecida:
    H = diag(m!^{-1}) ... nao. Vamos usar a que FUNCIONA para Hilbert classico:
Para H_mn = 1/(m+n-1) com m,n = 1..N (Hilbert), a inversa e' EXATA e conhecida:

    (H^-1)_ij = (-1)^{i+j} (i+j-1) C(N+i-1, N-j) C(N+j-1, N-i) C(i+j-2, i-1)^2

Generalizar para m0, c: shift + scale. Vou testar a familia:
    (H^-1)_ij = (-1)^{i+j} (m_i+m_j+e) * P_i * P_j      <- forma fatorada com 1 produto extra

Testar se Hi_ij / ((m_i+m_j+e) * (-1)^{i+j}) tem posto 1.
"""
import numpy as np
from math import prod

C_W = 6.0
m0, N = 2, 10
ms = np.arange(m0, m0+N, dtype=float)
e = ms[:,None] + ms[None,:] + C_W - 1
H = 1.0/e
Hi = np.linalg.inv(H)

def posto_aparente(M, tol=1e-12):
    S = np.linalg.svd(M, compute_uv=False)
    return int(np.sum(S > tol*S[0])), S[0], S[1] if len(S)>1 else 0

print("="*84)
print("Hipoteses de fatoracao da inversa: qual da' posto 1?")
print("="*84)
sinal = np.array([(-1)**(i+j) for i in range(N) for j in range(N)]).reshape(N,N)
testes = {
 "Hi / (x_i+y_j)":                 Hi / e,
 "Hi*sinal / (x_i+y_j)":           Hi*sinal / e,
 "Hi*sinal":                       Hi*sinal,
 "Hi*sinal*(x_i+y_j)":             Hi*sinal*e,
 "Hi*(x_i+y_j)":                   Hi*e,
}
for nome, M in testes.items():
    p, s0, s1 = posto_aparente(M)
    print(f"  {nome:<28} posto={p}  S1/S0={s1/s0:.3e}")

print()
print("="*84)
print("Se Hi*sinal*(x_i+y_j) tem posto 1, extrair e comparar com fatorial")
print("="*84)
M = Hi*sinal*e
U,S,Vt = np.linalg.svd(M)
u = U[:,0]*np.sqrt(S[0]); v = Vt[0,:]*np.sqrt(S[0])
print(f"  S0={S[0]:.6e}  S1/S0={S[1]/S[0]:.3e}")
print(f"  {'i':>3}{'m':>5}{'u_i':>18}{'v_i':>18}{'u_i/v_i':>10}")
for i in range(6):
    print(f"  {i:>3}{ms[i]:>5.0f}{u[i]:>18.7e}{v[i]:>18.7e}{u[i]/v[i]:>10.5f}")
print()
print("  Se u_i == v_i (a menos de sinal global), a forma e' (x_i+y_j)*P_i*P_j.")
print("  Comparar u_i com os produtos fechados:")
print(f"  {'i':>3}{'u_i':>18}{'1/prod_k!=i|m_i-m_k|':>26}{'razao':>12}")
for i in range(6):
    d = prod(abs(ms[i]-ms[k]) for k in range(N) if k!=i)
    print(f"  {i:>3}{abs(u[i]):>18.7e}{1.0/d:>26.7e}{abs(u[i])*d:>12.6f}")
