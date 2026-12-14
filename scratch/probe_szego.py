"""A DERIVACAO ANALITICA de PR = span/4 (e a lei geral).

R_mn = rho(u_m-u_n), u = ln(x), rho(t) = sech(t/2). Toeplitz SIMETRICA.
Teorema de Szegő: (1/N) sum_j f(lambda_j) -> (1/2pi) int f(phi(theta)) dtheta
com simbolo phi(theta) = sum_k rho(k*du) e^{i k theta}.

PR = (sum lambda)^2 / sum lambda^2
   = [N * (1/2pi)int phi]^2 / [N * (1/2pi)int phi^2]
   = N^2 / (N * sum_k rho(k du)^2)
   = N / sum_k rho(k du)^2

Para du pequeno: sum_k rho(k du)^2 ~ (1/du) int rho(t)^2 dt
N = L/du   (L = span em u)
  => PR = (L/du) * du / int rho^2 = L / int rho(t)^2 dt

LEI GERAL:   PR = span / ∫ rho(t)^2 dt
e para rho=sech(t/2): ∫ sech^2(t/2)dt = 4  =>  PR = span/4.

Testa em várias kernels: a constante E' ∫rho^2.
"""
import numpy as np
from scipy import integrate

def PR_traco(R):
    t1=np.trace(R); t2=np.sum(R*R); return float(t1*t1/t2)

def R_mat(u, rho):
    du = u[:,None]-u[None,:]
    return rho(du)

kernels = {
    "sech(t/2)  [nosso]": (lambda t: 1.0/np.cosh(t/2),      4.0),
    "sech(t)":            (lambda t: 1.0/np.cosh(t),        2.0),
    "exp(-|t|)":          (lambda t: np.exp(-np.abs(t)),    1.0),
    "gauss exp(-t^2/2)":  (lambda t: np.exp(-t*t/2),        np.sqrt(np.pi)),
    "gauss exp(-t^2)":    (lambda t: np.exp(-t*t),          np.sqrt(np.pi/2)),
}
print("="*82)
print("A LEI:  PR = span / integral(rho^2)      [Szego]")
print("="*82)
print(f"  {'kernel':<22}{'int rho^2':>11}{'int analitico':>15}{'span':>7}{'PR med':>10}{'span/int':>10}{'erro %':>8}")
for nome,(rho,I_teo) in kernels.items():
    span=40.0; N=400
    u=np.linspace(0,span,N)
    R=R_mat(u,rho)
    ev=np.linalg.eigvalsh(R)
    I_num=integrate.quad(lambda t: rho(np.array([t]))[0]**2,-80,80,limit=400)[0]
    pr=PR_traco(R)
    print(f"  {nome:<22}{I_num:>11.5f}{I_teo:>15.5f}{span:>7.0f}{pr:>10.4f}"
          f"{span/I_num:>10.4f}{100*abs(pr-span/I_num)/pr:>8.3f}")

print()
print("="*82)
print("E a forma EXATA (finita): PR = N / sum_k rho(k*du)^2")
print("="*82)
print(f"  {'kernel':<22}{'N':>5}{'du':>7}{'PR med':>10}{'N/sum rho^2':>13}{'dif':>9}")
for nome,(rho,_) in kernels.items():
    for N,span in ((100,40.0),(400,40.0)):
        u=np.linspace(0,span,N); du=span/(N-1)
        R=R_mat(u,rho)
        k=np.arange(-(N-1),N)
        S=np.sum(rho(k*du)**2)
        print(f"  {nome:<22}{N:>5}{du:>7.4f}{PR_traco(R):>10.4f}"
              f"{N/S:>13.4f}{PR_traco(R)-N/S:>9.4f}")

print()
print("="*82)
print("A CONSEQUENCIA DE DESENHO")
print("="*82)
print("  PR = span / int(rho^2). Para MAIS modos, precisa")
print("  (a) span maior, ou (b) int(rho^2) MENOR = kernel que decorrelaciona rapido.")
print()
print(f"  {'kernel':<22}{'int rho^2':>11}{'PR (span=40)':>14}{'ganho vs sech/2':>17}")
base=None
for nome,(rho,I) in kernels.items():
    span=40.0
    u=np.linspace(0,span,400)
    pr=PR_traco(R_mat(u,rho))
    if base is None: base=pr
    print(f"  {nome:<22}{I:>11.4f}{pr:>14.2f}{pr/base:>17.2f}x")
print()
print("  Leis de potencia: rho=sech(t/2), int rho^2=4 -> PR=span/4")
print("  Um kernel que decaia mais rapido da MAIS modos com o mesmo span.")
print("  Limite: rho -> delta => int rho^2 -> 0 => PR -> N (todos resolviveis).")
