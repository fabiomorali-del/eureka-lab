"""A IDENTIDADE EXATA (sem grade, sem ajuste):

    G_mn(r_min) = int_{r_min}^{inf} r^-(m+n) * r^-6 dr = r_min^-(m+n+5)/(m+n+5)

    = D H D   com  D = diag(r_min^-(m+2.5))  e  H_mn = 1/(m+n+5)

Se isto vale exatamente, entao TODA a estrutura (det, espectro, escalonamento)
e' algebrica e nao precisa de simulacao.

E a lei de escala e' uma identidade de congruencia:
    G(c*r_min) = D_c G(r_min) D_c   com  D_c = diag(c^-(m+2.5))
    (logo det G(c r) = c^(-2*sum(m+2.5)) det G(r))
"""
import numpy as np

C_W = 6.0
ms = np.arange(2, 18)

def G_exata(rmin):
    return rmin**(-(ms[:,None]+ms[None,:]+C_W-1))/(ms[:,None]+ms[None,:]+C_W-1)

def G_numerica(rmin, rmax=1e6, N=200001):
    """Integra numericamente com quadratura de Gauss alta ordem."""
    x, wq = np.polynomial.legendre.leggauss(2000)
    # substituicao u = ln r para cobrir muitas decadas
    lo, hi = np.log(rmin), np.log(rmax)
    u = 0.5*(hi-lo)*x + 0.5*(hi+lo)
    wq = wq*0.5*(hi-lo)
    r = np.exp(u)
    # dr = r du ; integrando r^-(m+n+6) dr = r^-(m+n+5) du
    G = np.empty((len(ms), len(ms)))
    for i, m in enumerate(ms):
        for j, n in enumerate(ms):
            G[i,j] = np.sum(wq * r**(-(m+n+C_W-1)))
    return G

print("="*84)
print("1) G = D H D e' exata?  (formula fechada vs quadratura)")
print("="*84)
print(f"  {'r_min':>7}{'max|G_fech - G_quad|':>24}{'max|G|':>14}{'erro rel':>12}")
for rmin in (1.5, 2.0, 3.2, 5.0, 10.0):
    A = G_exata(rmin); B = G_numerica(rmin)
    num = np.max(np.abs(A-B)); den = np.max(np.abs(A))
    print(f"  {rmin:>7.1f}{num:>24.3e}{den:>14.3e}{num/den:>12.2e}")

print()
print("="*84)
print("2) a lei de escala  G(c r) = D_c G(r) D_c  e' identidade?")
print("="*84)
print(f"  {'r_min':>7}{'c':>5}{'max dif relativa':>20}")
for rmin in (3.2, 1.0):
    G0 = G_exata(rmin)
    for c in (2.0, 10.0, 1e3):
        Dc = np.diag(c**(-(ms+2.5)))
        pred = Dc @ G0 @ Dc
        real = G_exata(c*rmin)
        print(f"  {rmin:>7.1f}{c:>5.0f}{np.max(np.abs(pred-real))/np.max(np.abs(real)):>20.2e}")
print()
print("  => G e' EXATAMENTE D H D, e escalar r_min e' congruencia exata.")
print("  O det segue: det G(c r) = c^(-2 sum(m+2.5)) det G(r)")

print()
print("="*84)
print("3) o espectro de G = D H D -- e' so D^2 * espectro de H?")
print("="*84)
print("  (minha predicao do #20 supunha s_k = r_min^-(m+2.5) sqrt(lam_k(H)))")
rmin = 3.2
G = G_exata(rmin)
H = 1.0/(ms[:,None]+ms[None,:]+C_W-1)
D = np.diag(rmin**(-(ms+2.5)))
print(f"  ||G - D H D|| / ||G|| = {np.linalg.norm(G-D@H@D)/np.linalg.norm(G):.2e}  (confirma)")
s_G = np.sqrt(np.linalg.eigvalsh(G)[::-1])
s_pred = rmin**(-(ms+2.5))*np.sqrt(np.linalg.eigvalsh(H)[::-1])
print(f"  {'k':>3}{'s_k(G) exato':>16}{'predicao D*H':>16}{'razao':>10}")
for k in range(10):
    print(f"  {k+1:>3}{s_G[k]:>16.4e}{s_pred[k]:>16.4e}{s_G[k]/s_pred[k]:>10.4f}")
print()
print("  A predicao FALHA (razao 1.2 -> 0.7 -> explode). Motivo: eig(D H D)")
print("  NAO e' D^2 * eig(H) -- D H D e' congruencia, nao similaridade.")
print("  O espectro de uma matriz de Hilbert GRADUADA e' outro problema.")
