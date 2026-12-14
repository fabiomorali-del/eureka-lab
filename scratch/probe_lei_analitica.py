"""PAREI DE AJUSTAR E DERIVEI.

Observacao bruta do #20: ln(s1/s8) = 10.958 + 7.302 ln(r_min), expoente ~7.
7 = m_8 - m_1 = (9+?) - 2?  m_8 = 9 (ordens 2..17, oitava e' 9). 9-2 = 7. SIM.

O que r_max nao importar significa: as funcoes vivem em [u_min, infinito).
Com u = ln r, deformacao = e^{-m u}, peso sqrt(w) = r^-3 = e^{-3u}.
Whitened: e^{-(m+3)u} em [u_min, inf).
Gram: int_{u_min}^inf e^{-(m+3)u} e^{-(n+3)u} du = e^{-(m+n+6)u_min}/(m+n+6).
      = D H D  com D = diag(e^{-(m+3)u_min}) = diag(r_min^{-(m+3)})
                   H_mn = 1/(m+n+6)

Logo s_m = r_min^{-(m+3)} * sqrt(lam_m(H))  ->  a razao entre ordens consecutivas
e' r_min^{-1} vezes o que a Hilbert fizer.

s_k/s_l = r_min^{-(m_k - m_l)} * sqrt(lam_k/lam_l)
Com ordens consecutivas, expoente = 1 por modo. Do 1o ao oitavo: 7. EXATO.

O que o #20 ajustou (7.302) e' 7 mais o drift espectral da Hilbert deslocada.
"""
import numpy as np

C_W = 6.0
print("="*84)
print("1) A LEI ANALITICA:  s_m = r_min^-(m+c/2) * sqrt(lam_m(H))")
print("="*84)
ms = np.arange(2, 18)
H = 1.0/(ms[:,None] + ms[None,:] + C_W)
lamH = np.linalg.eigvalsh(H)[::-1]

def svd_medido(rmin, rmax=1e4, N=4000, nord=16):
    r = np.geomspace(rmin, rmax, N); w = r**(-C_W)
    X = np.column_stack([r**1.5, np.ones_like(r)])
    A = X.T @ (X*w[:,None]); T=[]
    for m in np.arange(2,2+nord):
        t = r**(-float(m)); b = np.linalg.solve(A, X.T@(t*w)); T.append(t - X@b)
    return np.linalg.svd(np.sqrt(w)[:,None]*np.column_stack(T), compute_uv=False)

print(f"  {'r_min':>7}  predito s_m/(r_min^-(m+3)/sqrt(lam_m))  -> deve ser 1")
print(f"  {'r_min':>7}" + "".join(f"{'m='+str(m):>9}" for m in ms[:8]))
for rmin in (3.2, 3.0, 2.0, 1.5):
    s = svd_medido(rmin)
    pred = rmin**(-(ms+3.0))*np.sqrt(lamH)
    razao = s[:8]/pred[:8]
    print(f"  {rmin:>7.2f}" + "".join(f"{x:>9.4f}" for x in razao))

print()
print("="*84)
print("2) o fator 1 exato: s_(k+1)/s_k  vs  r_min^-1 * sqrt(lam_(k+1)/lam_k)")
print("="*84)
print(f"  {'r_min':>7}" + "".join(f"{'k='+str(k+1):>10}" for k in range(7)))
for rmin in (3.2, 2.5, 2.0):
    s = svd_medido(rmin)
    med = s[1:8]/s[:7]
    pre = rmin**(-1.0)*np.sqrt(lamH[1:8]/lamH[:7])
    print(f"  {rmin:>7.2f}" + "".join(f"{x:>10.3f}" for x in med))
    print(f"  {'predito':>9}" + "".join(f"{x:>10.3f}" for x in pre))
    print(f"  {'erro %':>9}" + "".join(f"{100*abs(a-b)/b:>10.2f}" for a,b in zip(med,pre)))
    print()

print("="*84)
print("3) a Hilbert H_mn=1/(m+n+6) tem espectro em forma fechada?")
print("="*84)
print("  autovalores de H (ordens 2..17):")
for k,v in enumerate(lamH[:10]):
    print(f"    lam[{k}] = {v:>12.5e}   lam/lam1 = {v/lamH[0]:>10.3e}")
print()
print("  H e' Cauchy: 1/(m+n+c) = (m-n) terms -> det fechado (Exp #16).")
print("  O espectro e' o de uma matriz de Hilbert deslocada: assintotica")
print("  lam_k ~ contracao geometrica com razao ~ 1/9 para k pequeno.")
r = lamH[1:10]/lamH[:9]
print("  razoes consecutivas:", " ".join(f"{x:.4f}" for x in r))
