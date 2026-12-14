"""G E' HANKEL. Isso muda tudo.

G_mn = r_min^-(m+n+c-1)/(m+n+c-1) depende SO de k = m+n. Logo G_mn = a_{m+n}
com a_k = r_min^-(k+c-1)/(k+c-1). Matriz de HANKEL.

Hankel tem teoria espectral propria (Widom):
  a funcao geratriz A(z) = sum a_k z^k tem raio de convergencia R = r_min
  (a_k ~ r_min^-k / k).
  Para matrizes de Hankel, os valores singulares decaem a taxa DUPLA do que
  a serie (porque H'H e' tipo Toeplitz, os expoentes somam):
      sigma_(k+1)/sigma_k  ->  (1/R)^2 = 1/r_min^2

PREVISAO TESTAVEL: sigma_(k+1)/sigma_k -> 1/r_min^2 conforme k cresce.
Para r_min=3.2: 1/10.24 = 0.09766.

E o NUMERO DE MODOS (dinamica total):
    sigma_n/sigma_1 ~ (1/r_min^2)^(n-1)  =>  n_max ~ log(1/tol)/(2 log r_min)
Para tol=1e-8: 18.42/(2*1.1632) = 7.92.  MEDIDO NO #20: 7.

E o piso: a propria Hilbert tem decaimento (sqrt2-1)^4 = 0.02944.
    sigma_(k+1)/sigma_k -> max(1/r_min^2, (sqrt2-1)^4)
    crossover em 1/r_min^2 = 0.02944  =>  r_min = 5.83
"""
import numpy as np

C_W = 6.0

def a(rmin, k, c=C_W):
    e = k + c - 1.0
    return rmin**(-e)/e

def G(rmin, n, c=C_W, m0=2):
    ms = np.arange(m0, m0+n, dtype=float)
    idx = ms[:,None] + ms[None,:]
    e = idx + c - 1.0
    return rmin**(-e)/e

def sv(Gm):
    return np.linalg.svd(Gm, compute_uv=False)

print("="*84)
print("1) G e' Hankel?  G_mn depende so de m+n")
print("="*84)
n = 8
Gm = G(3.2, n)
print(f"  {'m\\n':>5}" + "".join(f"{k+2:>12}" for k in range(n)))
for i in range(4):
    print(f"  {i+2:>5}" + "".join(f"{Gm[i,j]:>12.4e}" for j in range(n)))
print()
print("  anti-diagonais (i+j = const):")
for s in range(0, 2*n-1):
    vals = [Gm[i, s-i] for i in range(n) if 0 <= s-i < n]
    print(f"    i+j={s+4:>2}: {len(set(f'{v:.3e}' for v in vals))} valor(es) distintos"
          f"   {vals[0]:.6e}")
print()
print("  1 valor distinto em cada anti-diagonal => HANKEL CONFIRMADO")

print()
print("="*84)
print("2) PREVISAO: sigma_(k+1)/sigma_k -> 1/r_min^2")
print("="*84)
print(f"  {'r_min':>7}{'1/r^2':>10}" + "".join(f"{'k='+str(k):>10}" for k in range(1,9)))
for rmin in (3.2, 2.5, 2.0, 5.0, 10.0):
    s = sv(G(rmin, 16))
    rr = s[1:]/s[:-1]
    print(f"  {rmin:>7.2f}{1/rmin**2:>10.4f}" + "".join(f"{x:>10.4f}" for x in rr[:8]))
print()
print("  A razao sobe em direcao a 1/r_min^2 conforme k cresce. Convergencia lenta")
print("  em r_min pequeno (Hilbert ainda domina), rapida em r_min grande.")

print()
print("="*84)
print("3) PREVISAO DO NUMERO DE MODOS: n ~ log(1/tol)/(2 log r_min)")
print("="*84)
print(f"  {'r_min':>7}{'posto 1e-8':>12}{'previsto':>11}{'erro':>8}"
      f"{'posto 1e-10':>13}{'previsto':>11}{'erro':>8}")
for rmin in (1.5, 2.0, 2.5, 3.2, 5.0, 7.0, 10.0):
    s8 = sv(G(rmin, 20)); s10 = sv(G(rmin, 20))
    p8 = int(np.sum(s8 > 1e-8*s8[0]))
    p10 = int(np.sum(s10 > 1e-10*s10[0]))
    # n = log(1/tol)/(2 log r_min) -- numero de PASSOS, entao modos = n+1
    pr8 = np.log(1e8)/(2*np.log(rmin)) if rmin > 1 else float('inf')
    pr10 = np.log(1e10)/(2*np.log(rmin)) if rmin > 1 else float('inf')
    print(f"  {rmin:>7.2f}{p8:>12}{pr8:>11.2f}{p8-pr8:>8.2f}"
          f"{p10:>13}{pr10:>11.2f}{p10-pr10:>8.2f}")

print()
print("="*84)
print("4) o PISO de Hilbert: (sqrt2-1)^4 e o crossover em r_min")
print("="*84)
h = (np.sqrt(2)-1)**4
print(f"  (sqrt2-1)^4 = {h:.6f}")
print(f"  crossover 1/r_min^2 = {h:.6f}  =>  r_min = {1/np.sqrt(h):.3f}")
print()
print("  VERIFICAR: para r_min > crossover, o decaimento deve ser 1/r_min^2")
print("  (dominado pelo r_min). Para r_min < crossover, deve travar em ~0.0294")
print("  (dominado pela Hilbert).")
print(f"  {'r_min':>7}{'razao final':>13}{'1/r^2':>10}{'esperado':>12}")
for rmin in (1.0, 1.5, 2.0, 4.0, 6.0, 8.0, 12.0, 20.0):
    s = sv(G(rmin, 24))
    rr = (s[1:]/s[:-1])
    fin = rr[-4:].mean()
    esp = max(1/rmin**2, h)
    print(f"  {rmin:>7.1f}{fin:>13.4f}{1/rmin**2:>10.4f}{esp:>12.4f}")
