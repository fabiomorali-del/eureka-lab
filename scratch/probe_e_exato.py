"""Sonda: e em forma fechada na coordenada exata do #07.

1/Omega = r^1.5/sqrt(M) + a + a*k*R0^2/r^2
         ^^^^^^^^^^^^ base exata      ^^^^^^^^^ termo de deformacao

A familia (Kerr puro) e' span{r^1.5, 1}. O termo extra e' d(r) = A/r^2.
e^2 = mean( (M d / sigma)^2 );  M = I - X(X'X)^-1 X'

Perguntas da sonda:
  (a) e tem forma fechada?
  (b) e depende de [r_min, r_max]? Existe otimo?
  (c) Kerr puro da e = 0 exato?
"""
import numpy as np

M_MASS = 1.5
A_SPIN = 0.8
R0 = 10.0
SIGMA = 1e-5


def e_exato(r, amp, sigma=SIGMA):
    """e = rms do desvio d(r)=amp/r^2 apos projetar fora span{r^1.5, 1}."""
    X = np.column_stack([r**1.5, np.ones_like(r)])
    d = amp / r**2
    Q, _ = np.linalg.qr(X)
    d_perp = d - Q @ (Q.T @ d)
    return float(np.sqrt(np.mean((d_perp / sigma) ** 2)))


print("=" * 74)
print("(c) CONTROLE: Kerr puro -> o termo ja esta na familia -> e deve ser 0")
print("=" * 74)
r = np.geomspace(3.05, 60.0, 4000)
# Kerr: 1/Omega = r^1.5/sqrt(M) + a  -> pertence EXATAMENTE a span{r^1.5,1}
y_kerr = r**1.5 / np.sqrt(M_MASS) + A_SPIN
X = np.column_stack([r**1.5, np.ones_like(r)])
coef, *_ = np.linalg.lstsq(X, y_kerr, rcond=None)
resid = y_kerr - X @ coef
print(f"  residuo max |y - ajuste| = {np.max(np.abs(resid)):.3e}")
print(f"  e do Kerr (unidades sigma) = {np.sqrt(np.mean((resid/SIGMA)**2)):.3e}")
print("  -> e = 0 a precisao de maquina. FP zero ESTRUTURAL, nao estatistico.")

print()
print("=" * 74)
print("(b) e depende do intervalo? varredura de r_max (r_min=3.05, n=4000)")
print("=" * 74)
amp = A_SPIN * 0.02 * R0**2   # k=0.02: amplitude a*k*R0^2
print(f"  amplitude da deformacao = {amp:.4f}")
print(f"  {'r_max':>10}{'e':>12}{'e/amp':>12}")
for rmax in (8, 10, 15, 20, 30, 40, 60, 100, 200, 500):
    rr = np.geomspace(3.05, rmax, 4000)
    e = e_exato(rr, amp)
    print(f"  {rmax:>10}{e:>12.4f}{e/amp:>12.4f}")
