"""Sonda 2: e NAO e' constante do modelo -- depende do intervalo.
Consequencia: estender a faixa dilui o sinal. Existe otimo.

Estatistica de deteccao real: z = e^2 * sqrt(dof/2)  (L34)
Logo maximizar poder = maximizar e^2*sqrt(N), nao e^2.
"""
import numpy as np

SIGMA = 1e-5
R0 = 10.0
A_SPIN = 0.8
AMP = A_SPIN * 0.02 * R0**2   # k=0.02 -> a*k*R0^2 = 1.6


def e_exato(r, amp=AMP):
    X = np.column_stack([r**1.5, np.ones_like(r)])
    d = amp / r**2
    Q, _ = np.linalg.qr(X)
    d_perp = d - Q @ (Q.T @ d)
    return float(np.sqrt(np.mean((d_perp / SIGMA) ** 2)))


# densidade fixa: 200 pontos por decada, como quem sobe de degrau em degrau
DENS = 200.0


def n_de(rmax, rmin=3.05):
    return max(int(DENS * np.log10(rmax / rmin)), 10)


print("=" * 78)
print("Densidade fixa (200 pts/decada). Estatistica z = e^2*sqrt(dof/2)")
print("=" * 78)
print(f"  {'r_max':>8}{'N':>8}{'e':>12}{'z':>12}{'veredito':>12}")
best = (-1, None)
for rmax in (6, 8, 10, 15, 20, 30, 40, 60, 100, 200, 500, 2000, 1e4, 1e5):
    N = n_de(rmax)
    r = np.geomspace(3.05, rmax, N)
    e = e_exato(r)
    z = e**2 * np.sqrt((N - 2) / 2.0)
    tag = "DETECTA" if z > 1.645 else "-"
    print(f"  {rmax:>8.0f}{N:>8}{e:>12.1f}{z:>12.2f}{tag:>12}")
    if z > best[0]:
        best = (z, rmax)
print(f"\n  OTIMO: r_max={best[1]:.0f}  z={best[0]:.1f}")

print()
print("=" * 78)
print("Comparacao no MESMO N (o que o #09 fixou): e cai com r_max")
print("=" * 78)
N = 4000
print(f"  {'r_max':>8}{'e':>12}{'e/amp':>12}")
for rmax in (10, 30, 60, 100, 500, 5000):
    r = np.geomspace(3.05, rmax, N)
    e = e_exato(r)
    print(f"  {rmax:>8.0f}{e:>12.1f}{e/AMP:>12.0f}")

print()
print("=" * 78)
print("Forma assintotica: por que e^2 -> 0 como 1/N quando r_max -> inf")
print("=" * 78)
# se r_max >> regiao de sensibilidade, SUM(d_perp^2) tende a constante
print(f"  {'r_max':>10}{'N':>8}{'sum d_perp^2':>16}{'e^2*N':>14}")
for rmax in (60, 200, 1000, 5000, 20000):
    N = n_de(rmax)
    r = np.geomspace(3.05, rmax, N)
    X = np.column_stack([r**1.5, np.ones_like(r)])
    d = AMP / r**2
    Q, _ = np.linalg.qr(X)
    dp = d - Q @ (Q.T @ d)
    ss = float(np.sum(dp**2))
    print(f"  {rmax:>10.0f}{N:>8}{ss:>16.4f}{ss/N*1:>14.6f}")
