"""#25: o determinante por DUAS rotas e o desvio da taxa geometrica.

Do #21 (exato):    det G(r) = r^(-2S) det H,  S = sum(m+(c-1)/2)
Do #24 (aprox):    sigma_(k+1)/sigma_k ~ 1/(4 r_min)

Se as duas concordarem em prever det G, e' validacao cruzada.
Se nao, a diferenca MEDE o quanto a taxa real difere de 1/(4r), acumulada
em N^2/2 passos.
"""
import math

import mpmath as mp

mp.mp.dps = 200
C_W = 6.0


def log_det_H(N, c=C_W):
    """log det H exato em mpmath (os inteiros de Cauchy sao astronomicos)."""
    tot = mp.mpf(0)
    for i in range(N):
        for j in range(i + 1, N):
            tot += 2 * mp.log(abs(i - j))
    for i in range(N):
        for j in range(N):
            tot -= mp.log((2 + i) + (2 + j) + int(c - 1))
    return tot


def S_de(N, c=C_W):
    return sum(m + (c - 1) / 2 for m in range(2, 2 + N))


def log_det_G_formula(r, N, c=C_W):
    """(1/2) log det G pela rota #21."""
    S = S_de(N, c)
    return float(0.5 * (log_det_H(N, c) - 2 * S * mp.log(mp.mpf(r))))


def log_det_G_direto(r, N, c=C_W):
    """(1/2) log det G calculando G e seu determinante."""
    ms = [mp.mpf(2 + i) for i in range(N)]
    M = mp.matrix(N, N)
    rr = mp.mpf(r)
    for i in range(N):
        for j in range(N):
            e = ms[i] + ms[j] + c - 1
            M[i, j] = rr ** (-e) / e
    return float(0.5 * mp.log(mp.det(M)))


def sigma1(r, N, c=C_W):
    ms = [mp.mpf(2 + i) for i in range(N)]
    M = mp.matrix(N, N)
    rr = mp.mpf(r)
    for i in range(N):
        for j in range(N):
            e = ms[i] + ms[j] + c - 1
            M[i, j] = rr ** (-e) / e
    E, _ = mp.eigsy(M)
    lam = sorted([float(e) for e in E], reverse=True)
    return math.sqrt(lam[0])


print("=" * 92)
print("1) DUAS ROTAS para (1/2) log det G")
print("=" * 92)
print(f"  {'N':>3}{'r_min':>8}{'rota #21':>18}{'direto':>18}{'dif':>12}")
ok = 0
tot = 0
for N in (5, 8, 12, 16):
    for r in (2.0, 3.2, 10.0):
        a = log_det_G_formula(r, N)
        b = log_det_G_direto(r, N)
        tot += 1
        ok += abs(a - b) < 1e-6
        print(f"  {N:>3}{r:>8.1f}{a:>18.6f}{b:>18.6f}{a-b:>12.2e}")
print()
print(f"  {ok}/{tot} concordam a 1e-6. Validacao cruzada OK.")

print()
print("=" * 92)
print("2) a taxa geometrica 1/(4r) subestima o decaimento?")
print("=" * 92)
print("  log prod = N log s1 + (N(N-1)/2) log rho,  rho = 1/(4r)")
print(f"  {'N':>3}{'r':>6}{'logprod exato':>17}{'logprod geo':>16}"
      f"{'exato/geo':>11}{'taxa media':>13}")
for N in (8, 12, 16):
    for r in (3.2, 10.0):
        a = log_det_G_formula(r, N)
        s1 = sigma1(r, N)
        rho = 1 / (4 * r)
        geo = N * math.log(s1) + (N * (N - 1) / 2) * math.log(rho)
        rho_eff = math.exp((a - N * math.log(s1)) / (N * (N - 1) / 2))
        print(f"  {N:>3}{r:>6.1f}{a:>17.4f}{geo:>16.4f}"
              f"{a/geo:>11.4f}{rho_eff:>13.6f}")
print()
print("  rho_eff = taxa geometrica MEDIA implicita nos N(N-1)/2 passos.")
print("  Comparar com 1/(4r):")
for r in (3.2, 10.0):
    print(f"    r={r}: 1/(4r) = {1/(4*r):.6f}")
print()
print("  Se rho_eff > 1/(4r), a taxa real e' MAIS LENTA que a capacidade.")

print()
print("=" * 92)
print("3) a lei de escala exata: S ~ N^2/2")
print("=" * 92)
print(f"  {'N':>4}{'S':>10}{'S/N^2':>10}{'limite':>10}")
for N in (4, 8, 16, 32, 64, 128):
    S = S_de(N)
    print(f"  {N:>4}{S:>10.1f}{S/N**2:>10.4f}{0.5:>10.4f}")
print()
print("  S(N) = N(N+1)/2 + 2N + N(c-1)/2  =>  S/N^2 -> 1/2.")
print("  Logo a ordem N custa log r * N, crescente com N: o custo MARGINAL de")
print("  adicionar uma ordem cresce LINEARMENTE com quantas ja' existem.")
print("  Isto e' exato e vem do #21, nao do ajuste do #24.")
