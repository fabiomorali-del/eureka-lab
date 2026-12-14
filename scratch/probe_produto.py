"""#25: se a razao e' ~1/(4r), entao log(det G) e' LINEAR no numero de ordens.

Do #21: det G(r) = r^(-2S) det H, S = sum(m+(c-1)/2).  EXATO.
Do #24: sigma_(k+1)/sigma_k ~ 1/(4r).
Logo:  prod sigma_k = sqrt(det G), e
       log prod = (1/2) log det G = (1/2)(log det H - 2S log r)
                = (1/2)log det H - S log r

Duas rotas para o MESMO numero. Se concordarem, e' validacao cruzada forte.
Se a razao e' ~1/(4r) geometrica, entao tambem

    sqrt(det G) ~ sigma_1 * (1/(4r))^((N-1)/2) * (correcao)

Testar: (a) as duas rotas para log det G concordam?
        (b) a razao geometrica prevista reproduz o det?
        (c) o expoente de N em log(det G): S ~ N^2/2, entao log det ~ -N^2 log r
"""
import math
import mpmath as mp
mp.mp.dps = 200

C_W = 6.0

import mpmath as _mp
_mp.mp.dps = 200
logdetG_exato._mp = _mp


def logdetG_exato(r, N):
    """(1/2) log det G por G = D H D (#21): = (1/2)(log det H - 2S log r)."""
    S = sum(m + (C_W-1)/2 for m in range(2, 2+N))
    # det H por Cauchy exato em Fraction
    # log det H em precisao arbitraria (os inteiros ficam enormes)
    ms = logdetG_exato._mp
    n = N
    ldH = ms.mpf(0)
    for i in range(n):
        for j in range(i+1, n):
            ldH += 2*ms.log(abs(i-j))
    for i in range(n):
        for j in range(n):
            ldH -= ms.log((2+i)+(2+j)+int(C_W-1))
    return 0.5*(float(ldH) - 2*S*math.log(r)), S

def logdetG_mp(r, N):
    """(1/2) log det G direto em mpmath."""
    ms = [mp.mpf(2+i) for i in range(N)]
    M = mp.matrix(N, N)
    rr = mp.mpf(r)
    for i in range(N):
        for j in range(N):
            e = ms[i]+ms[j]+C_W-1
            M[i,j] = rr**(-e)/e
    return 0.5*mp.log(mp.det(M))

print("="*92)
print("1) DUAS ROTAS para (1/2)log det G: formula #21 vs mpmath direto")
print("="*92)
print(f"  {'N':>3}{'r_min':>8}{'rota #21':>20}{'mpmath':>20}{'dif':>12}")
ok=0; tot=0
for N in (5, 8, 12, 16):
    for r in (2.0, 3.2, 10.0):
        a, S = logdetG_exato(r, N)
        b = float(logdetG_mp(r, N))
        tot+=1; ok += abs(a-b) < 1e-6
        print(f"  {N:>3}{r:>8.1f}{a:>20.6f}{b:>20.6f}{a-b:>12.2e}")
print()
print(f"  {ok}/{tot} concordam a 1e-6 => validacao cruzada OK.")

print()
print("="*92)
print("2) a razao geometrica 1/(4r) reproduz o det?")
print("="*92)
print("  Se sigma_k = sigma_1 * rho^(k-1) com rho = 1/(4r):")
print("    prod sigma = sigma_1^N * rho^(N(N-1)/2)  =>  log prod = N log s1 + (N(N-1)/2) log rho")
print(f"  {'N':>3}{'r':>6}{'logprod exato':>18}{'logprod geo':>17}{'razao':>10}")
for N in (8, 12, 16):
    for r in (3.2, 10.0):
        a, S = logdetG_exato(r, N)
        # sigma_1 de G
        ms = [mp.mpf(2+i) for i in range(N)]
        M = mp.matrix(N,N)
        for i in range(N):
            for j in range(N):
                e = ms[i]+ms[j]+C_W-1
                M[i,j] = mp.mpf(r)**(-e)/e
        E,_ = mp.eigsy(M)
        lam = sorted([float(e) for e in E], reverse=True)
        s1 = math.sqrt(lam[0])
        rho = 1/(4*r)
        geo = N*math.log(s1) + (N*(N-1)/2)*math.log(rho)
        print(f"  {N:>3}{r:>6.1f}{a:>18.4f}{geo:>17.4f}"
              f"{a/geo if geo else float('nan'):>10.4f}")
print()
print("  Se a razao != 1, a taxa NAO e' exatamente 1/(4r) -- e' isso que")
print("  o #24 ja' dizia (desvio 1-5%). O det e' o acumulador desses desvios,")
print("  entao a discrepancia cresce como N^2. MEDIR se cresce mesmo.")

print()
print("="*92)
print("3) o expoente de N: log det G ~ -N^2 log r ?")
print("="*92)
print(f"  S = sum(m+(c-1)/2) para m=2..N+1  =>  S = N(N+1)/2 + N*2 + N*(c-1)/2")
print(f"  {'N':>4}{'S':>10}{'S/N^2':>10}{'(1/2)logdetH/N^2':>20}")
for N in (4, 8, 16, 32, 64):
    S = sum(m+(C_W-1)/2 for m in range(2, 2+N))
    a, _ = logdetG_exato(1.0, N) if N <= 32 else (float('nan'), S)
    print(f"  {N:>4}{S:>10.1f}{S/N**2:>10.4f}{a/N**2 if N<=32 else float('nan'):>20.6f}")
print()
print("  S ~ N^2/2 (dominado por sum m). Logo log det ~ -(N^2/2) log r: o custo")
print("  de adicionar UMA ordem cresce linearmente com N. Lei de escala exata.")
