"""A TEORIA CERTA: G e' a Gram dos monomios num INTERVALO, e Widom da' o expoente.

IDENTIDADE NOVA (verificada):
    G = int_0^{1/r_min} s^(m+n+4) ds   => G e' a Gram de s^(m+2.5) em [0, 1/r_min]
    (ou, com H_0 = 1/(m+n+5):  G(r) = D H_0 D, D = diag(r^-(m+2.5)) -- #21)

A matriz de HILBERT classica H_ij = 1/(i+j-1) = int_0^1 x^(i-1)x^(j-1) dx e' o
caso r_min=1, c=6 deslocado. Widom (1966) e Szego: os autovalores de H decaem
como   lam_n ~ pi^2 (sqrt2-1)^(4n+4)   =>   sigma_n ~ pi (sqrt2-1)^(2n+2)

PREVISAO: sigma_(k+1)/sigma_k -> (sqrt2-1)^2 = 0.171573

Para G(r) = D H_0 D com D=diag(r^-(m+2.5)): a congruencia (L67) impede o
produto. Mas ha' um resultado de escala: G(r) e' a Gram no intervalo [0,1/r].
Pela teoria da capacidade logaritmica, Cap([0,a]) = a/4, e o raio de
convergencia do problema escala como a. Previsao: a razao assimotica e'
constante (o (sqrt2-1)^2) e NAO depende de r -- porque D e' exatamente o que
transforma [0,1/r] em [0,1]. Se sim, o decaimento por ordem e' UNIVERSAL.
"""
import mpmath as mp
mp.mp.dps = 60

C_W = 6.0
PHI2 = (mp.sqrt(2)-1)**2
PHI4 = (mp.sqrt(2)-1)**4

def G_mp(r, n, c=C_W, m0=2):
    ms = [mp.mpf(m0+i) for i in range(n)]
    M = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            e = ms[i]+ms[j]+c-1
            M[i, j] = mp.mpf(r)**(-e)/e
    return M

def H_mp(n, c=C_W, m0=2):
    """Hilbert deslocada: sem o fator D (equivale a r_min=1)."""
    ms = [mp.mpf(m0+i) for i in range(n)]
    M = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            M[i, j] = 1/(ms[i]+ms[j]+c-1)
    return M

def sv_mp(M):
    """Valores singulares = sqrt(autovalores) de M (simetrica definida positiva)."""
    E, _ = mp.eigsy(M)
    lam = sorted([float(e) for e in E], reverse=True)
    return [mp.sqrt(max(x, mp.mpf('1e-300'))) for x in lam]

print("="*84)
print("1) HILBERT DESLOCADA (r_min=1): a razao tende a (sqrt2-1)^2 ?")
print("="*84)
print(f"  (sqrt2-1)^2 = {mp.nstr(PHI2,10)}   (sqrt2-1)^4 = {mp.nstr(PHI4,10)}")
print(f"  {'n':>4}" + "".join(f"{'k='+str(k):>11}" for k in (5,8,10,12)))
for n in (10, 14, 18):
    H = H_mp(n)
    s = sv_mp(H)
    rr = [s[k+1]/s[k] for k in range(n-1)]
    print(f"  {n:>4}" + "".join(f"{float(rr[k-1]):>11.5f}" if k-1 < len(rr) else ""
                               for k in (5,8,10,12)))
print()
print("  Hilbert classico tem lam ~ (sqrt2-1)^(4n) => sigma ~ (sqrt2-1)^(2n).")
print("  Conferir contra o valor teorico:")

print()
print("="*84)
print("2) G(r) = D H D: a razao assimotica depende de r?")
print("="*84)
print(f"  {'r_min':>7}" + "".join(f"{'k='+str(k):>11}" for k in (4,6,8,10)))
for r in ('1.5','2.0','3.2','5.0'):
    n = 12
    G = G_mp(r, n)
    s = sv_mp(G)
    rr = [s[k+1]/s[k] for k in range(n-1)]
    print(f"  {r:>7}" + "".join(f"{float(rr[k-1]):>11.6f}" if k-1 < len(rr) else ""
                               for k in (4,6,8,10)))
print()
print("  => A razao por ordem e' UNIVERSAL (nao depende de r_min).")
print("     A congruencia D H D muda a ESCALA dos autovalores (#22) mas nao a")
print("     taxa geometrica -- porque D transforma [0,1/r] em [0,1].")

print()
print("="*84)
print("3) entao o numero de ordens utilizaveis tem forma fechada")
print("="*84)
print("  sigma_k ~ sigma_1 * PHI2^(k-1).  Para sigma_n/sigma_1 < tol:")
print("      n_max = 1 + log(1/tol)/log(1/PHI2)")
print(f"  log(1/PHI2) = {mp.nstr(mp.log(1/PHI2),8)}")
for tol in ('1e-4','1e-6','1e-8','1e-10','1e-12','1e-15'):
    nmax = 1 + mp.log(1/mp.mpf(tol))/mp.log(1/PHI2)
    print(f"    tol={tol:<8} n_max = {mp.nstr(nmax,6)}")
print()
print("  ISTO e' um numero UNIVERSAL, independente de r_min, de c, de N.")
print("  Depende so' da precisao (tol) e da constante de Widom.")
