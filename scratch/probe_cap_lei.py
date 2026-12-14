"""HIPOTESE FORTE: razao assimotica = 1/(4 r_min) = Cap([0, 1/r_min]).

Sinal nos dados: r=5 medido 0.04904 vs previsto 0.05; r=10 medido 0.02437
vs 0.025. Mas em r=1 medido ~0.13 vs previsto 0.25 -- convergencia lenta.

Medir com n grande e ver a convergencia em k para cada r.
Se a razao -> 1/(4r), entao a constante de Widom (sqrt2-1)^2 e' o caso a=1
e a lei geral e' Cap: razao = a/4.
"""
import mpmath as mp
mp.mp.dps = 100

def sv_ratio(r, n, klist):
    """Razoes sigma_(k+1)/sigma_k para k em klist."""
    rr = mp.mpf(r)
    ms = [mp.mpf(2+i) for i in range(n)]
    M = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            e = ms[i]+ms[j]+5
            M[i, j] = rr**(-e)/e
    E, _ = mp.eigsy(M)
    lam = sorted([float(e) for e in E], reverse=True)
    s = [mp.sqrt(max(mp.mpf(x), mp.mpf('1e-800'))) for x in lam]
    return [float(s[k+1]/s[k]) for k in klist]

klist = [4, 9, 14, 19, 24, 29, 34]
print("="*96)
print("razao_k = sigma_(k+1)/sigma_k, n=40, mpmath dps=100")
print("="*96)
print(f"  {'r_min':>7}" + "".join(f"{'k='+str(k):>11}" for k in klist)
      + f"{'1/(4r)':>11}{'ult/prev':>11}")
lin = {}
for r in ('1.0','1.5','2.0','3.2','5.0','10.0','20.0'):
    v = sv_ratio(r, 40, klist)
    lin[r] = v
    print(f"  {r:>7}" + "".join(f"{x:>11.6f}" for x in v)
          + f"{1/(4*float(r)):>11.6f}{v[-1]/(1/(4*float(r))):>11.4f}")

print()
print("="*96)
print("a razao CRESCE com k. Extrapolar: ajustar rho_k = L - C/k ?")
print("="*96)
print(f"  {'r_min':>7}{'rho_34':>12}{'extrap L':>12}{'1/(4r)':>12}"
      f"{'L/(1/4r)':>11}{'(sqrt2-1)^2/r?':>16}")
c2 = (mp.sqrt(2)-1)**2
for r, v in lin.items():
    # ajuste L - C/k nos ultimos 4 pontos
    ks = klist[-4:]
    xs = [1.0/k for k in ks]
    ys = v[-4:]
    n_ = len(xs)
    sx = sum(xs); sy = sum(ys); sxx = sum(x*x for x in xs); sxy = sum(x*y for x,y in zip(xs,ys))
    slope = (n_*sxy - sx*sy)/(n_*sxx - sx*sx)
    inter = (sy - slope*sx)/n_
    L = inter
    print(f"  {r:>7}{v[-1]:>12.6f}{L:>12.6f}{1/(4*float(r)):>12.6f}"
          f"{L/(1/(4*float(r))):>11.4f}{float(c2)/float(r):>16.6f}")

print()
print("="*96)
print("r=1 e' o caso Hilbert CLASSICO. Convergencia para (sqrt2-1)^2?")
print("="*96)
print(f"  (sqrt2-1)^2 = {mp.nstr(c2,10)}")
print("  Widom/Szego: lam_n ~ pi^2 (sqrt2-1)^(4n+4), logo razao -> (sqrt2-1)^2.")
print("  Medido em r=1:")
for k, x in zip(klist, lin['1.0']):
    print(f"    k={k:>2}: {x:.6f}   (fracao de (sqrt2-1)^2: {x/float(c2):.4f})")
print()
print("  Se a convergencia e' lenta mas real, r=1 NAO vai dar 0.25.")
print("  Entao 'razao = 1/(4r)' falha em r=1 e a coincidencia em r=5,10 e' isso.")
