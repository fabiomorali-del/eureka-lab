"""Medir a razao assintotica COM CUIDADO. Minhas 2 previsoes falharam;
agora so' medicao, n=28, mpmath dps=80, e ver a convergencia em k.

G(r)_mn = a_{m+n}, a_k = r^-(k+5)/(k+5),  m,n = 2..n+1
        = Gram dos monomios s^2..s^(n+1) no intervalo [0, 1/r]  (identidade
          verificada: int_0^{1/r} s^(m+n+4) ds = r^-(m+n+5)/(m+n+5))

Pergunta: razao_k = sigma_(k+1)/sigma_k converge? Para que valor?
E como esse valor depende de r?
"""
import mpmath as mp
mp.mp.dps = 80

def sv_G(r, n):
    ms = [mp.mpf(2+i) for i in range(n)]
    M = mp.matrix(n, n)
    rr = mp.mpf(r)
    for i in range(n):
        for j in range(n):
            e = ms[i]+ms[j]+5
            M[i, j] = rr**(-e)/e
    E, _ = mp.eigsy(M)
    lam = sorted([float(e) for e in E], reverse=True)
    return [mp.sqrt(max(x, mp.mpf('1e-400'))) for x in lam]

print("="*90)
print("razao_k = sigma_(k+1)/sigma_k,  n=28,  para varios r")
print("="*90)
N = 28
res = {}
for r in ('1.0','1.5','2.0','3.2','5.0','10.0'):
    s = sv_G(r, N)
    rr = [float(s[k+1]/s[k]) for k in range(N-1)]
    res[r] = rr
    print(f"  r={r:>5}  k=4:{rr[3]:>9.5f}  k=8:{rr[7]:>9.5f}  "
          f"k=12:{rr[11]:>9.5f}  k=16:{rr[15]:>9.5f}  k=20:{rr[19]:>9.5f}")

print()
print("="*90)
print("a razao CRESCE com k (convergencia lenta) -- ajustar sigma_k ~ C rho^k")
print("="*90)
print(f"  {'r':>6}{'rho (por regressao)':>22}{'1/(rho)':>12}{'1/r^2':>12}"
      f"{'rho*r^2':>12}")
for r, rr in res.items():
    # usar os ultimos valores (assintotico)
    kk = [k for k in range(14, 22)]
    vals = [rr[k] for k in kk]
    rho = sum(vals)/len(vals)  # media dos ultimos
    print(f"  {r:>6}{rho:>22.6f}{1/rho:>12.3f}{1/float(r)**2:>12.5f}"
          f"{rho*float(r)**2:>12.5f}")

print()
print("="*90)
print("HIPOTESE: a razao assimotica e' exatamente (sqrt2-1)^2 / r^2 ?")
print("="*90)
c = (mp.sqrt(2)-1)**2
print(f"  (sqrt2-1)^2 = {mp.nstr(c,12)}")
print(f"  {'r':>6}{'medido':>12}{'c/r^2':>12}{'c/r':>12}{'c':>10}"
      f"{'med/c/r^2':>12}")
for r, rr in res.items():
    kk = [k for k in range(14, 22)]
    rho = sum(rr[k] for k in kk)/len(kk)
    rf = float(r)
    print(f"  {r:>6}{rho:>12.6f}{float(c)/rf**2:>12.6f}{float(c)/rf:>12.6f}"
          f"{float(c):>10.6f}{rho/(float(c)/rf**2):>12.3f}")

print()
print("="*90)
print("HIPOTESE 2: o mapa conforme de [0,1/r]. Capacidade Cap([0,a]) = a/4")
print("="*90)
print("  para [0,1]: Cap=1/4, taxa = (sqrt2-1)^2 = 0.1716")
print("  se a taxa depende so' de Cap, entao taxa(r) = f(Cap) com Cap=1/(4r)")
print(f"  {'r':>6}{'Cap':>10}{'medido':>12}{'medido/Cap^2':>15}"
      f"{'medido/Cap^4':>15}")
for r, rr in res.items():
    kk = [k for k in range(14, 22)]
    rho = sum(rr[k] for k in kk)/len(kk)
    cap = 1/(4*float(r))
    print(f"  {r:>6}{cap:>10.5f}{rho:>12.6f}{rho/cap**2:>15.4f}"
          f"{rho/cap**4:>15.4f}")
print()
print("  (dos dois, qual e' constante? Essa e' a lei.)")
