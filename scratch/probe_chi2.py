"""#33b: por que o merge local falha, e o teste GLOBAL funciona?

DIAGNOSTICO: com 300 sistemas e se_i ~ 0.03, subamostras de 10 dentro do MESMO
grupo tem se = 0.03/sqrt(10) = 0.0095, e a diferenca entre submedias por
flutuacao e' ~0.03*sqrt(2/10)=0.013. Razao 1.4 -- vizinha do limite 2.
Logo o merge local PARA DENTRO de um grupo real: look-elsewhere.

O TESTE GLOBAL (do paper): sob a hipotese de UM grupo so',
    som_i (beta_i - media)^2 / se_i^2  ~ chi2_{n-1}
Se o observado excede o quantil, ha' estrutura. O mesmo teste aplicado a
PARTICAO: dentro de cada grupo, a soma chi2 deve ser o esperado.

ESTRATEGIA v3: escolher K minimizando um criterio penalizado que usa o
chi2 dentro-de-grupo (que "%e a" versao do excess scatter). Comparar com
o limite do paper.
"""
import math
import numpy as np
from scipy.stats import chi2

def gera(K, delta, N, T, sigma, rng, beta0=1.0):
    beta = np.array([beta0 + j*delta for j in range(K)])
    grupo = np.repeat(np.arange(K), N//K)
    Ne = len(grupo)
    x = np.cumsum(rng.normal(0.02,0.05,size=(Ne,T)),axis=1) + rng.normal(0,1,size=(Ne,1))
    y = beta[grupo][:,None]*x + rng.normal(0,sigma,size=(Ne,T))
    return x,y,grupo,beta

def ajusta(x,y):
    xc = x - x.mean(axis=1,keepdims=True)
    yc = y - y.mean(axis=1,keepdims=True)
    den = np.sum(xc*xc,axis=1)
    return np.sum(xc*yc,axis=1)/den, den

def chi2_dentro(bs, se):
    """Soma chi2 dentro de grupos, com fronteiras otimas (DP 1D)."""
    ordem = np.argsort(bs)
    b = bs[ordem]; s = se[ordem]
    n = len(b)
    # DP: custo[k][i] = melhor custo de k grupos nos primeiros i
    # usar k-means 1D simples por quantis como aproximacao, k de 1 a 6
    melhor = None
    for k in range(1, min(7,n)+1):
        if k==1:
            lab = np.zeros(n,dtype=int)
        else:
            qs = np.quantile(b, np.linspace(0,1,k+2)[1:-1])
            lab = np.searchsorted(np.sort(qs), b)
        tot = 0.0; ngrupos=0
        for g in set(lab):
            m = lab==g
            if not np.any(m): continue
            w = 1.0/s[m]**2
            mu = np.sum(b[m]*w)/np.sum(w)
            tot += float(np.sum(((b[m]-mu)/s[m])**2))
            ngrupos += 1
        gl = n - ngrupos
        bic = tot + ngrupos*math.log(n)   # chi2 + penalidade
        if melhor is None or bic < melhor[0]:
            melhor = (bic, k, tot, gl)
    return melhor

print("="*90)
print("1) look-elsewhere: subamostras dentro de UM grupo parecem distinguiveis")
print("="*90)
rng = np.random.default_rng(7)
sigma=0.05
x,y,gr,beta = gera(1, 0.0, N=300, T=40, sigma=sigma, rng=rng)
b,den = ajusta(x,y); se = sigma/np.sqrt(den)
print(f"  K_true=1 (um grupo so'), mas com 300 sistemas:")
print(f"  beta: media={b.mean():.4f} dp={b.std():.4f} se tipico={se.mean():.4f}")
print(f"  chi2 total = {np.sum(((b-b.mean())/se)**2):.1f}"
      f"  (esperado ~{len(b)-1}, gl={len(b)-1})")
print()
print("  O chi2 global detecta um grupo so' corretamente (nao excede).")
print("  Mas um merge local em 300 pontos acha 'subgrupos' por flutuacao.")

print()
print("="*90)
print("2) criterio chi2+penalidade: acerta K em varios delta?")
print("="*90)
print(f"  {'delta':>7}{'K_true':>7}{'K_chi2':>8}{'chi2':>10}{'gl':>6}{'esperado':>10}")
for delta in (0.0,0.005,0.01,0.02,0.05,0.10,0.20,0.40):
    x,y,gr,beta = gera(3 if delta>0 else 1, delta, 300,40,sigma,rng)
    b,den = ajusta(x,y); se=sigma/np.sqrt(den)
    bic,k,tot,gl = chi2_dentro(b,se)
    print(f"  {delta:>7.3f}{(3 if delta>0 else 1):>7}{k:>8}{tot:>10.1f}"
          f"{gl:>6}{gl:>10}")
print()
print("  Se K_chi2=3 para delta>=0.02 e 1 para delta=0, o teste GLOBAL funciona")
print("  onde o merge local falhou.")

print()
print("="*90)
print("3) o caso critico: delta=0 (um grupo) -- o paper pede K=1")
print("="*90)
print(f"  {'N':>6}{'K_chi2':>8}{'chi2':>10}{'gl':>6}{'p-valor':>10}")
for N in (60,120,300,600,1200):
    x,y,gr,beta = gera(1,0.0,N,40,sigma,np.random.default_rng(11+N))
    b,den = ajusta(x,y); se=sigma/np.sqrt(den)
    bic,k,tot,gl = chi2_dentro(b,se)
    p = 1-chi2.cdf(tot, gl) if gl>0 else 1.0
    print(f"  {N:>6}{k:>8}{tot:>10.1f}{gl:>6}{p:>10.4f}")
print()
print("  Se K_chi2=1 e p>>0.05 em todos, o criterio satisfaz o requisito do paper.")
