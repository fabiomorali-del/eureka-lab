"""#34: a penalidade correta para chi2 como seletor de K.

O QUE FALHOU NO #33: minimizar chi2_dentro + k*log(n). Nunca acerta.
  chi2 cai de 294 para 0 quando k: 1 -> n
  k*log(n) sobe para ~34
  a penalidade nunca compensa.

A DERIVACAO
-----------
Sob H0 (k grupos corretos), chi2_dentro ~ chi2_{n-k}. Se eu AUMENTAR k de k
para k+1, gano em chi2 mas perco graus de liberdade. O ganho esperado de
chi2 por grupo extra e' ~ o gl consumido, i.e. 1. Mas o ganho ALEATORIO
tem desvio padrao sqrt(2*gl).

Criterio de parada natural: pare de aumentar k quando o ganho observado
de chi2 for menor que o ganho esperado SOB H0 mais z desvios.

  ganho = chi2(k) - chi2(k+1)     (positivo: k+1 grupos explicam melhor)
  esperado sob H0: ganho ~ chi2_1 (1 gl), media 1, dp sqrt(2)
  pare quando ganho < 1 + z*sqrt(2)

Isso NAO e' BIC. E' um teste de razao de verossimilhanca com um grau de
liberdade por comparacao. Testar.

ALTERNATIVA: AIC-penalidade correta para chi2 e' 2*k (cada grupo custa 2
parametros: media e alocacao? ou 1: a media). Testar 1*k, 2*k, e
k*log(gl) e a versao com z.
"""
import math
import numpy as np
from scipy.stats import chi2 as chi2dist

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

def particao(b, k):
    """k grupos 1D por quantis (deterministico)."""
    if k <= 1:
        return np.zeros(len(b), dtype=int)
    qs = np.quantile(b, np.linspace(0,1,k+2)[1:-1])
    return np.searchsorted(np.sort(qs), b)

def chi2_de_particao(b, se, lab):
    tot = 0.0; ng = 0
    for g in np.unique(lab):
        m = lab == g
        if np.sum(m) < 1: continue
        w = 1.0/se[m]**2
        mu = np.sum(b[m]*w)/np.sum(w)
        tot += float(np.sum(((b[m]-mu)/se[m])**2))
        ng += 1
    return tot, ng

def tabela(b, se, kmax=8):
    """chi2 e gl para cada k."""
    out = []
    for k in range(1, min(kmax, len(b))+1):
        lab = particao(b, k)
        tot, ng = chi2_de_particao(b, se, lab)
        out.append((k, tot, len(b)-ng, ng))
    return out

def k_por_ganho(b, se, z=2.0, kmax=8):
    """A DERIVACAO: pare quando o ganho de chi2 < 1 + z*sqrt(2)."""
    tab = tabela(b, se, kmax)
    for i in range(len(tab)-1):
        ganho = tab[i][1] - tab[i+1][1]
        if ganho < 1.0 + z*math.sqrt(2.0):
            return tab[i][0]
    return tab[-1][0]

def k_por_penal(b, se, c=1.0, kmax=8):
    tab = tabela(b, se, kmax)
    melhor = None
    for (k, tot, gl, ng) in tab:
        val = tot + c*k
        if melhor is None or val < melhor[0]:
            melhor = (val, k)
    return melhor[1]

print("="*92)
print("1) varias penalidades + o criterio de ganho (derivado)")
print("="*92)
sigma=0.05
rng=np.random.default_rng(2026)
print(f"  {'delta':>7}{'K_true':>7}{'ganho':>7}{'c=1':>6}{'c=2':>6}"
      f"{'c=log n':>9}{'c=2log gl':>11}")
for delta in (0.0,0.01,0.02,0.05,0.10,0.20,0.40):
    Kt = 3 if delta>0 else 1
    x,y,gr,beta = gera(Kt,delta,300,40,sigma,rng)
    b,den = ajusta(x,y); se=sigma/np.sqrt(den)
    n=len(b)
    print(f"  {delta:>7.3f}{Kt:>7}{k_por_ganho(b,se):>7}"
          f"{k_por_penal(b,se,1.0):>6}{k_por_penal(b,se,2.0):>6}"
          f"{k_por_penal(b,se,math.log(n)):>9}"
          f"{k_por_penal(b,se,2*math.log(n)):>11}")
print()
print("  Alvo: 1 para delta=0, 3 para delta>=0.02.")

print()
print("="*92)
print("2) o criterio de ganho acerta em N grande? (delta=0, deve dar 1)")
print("="*92)
print(f"  {'N':>6}{'ganho':>8}{'c=1':>6}{'c=2':>6}")
ok=0; tot=0
for N in (60,120,300,600,1200):
    rng2=np.random.default_rng(11+N)
    x,y,gr,beta = gera(1,0.0,N,40,sigma,rng2)
    b,den=ajusta(x,y); se=sigma/np.sqrt(den)
    g=k_por_ganho(b,se); c1=k_por_penal(b,se,1.0); c2=k_por_penal(b,se,2.0)
    print(f"  {N:>6}{g:>8}{c1:>6}{c2:>6}")
    tot+=1; ok += (g==1)
print(f"  ganho acerta {ok}/{tot} para K_true=1")

print()
print("="*92)
print("3) e para K_true=3 com delta grande? (N varia)")
print("="*92)
print(f"  {'N':>6}{'ganho':>8}{'c=1':>6}{'c=2':>6}")
ok3=0; tot3=0
for N in (60,120,300,600,1200):
    rng2=np.random.default_rng(77+N)
    x,y,gr,beta = gera(3,0.30,N,40,sigma,rng2)
    b,den=ajusta(x,y); se=sigma/np.sqrt(den)
    g=k_por_ganho(b,se); c1=k_por_penal(b,se,1.0); c2=k_por_penal(b,se,2.0)
    print(f"  {N:>6}{g:>8}{c1:>6}{c2:>6}")
    tot3+=1; ok3 += (g==3)
print(f"  ganho acerta {ok3}/{tot3} para K_true=3")
