"""#34d: o 5/8 era UMA seed por delta. Repetir com replicas.

LICao L85: verificar contra o mesmo objeto nao e' validar; e aqui, medir com
UMA realizacao nao e' medir. 20 replicas por delta, com seed differente.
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

def p_global(b, se):
    if len(b) < 4: return 1.0
    w=1.0/se**2; mu=np.sum(b*w)/np.sum(w)
    c=float(np.sum(((b-mu)/se)**2)); gl=len(b)-1
    return float(1.0-chi2dist.cdf(c,gl))

def melhor_corte(b, se):
    n=len(b)
    if n<4: return None
    w=1.0/se**2; melhor=None
    for i in range(2,n-1):
        wa=w[:i].sum(); wb=w[i:].sum()
        ma=np.sum(b[:i]*w[:i])/wa; mb=np.sum(b[i:]*w[i:])/wb
        stat=(ma-mb)**2/(1.0/wa+1.0/wb)
        if melhor is None or stat>melhor[0]: melhor=(stat,i)
    return melhor[1] if melhor else None

def divide(b,se,alpha,estado):
    estado[0]+=1
    if p_global(b,se) > alpha/max(1,estado[0]) or len(b)<8:
        return [b]
    i=melhor_corte(b,se)
    if i is None: return [b]
    return divide(b[:i],se[:i],alpha,estado)+divide(b[i:],se[i:],alpha,estado)

def estima(Kt,delta,N,T,sigma,seed,alpha):
    rng=np.random.default_rng(seed)
    x,y,gr,beta=gera(Kt,delta,N,T,sigma,rng)
    b,den=ajusta(x,y); se=sigma/np.sqrt(den)
    o=np.argsort(b); b=b[o]; se=se[o]
    return len(divide(b,se,alpha,[0]))

sigma=0.05
REP=20
print("="*96)
print(f"REPLICAS: {REP} por delta, N=300, T=40, sigma={sigma}")
print("="*96)
print()
print(f"  {'delta':>7}{'K_true':>7}{'K_medio':>9}{'dp':>7}{'moda':>6}"
      f"{'freq=1':>8}{'freq=2':>8}{'freq=3':>8}{'freq>3':>8}")
res=[]
for delta in (0.0,0.005,0.01,0.015,0.02,0.05,0.10,0.20,0.40):
    Kt = 3 if delta>0 else 1
    Ks=[estima(Kt,delta,300,40,sigma,1000+i,0.05) for i in range(REP)]
    Ks=np.array(Ks)
    f1=np.mean(Ks==1); f2=np.mean(Ks==2); f3=np.mean(Ks==3); f4=np.mean(Ks>3)
    from collections import Counter
    moda=Counter(Ks).most_common(1)[0][0]
    print(f"  {delta:>7.3f}{Kt:>7}{Ks.mean():>9.2f}{Ks.std():>7.2f}"
          f"{moda:>6}{f1:>8.2f}{f2:>8.2f}{f3:>8.2f}{f4:>8.2f}")
    res.append({"delta":delta,"K_true":Kt,"K_medio":float(Ks.mean()),
                "dp":float(Ks.std()),"moda":moda,
                "freq":{"1":float(f1),"2":float(f2),"3":float(f3),">3":float(f4)}})

print()
print("="*96)
print("LEITURA")
print("="*96)
print("  Requisito do paper: para delta ABAIXO do limite, devolver 1 lei.")
print("  Um metodo util tem freq=1 alta em delta pequeno e freq=3 alta em")
print("  delta grande. Se a moda for 1 nos pequenos e 3 nos grandes, funciona")
print("  no sentido que o paper pede (mesmo errando o numero exato no meio).")
print()
for r in res:
    alvo = "1" if r["delta"]<0.015 else "3"
    ok = "OK " if r["moda"]==(1 if alvo=="1" else 3) else "X  "
    print(f"  {ok} delta={r['delta']:.3f}  moda={r['moda']}  "
          f"(alvo {alvo})  K_medio={r['K_medio']:.2f}")

import json, os
os.makedirs("resultados",exist_ok=True)
json.dump({"replicas":REP,"N":300,"T":40,"sigma":sigma,"resultado":res},
          open("resultados/resultado_34.json","w"),indent=2)
print("\n  gravado: resultados/resultado_34.json")
