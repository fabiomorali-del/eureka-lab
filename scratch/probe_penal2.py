"""#34b: por que o criterio de ganho falha -- e o que o chi2 realmente mede.

DIAGNOSTICO DO #33v3/#34a
-------------------------
O criterio de ganho deu K=7 para K_true=1 e K=2 para K_true=3. Ou seja:
ERRADO NOS DOIS SENTIDOS. Nao e' uma penalidade mal calibrada -- e' o
estatistico que nao informa K.

Por que? chi2_dentro mede "quanto as medias de grupo diferem, pesado por se".
MAS eu particiono por QUANTIS do beta ordenado. Com k grupos, cada grupo tem
n/k pontos. O chi2 dentro cai porque agrupei vizinhos, nao porque achei K.

Teste decisivo: se eu particionar ALEATORIAMENTE (nao por quantis), o chi2
dentro tambem cai com k? Se cair, o chi2 nao distingue estrutura de
particao arbitraria -> o estatistico e' inutil para K.

Esse e' o teste que eu devia ter feito primeiro.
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

def chi2_part(b, se, lab):
    tot=0.0; ng=0
    for g in np.unique(lab):
        m = lab==g
        if np.sum(m)<1: continue
        w=1.0/se[m]**2
        mu=np.sum(b[m]*w)/np.sum(w)
        tot+=float(np.sum(((b[m]-mu)/se[m])**2)); ng+=1
    return tot, ng

sigma=0.05
print("="*92)
print("1) O TESTE DECISIVO: particao por QUANTIS vs ALEATORIA")
print("="*92)
print("  Se o chi2 cai igual nos dois casos, ele NAO mede estrutura.")
print()
print(f"  {'delta':>7}{'K_true':>7}{'chi2 quant':>12}{'chi2 aleat':>12}{'razao':>8}")
for delta in (0.0, 0.05, 0.20, 0.40):
    Kt = 3 if delta>0 else 1
    rng=np.random.default_rng(2026)
    x,y,gr,beta = gera(Kt,delta,300,40,sigma,rng)
    b,den=ajusta(x,y); se=sigma/np.sqrt(den)
    n=len(b)
    q=np.quantile(b,np.linspace(0,1,5)[1:-1])   # k=3 por quantis
    lq=np.searchsorted(np.sort(q),b)
    la=rng.permutation(np.repeat(np.arange(3),n//3))
    la=np.concatenate([la,np.zeros(n-len(la),dtype=int)])
    cq,_=chi2_part(b,se,lq); ca,_=chi2_part(b,se,la)
    print(f"  {delta:>7.3f}{Kt:>7}{cq:>12.1f}{ca:>12.1f}{cq/ca:>8.3f}")
print()
print("  >>> se raz~1.0, o chi2 por quantis NAO supera particao aleatoria")
print("      -> chi2_dentro nao e' um detector de estrutura. FIM DA VIA.")

print()
print("="*92)
print("2) o unico estatistico que o paper usa: EXCESS SCATTER GLOBAL")
print("="*92)
print("  chi2 sob H0 (1 grupo) = sum ((beta - media)/se)^2, gl=n-1")
print("  Se o observado for ~gl, NAO ha' estrutura. Se exceder muito, ha'.")
print()
print(f"  {'delta':>7}{'K_true':>7}{'chi2':>10}{'gl':>6}{'chi2/gl':>9}{'p':>10}{'veredito':>12}")
for delta in (0.0,0.005,0.01,0.02,0.05,0.10,0.20):
    Kt = 3 if delta>0 else 1
    rng=np.random.default_rng(2026+int(delta*1000))
    x,y,gr,beta = gera(Kt,delta,300,40,sigma,rng)
    b,den=ajusta(x,y); se=sigma/np.sqrt(den)
    w=1.0/se**2
    mu=np.sum(b*w)/np.sum(w)
    c=float(np.sum(((b-mu)/se)**2)); gl=len(b)-1
    p=1-chi2dist.cdf(c,gl)
    v="ESTRUTURA" if p<0.05 else "1 grupo"
    print(f"  {delta:>7.3f}{Kt:>7}{c:>10.1f}{gl:>6}{c/gl:>9.3f}{p:>10.4f}{v:>12}")
print()
print("  Este e' o teste do paper. Ele responde SIM/NAO, nao QUANTOS.")
print("  O numero de grupos continua NAO estimavel com o que eu tenho.")
