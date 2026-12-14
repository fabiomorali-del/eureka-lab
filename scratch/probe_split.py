"""#34c: split recursivo com o teste GLOBAL validado + Bonferroni.

A IDEIA
-------
O #33v2 falhou porque comparava PARES com um limite de UMA comparacao
(look-elsewhere, L99). Mas o teste GLOBAL e' calibrado: sob H0,
chi2 ~ chi2_{n-1} e p e' uniforme. Entao posso usar o teste global como
bloco de construcao, com correcao explicita para as comparacoes.

ALGORITMO
  divide(S, alpha):
    p = p_valor_do_teste_global(S)       # H0: S e' um grupo so'
    se p > alpha/(1+#divisoes_ja_feitas): return [S]   # nao dividir
    escolhe o CORTE que maximiza o chi2 entre-grupos (scan 1D)
    return divide(esq) + divide(dir)

CORRECAO: alfa_efetivo = alpha / (numero de nos da arvore ate agora).
E' Bonferroni sobre os testes efetivamente realizados.

Vou testar alpha=0.05 e alpha=0.001, e medir acerto em K.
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
    """H0: todos os pontos de b sao UM grupo. p-valor do excess scatter."""
    if len(b) < 4:
        return 1.0
    w = 1.0/se**2
    mu = np.sum(b*w)/np.sum(w)
    c = float(np.sum(((b-mu)/se)**2))
    gl = len(b)-1
    return float(1.0-chi2dist.cdf(c,gl))

def melhor_corte(b, se):
    """Corte que maximiza a separacao entre as duas medias ponderadas."""
    n=len(b)
    if n<4: return None
    w=1.0/se**2
    melhor=None
    for i in range(2, n-1):
        wa=w[:i].sum(); wb=w[i:].sum()
        ma=np.sum(b[:i]*w[:i])/wa; mb=np.sum(b[i:]*w[i:])/wb
        # estatistica: diferenca padronizada
        stat=(ma-mb)**2/(1.0/wa+1.0/wb)
        if melhor is None or stat>melhor[0]:
            melhor=(stat,i)
    return melhor[1] if melhor else None

def divide(b, se, alpha, estado):
    estado[0]+=1
    p=p_global(b,se)
    alfa_ef = alpha/max(1, estado[0])
    if p>alfa_ef or len(b)<8:
        return [b]
    i=melhor_corte(b,se)
    if i is None: return [b]
    return divide(b[:i],se[:i],alpha,estado)+divide(b[i:],se[i:],alpha,estado)

print("="*92)
print("SPLIT RECURSIVO COM TESTE GLOBAL + BONFERRONI")
print("="*92)
sigma=0.05
for alpha in (0.05, 0.001):
    print()
    print(f"  alpha = {alpha}")
    print(f"  {'delta':>7}{'K_true':>7}{'K_est':>7}{'acerto':>8}")
    ok=0; tot=0
    for delta in (0.0,0.005,0.01,0.02,0.05,0.10,0.20,0.40):
        Kt = 3 if delta>0 else 1
        rng=np.random.default_rng(2026+int(delta*1000))
        x,y,gr,beta=gera(Kt,delta,300,40,sigma,rng)
        b,den=ajusta(x,y); se=sigma/np.sqrt(den)
        o=np.argsort(b); b=b[o]; se=se[o]
        estado=[0]
        grupos=divide(b,se,alpha,estado)
        K=len(grupos)
        # esperado: 1 se delta<0.02, 3 caso contrario
        esp = 1 if delta<0.02 else 3
        acc = "OK" if K==esp else "X"
        print(f"  {delta:>7.3f}{Kt:>7}{K:>7}{acc:>8}")
        tot+=1; ok+=(K==esp)
    print(f"  acertos: {ok}/{tot}")

print()
print("="*92)
print("O QUE ISSO DIZ")
print("="*92)
print("  Se acertar em alpha pequeno: o teste global + Bonferroni conta grupos.")
print("  Se der K grande demais: a recursao ainda sofre look-elsewhere (o corte")
print("  otimo e' escolhido entre n cortes -- cada um e' uma comparacao).")
print("  Se der K=1 sempre: o Bonferroni e' conservador demais e nao divide.")
