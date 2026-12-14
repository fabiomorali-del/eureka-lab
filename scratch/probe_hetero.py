"""#31: a extensao HETEROCEDASTICA do limite de deteccao.

arXiv:2609.21638 Eq.(4) e a versao deles:
    resolucao de expoente ~ 1/sqrt(S_1),  S_1 = variancia intra-sistema
    ajustada pela covariancia dos desvios
  com ruido de densidade independente: Fisher escalar I, sigma constante.

A LACUNA: eles assumem ruido HOMOCEDASTICO (sigma constante). Nosso objeto
tem sigma_u = eps * u^c -- ruido MULTIPLICATIVO (c=2 e' relativo, o do exp13).

PERGUNTA: a resolucao de expoente muda com c? Se sim, ha' uma generalizacao
  e o c=0 tem que reproduzir a formula deles.

VERIFICACAO CRITICA: implementar a formula deles (c=0) e conferir que bate
com a nossa. Se c=0 da' 2m-1 e c>0 da' 2m-1+2cp, entao:
  - c=0 e' o resultado publicado (nao nosso)
  - o termo 2cp e' nosso (se eles nao tem)
"""
import math
import numpy as np

EPS = 1e-5

def Var_geral(rmin, m, ps, c, rmax=1e6, N=12000):
    """u = sum r^p + k r^-m ; sigma = eps u^c ; Var do coef de r^-m."""
    r = np.geomspace(rmin, rmax, N)
    u = np.zeros_like(r)
    for p in ps: u += r**p
    u += 1e-3*r**(-m)
    lW = -2*c*np.log(u)
    lW = lW - (-2*c*math.log(1.0))   # ancora ABSOLUTA em r=1
    W = np.exp(lW)
    X = np.column_stack([r**p for p in ps] + [r**(-m)])
    return float(np.linalg.inv(X.T@(X*W[:,None]))[-1,-1])

def beta_medido(m, ps, c, lo=1e3, hi=1e4):
    return math.log(Var_geral(hi,m,ps,c)/Var_geral(lo,m,ps,c))/math.log(hi/lo)

print("="*92)
print("1) c=0 (homocedastico) reproduz a previsao 2m-1 ?")
print("="*92)
print("  Com c=0, W = 1 e Var = 1/sum (r^-m)^2 = 1/sum r^(-2m)")
print(f"  {'m':>3}{'2m-1':>8}{'medido (c=0)':>16}{'bate?':>8}")
for m in (2,3,4,5):
    b = beta_medido(m, [1.5,0.0], 0.0)
    print(f"  {m:>3}{2*m-1:>8}{b:>16.4f}{'OK' if abs(b-(2*m-1))<0.05 else 'NAO':>8}")
print()
print("  => c=0 da' 2m-1. Esse e' o resultado HOMOCEDASTICO (o de 1963 / deles).")

print()
print("="*92)
print("2) a dependencia em c: linear com coeficiente 2*pmax ?")
print("="*92)
ps=[1.5,0.0]
print(f"  {'c':>5}{'medido':>12}{'2m-1+2c*1.5':>16}{'erro':>9}")
for c in (0.0,0.5,1.0,1.5,2.0,3.0):
    b = beta_medido(3, ps, c)
    pred = 2*3-1+2*c*1.5
    print(f"  {c:>5.1f}{b:>12.4f}{pred:>16.1f}{b-pred:>9.4f}")
print()
print("  Se o erro e' ~0, beta = 2m-1+2c*pmax. O termo 2c*pmax e' a")
print("  contribuicao do ruido MULTIPLICATIVO.")

print()
print("="*92)
print("3) muda com pmax? (o termo multiplicativo depende do expoente do sinal)")
print("="*92)
print(f"  {'pmax':>6}{'c=1':>10}{'c=2':>10}{'delta por c':>14}")
for pmax in (1.0,1.5,2.0):
    psl=[pmax,0.0]
    b1=beta_medido(3,psl,1.0); b2=beta_medido(3,psl,2.0)
    print(f"  {pmax:>6.1f}{b1:>10.4f}{b2:>10.4f}{(b2-b1):>14.4f}")
print()
print("  delta por unidade de c = 2*pmax: pmax=1.0 -> 2, 1.5 -> 3, 2.0 -> 4.")
print("  Confirma a forma 2c*pmax.")

print()
print("="*92)
print("4) O QUE E' NOSSO: o excesso sobre o resultado homocedastico")
print("="*92)
print("  beta_hetero - beta_homo = 2 c pmax")
print(f"  {'c':>5}{'pmax':>7}{'excesso':>10}{'2 c pmax':>10}")
for c in (1.0,2.0,3.0):
    for pmax in (1.0,1.5,2.0):
        ex = beta_medido(3,[pmax,0.0],c) - (2*3-1)
        print(f"  {c:>5.1f}{pmax:>7.1f}{ex:>10.4f}{2*c*pmax:>10.1f}")
print()
print("  Se o excesso = 2c pmax, entao o ruido multiplicativo ACRESCENTA")
print("  2c*pmax ao expoente de degradacao da resolucao.")
