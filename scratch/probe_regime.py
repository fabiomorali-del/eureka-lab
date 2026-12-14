"""A ANALISE UNIFICADA: porque cada familia vence em seu regime.

Para um kernel de largura w (em u), a matriz R tem:
  lam_k ~ N * phi_k / sum phi   (discretizado)
  - lam1 ~ N * (algo O(1)) se correlacionado / ~N*w com ortogonal
  - numero de modos nao-nulos = PR = span/int(rho^2)

Regimes:
  U: espalhado/ortogonal (w pequeno): lam ~ N w / span CONSTANTE por span/w modos
     => 1/lam = span/(N w); E_min(K) ~ K*span/(N w). Custo LINEAR em K.
  C: concentrado (w grande): lam_1 = N*w/span; cai geometrico rapido
     => E_min(1) = span/(N w) PEQUENO, mas E_min(2) ja' explode.

Crossover: lam_1^U = lam_1^C  =>  N w/span = N span/(int rho^2)
Para sech(t/2): int=4, e a largura efetiva w ~ span/PR = 4
Vamos medir o crossover em funcao de a do triangular, analiticamente.
"""
import numpy as np

def R_kernel(u, rho):
    return rho(u[:,None]-u[None,:])

def lam(rho, span=40.0, N=400, top=6):
    u=np.linspace(0,span,N)
    ev=np.linalg.eigvalsh(R_kernel(u,rho))[::-1]
    return ev[:top], ev[ev>1e-10]

print("="*80)
print("A LEI DO CROSSOVER: varrendo a largura do kernel triangular")
print("="*80)
print("  rho(t)=max(0,1-|t|/a).  int rho^2 = 2a/3.  PR = span*3/(2a)")
print(f"  {'a':>6}{'PR teor':>9}{'PR med':>8}{'lam1':>10}{'lam2':>10}{'E(1)':>9}{'E(2)':>9}{'E(5)':>9}{'E(10)':>9}")
dados=[]
for a in (0.2,0.5,1.0,2.0,4.0,8.0,16.0,32.0):
    rho=lambda t,a=a: np.maximum(0.0,1.0-np.abs(t)/a)
    top,ev=lam(rho)
    PRteo=40.0*3/(2*a); PRmed=(ev.sum()**2)/np.sum(ev**2)
    E=[9*np.sum(1.0/ev[:k]) for k in (1,2,5,10)]
    dados.append((a,PRmed,top[0]))
    print(f"  {a:>6.1f}{PRteo:>9.1f}{PRmed:>8.1f}{top[0]:>10.3f}{top[1]:>10.3f}"
          f"{E[0]:>9.2f}{E[1]:>9.2f}{E[2]:>9.2f}{E[3]:>9.2f}")

print()
print("="*80)
print("A LEI ANALITICA: lam_1 para kernel de largura a")
print("  Para Toeplitz triangular, lam_1 ~ N * (2/3) * a / span * 3 ...")
print("  Simplificando: lam_1 * a ~ const? (testando)")
print("="*80)
print(f"  {'a':>6}{'lam1':>10}{'lam1*a':>10}{'lam1*a/(N*?)':>14}")
for a,p,t in dados:
    print(f"  {a:>6.1f}{t:>10.4f}{t*a:>10.3f}{t*a/400:>14.5f}")
print()
print("  Se lam1*a e' ~const, entao lam1 = C/a. E PR = 3*span/(2a) =>")
print("  lam1 * PR = C/a * 3*span/(2a) = 3*C*span/(2a^2) -- NAO e' const!")
print("  Vamos ver o que e' const:")
print(f"  {'a':>6}{'lam1':>10}{'PR':>8}{'lam1*PR':>11}{'lam1*PR/span':>14}")
for a,p,t in dados:
    print(f"  {a:>6.1f}{t:>10.4f}{p:>8.2f}{t*p:>11.2f}{t*p/40:>14.3f}")
