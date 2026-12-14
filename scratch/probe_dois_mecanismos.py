"""#24: OS DOIS MECANISMOS, derivados em vez de ajustados.

#23 achou: rho_inf ~ min(1/(4r), (sqrt2-1)^2), crossover r*=1.4571.
Mas o erro perto do crossover (3-8%) e a forma min() sao AD HOC.

DERIVACAO. G(r) = Gram dos monomios s^2..s^(n+1) em [0, 1/r].
Ha' DOIS comprimentos no problema:
  L = 1/r     (o intervalo)
  h = 1       (a escala natural dos expoentes -- o "passo" entre monomios e' 1)

Teoria do potencial para Gram de monomios num intervalo [0,L] com expoentes
comecando em 2 (nao em 0): o decaimento e' governado pela razao

    rho = (Cap efetivo)  onde o mapa relevante e' z -> (z/L) nao linear

Concretamente: os monomios s^2, s^3, ... em [0,L] sao, sob s = L*u, os
monomios L^2 u^2, L^3 u^3, ... em [0,1]. Logo

    G(L)_mn = L^(m+n+5) * H0_mn ,   H0 = Gram em [0,1] = 1/(m+n+5)

que e' EXATAMENTE o G = D H D do #21 com D = L^(m+2.5) = r^-(m+2.5).

Entao a razao dos sigma de G e' a razao dos sigma de (D H0 D), e D tem razao
de escala L por passo de m. Portanto o decaimento tem DOIS fatores:
   (a) D: razao L = 1/r por passo     [geometrico, escala]
   (b) H0: razao (sqrt2-1)^2 por passo [geometrico, estrutura de Hilbert]
Se os autovetores fossem localizados em m (o caso L pequeno = r grande), (a)
domina. Se fossem espalhados (r ~ 1), (b) domina.

PREVISAO QUANTITATIVA: nao e' min() -- e' uma INTERPOLACAO. O raio espectral
de um produto (nao comutativo) satura no MAIOR dos dois quando eles sao
separados, e ha' mistura perto. Posso medir o expoente efetivo:

    rho(r) = (1/r)^theta * (sqrt2-1)^(2(1-theta))     ?

Testar: resolver theta de cada medicao e ver se theta varia suavemente de 0
(r pequeno) a 1 (r grande), e se a transicao ocorre em r*.
"""
import math
import mpmath as mp
mp.mp.dps = 250

PHI2 = float((mp.sqrt(2)-1)**2)

def rho_mp(r, n=40):
    rr = mp.mpf(r)
    ms = [mp.mpf(2+i) for i in range(n)]
    M = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            e = ms[i]+ms[j]+5
            M[i, j] = rr**(-e)/e
    E, _ = mp.eigsy(M)
    lam = sorted([float(e) for e in E], reverse=True)
    top = lam[0]
    s = [math.sqrt(x) for x in lam if x > 1e-230*top]
    if len(s) < 3: return float('nan')
    rat = [s[k+1]/s[k] for k in range(len(s)-1)]
    return max(rat)

print("="*92)
print("1) theta efetivo: rho = (1/r)^theta * PHI2^(1-theta) ?")
print("="*92)
print("  Se theta=1: so' escala (D domina). theta=0: so' Hilbert.")
print(f"  {'r_min':>8}{'rho':>12}{'theta':>10}{'1-theta':>10}"
      f"{'rho/1/r':>12}{'rho/PHI2':>12}")
ths=[]
for r in (1.0,1.2,1.4571,1.8,2.2,2.7,3.2,4.0,5.0,7.0,10.0,15.0):
    rho = rho_mp(r)
    # resolver theta: rho = r^-theta PHI2^(1-theta)  =>  ln rho = -theta ln r + (1-theta) ln PHI2
    # ln rho = ln PHI2 - theta (ln r + ln PHI2)
    den = math.log(r) + math.log(PHI2)
    th = (math.log(PHI2) - math.log(rho))/den
    ths.append((r, rho, th))
    print(f"  {r:>8.4f}{rho:>12.6f}{th:>10.4f}{1-th:>10.4f}"
          f"{rho/(1/r):>12.6f}{rho/PHI2:>12.6f}")

print()
print("="*92)
print("2) theta e' monotono suave em r?  (se sim, e' interpolacao fisica)")
print("="*92)
xs=[math.log(t[0]) for t in ths]; ys=[t[2] for t in ths]
n=len(xs); sx=sum(xs); sy=sum(ys); sxx=sum(x*x for x in xs); sxy=sum(x*y for x,y in zip(xs,ys))
b=(n*sxy-sx*sy)/(n*sxx-sx*sx); a=(sy-b*sx)/n
res=[y-(a+b*x) for x,y in zip(xs,ys)]
r2=1-sum(e*e for e in res)/sum((y-sy/n)**2 for y in ys)
print(f"  theta = {a:.4f} + {b:.4f} ln(r)   R^2 = {r2:.5f}")
print(f"  residuo max = {max(abs(e) for e in res):.4f}")
print(f"  theta=0 em r = {math.exp(-a/b):.4f}   (fim do regime Hilbert)")
print(f"  theta=1 em r = {math.exp((1-a)/b):.4f}   (inicio do regime escala)")

print()
print("="*92)
print("3) a previsao MAX() em vez de MIN(): qual acerta mais?")
print("="*92)
print(f"  {'r_min':>8}{'medido':>11}{'min':>11}{'erro%':>9}"
      f"{'max':>11}{'erro%':>9}{'geom':>11}{'erro%':>9}")
for r, rho, th in ths:
    cap = 1/(4*r)
    mn = min(cap, PHI2); mx = max(cap, PHI2)
    gm = math.sqrt(cap*PHI2)
    e1 = abs(rho-mn)/mn*100; e2 = abs(rho-mx)/mx*100; e3 = abs(rho-gm)/gm*100
    print(f"  {r:>8.4f}{rho:>11.6f}{mn:>11.6f}{e1:>9.2f}"
          f"{mx:>11.6f}{e2:>9.2f}{gm:>11.6f}{e3:>9.2f}")
