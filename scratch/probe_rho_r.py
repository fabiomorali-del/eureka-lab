"""#24: A LEI E'  rho * r_min -> 1/4  = Cap([0,1]).

O padrao estava na coluna rho/(1/r):
   1.0  0.312441
   1.2  0.279660
   1.4571 0.270096
   1.8  0.261770
   2.2  0.256436
   2.7  0.253051
   3.2  0.251210
   4.0  0.249680
   5.0  0.248733
   7.0  0.247982
   10.0 0.247669
   15.0 0.247520
-> converge para 0.25 = 1/4 de CIMA, monotonicamente.

Isso NAO e' 1/(4r) exato (que daria 0.25 em todo r). E' o assintotico
rho*r -> 1/4 com correcao de ordem 1/r.

E a razao de convergir para 1/4: Cap([0,L]) = L/4 e o intervalo e' [0,1/r],
logo Cap = 1/(4r). A razao de decaimento POR ORDEM e' a capacidade.

Mas o #23 dizia (sqrt2-1)^2 = 0.171573 para r=1! Contradicao?
NAO: em r=1 a razao medida foi 0.3124, que tambem e' > 0.25.
O (sqrt2-1)^2 = 0.1716 e' o assintotico de Hilbert PURA (expoentes 0..n-1).
Aqui os expoentes vao de 2 a 41 -- o deslocamento muda a constante!
Por isso eu errei no #23: apliquei a constante de Widom de outra familia.

TESTAR: a constante de Widom depende do deslocamento dos expoentes?
    H^(a)_mn = int_0^1 u^(m+a) u^(n+a) du = 1/(m+n+2a+1)
Para a=0: Hilbert classica, (sqrt2-1)^2.
Para a=2 (nosso caso com c=6): ?
"""
import math
import mpmath as mp
mp.mp.dps = 250

def rho_mp(r, n=40, c=6.0):
    rr = mp.mpf(r)
    ms = [mp.mpf(2+i) for i in range(n)]
    M = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            e = ms[i]+ms[j]+c-1
            M[i, j] = rr**(-e)/e
    E, _ = mp.eigsy(M)
    lam = sorted([float(e) for e in E], reverse=True)
    top = lam[0]
    s = [math.sqrt(x) for x in lam if x > 1e-230*top]
    if len(s) < 3: return float('nan')
    rat = [s[k+1]/s[k] for k in range(len(s)-1)]
    return max(rat)

print("="*92)
print("1) rho * r_min -> 1/4 ?  e quao rapido")
print("="*92)
print(f"  {'r_min':>9}{'rho':>13}{'rho*r':>12}{'rho*r - 0.25':>15}"
      f"{'(rho*r-0.25)*r':>17}")
dados=[]
for r in (1.0,1.2,1.5,2.0,2.5,3.2,4.0,5.0,7.0,10.0,15.0,25.0):
    rho = rho_mp(r)
    d = rho*r - 0.25
    dados.append((r,rho,d))
    print(f"  {r:>9.2f}{rho:>13.7f}{rho*r:>12.7f}{d:>15.7f}{d*r:>17.6f}")
print()
print("  Se (rho*r - 0.25)*r for ~constante, entao rho = 1/(4r) + C/r^2.")

print()
print("="*92)
print("2) a constante de Widom DEPENDE do deslocamento a dos expoentes")
print("="*92)
print("  H^(a)_mn = int_0^1 u^(m+a) u^(n+a) du,  m,n = 0..n-1")
print("  razao assintotica para r=1 (sem D), varios a:")
print(f"  {'a':>5}{'rho (r=1)':>14}{'2a+2':>8}{'c efetivo':>11}")
for a in (0,0.5,1,1.5,2,2.5,3):
    n=36
    M = mp.matrix(n,n)
    for i in range(n):
        for j in range(n):
            M[i,j] = 1/(mp.mpf(i)+mp.mpf(j)+2*a+1)
    E,_ = mp.eigsy(M)
    lam = sorted([float(e) for e in E], reverse=True)
    top=lam[0]
    s=[math.sqrt(x) for x in lam if x>1e-230*top]
    rat=[s[k+1]/s[k] for k in range(len(s)-1)]
    print(f"  {a:>5.1f}{max(rat):>14.7f}{2*a+2:>8.0f}{2*a+2:>11.0f}")
print()
print("  (sqrt2-1)^2 = 0.171573 e' o valor em a=0. Se mudar, eu errei no #23")
print("  ao aplicar a constante de outra familia.")

print()
print("="*92)
print("3) nossa familia tem a=2 => qual constante?  E o limite rho*r ->?")
print("="*92)
print("  Se a razao em r=1 (a=2) e' R2, e rho*r -> R2*4/4... medir:")
n=40
M = mp.matrix(n,n)
for i in range(n):
    for j in range(n):
        M[i,j] = 1/(mp.mpf(i)+mp.mpf(j)+5)
E,_ = mp.eigsy(M)
lam = sorted([float(e) for e in E], reverse=True)
top=lam[0]
s=[math.sqrt(x) for x in lam if x>1e-230*top]
rat=[s[k+1]/s[k] for k in range(len(s)-1)]
print(f"  razao maxima em r=1 (Gram pura, a=2, c=6): {max(rat):.7f}")
print(f"  razao medida em r=1 COM D:                0.312441")
print(f"  razao*1 (r=1):                            {max(rat):.7f}")
print(f"  esperado se rho*r->1/4:                   0.25")
print()
print("  Se max(rat) em r=1 != 0.3124, entao a razao em r=1 NAO e' o assintotico")
print("  (a convergencia e' lenta) -- consistente com rho*r -> 1/4 de cima.")
