"""HANKEL + MOMENTOS: a interpretacao certa e a discrepancia #20 vs #21.

DESCOBERTA 1: G e' HANKEL (G_mn depende so de m+n). Confirmado.

DESCOBERTA 2: a identidade integral. 1/(k+c-1) = int_0^1 t^(k+c-2) dt, logo

    a_k = r_min^-(k+c-1)/(k+c-1) = int_0^1 (t/r_min)^(k+c-2) r_min^-1 dt

e portanto G_mn = <f_m, f_n> com f_m(t) = (t/r_min)^(m+alpha), alpha=(c-2)/2.
Ou seja: G e' a GRAM DE MONOMIOS NO INTERVALO [0,1] com a medida de Lebesgue,
depois de um escalonamento diagonal. H_mn = int_0^1 u^(m+2) u^(n+2) du.

DESCOBERTA 3 (a discrepancia): o #20 mediu posto=7 num objeto DIFERENTE --
o problema PROJETADO no ortogonal de span{r^1.5, 1} com peso r^-6, numa grade
finita em [3.2, 200]. O #21/#22 usam a Gram NAO PROJETADA integrada ao
infinito. Sao matrizes diferentes e o "7" nao vale para a segunda.

A TEORIA CERTA: capacidade logaritmica. Para a Gram dos monomios
1,z,...,z^(n-1) num compacto K com medida, os valores singulares decaem como
    sigma_n ~ Cap(K)^n
e Cap([0,1]) = 1/4. Entao a razao por ordem tende a 1/4 (vezes o fator de D,
se D fosse escalar -- mas nao e', entao L67 se aplica e o numero tem que sair
do calculo, nao do produto).

Testar: a razao sigma_(k+1)/sigma_k de G(r_min) -> ?
"""
import numpy as np

C_W = 6.0

def G(rmin, n, c=C_W, m0=2.0):
    ms = np.arange(m0, m0+n)
    e = ms[:,None] + ms[None,:] + c - 1.0
    return rmin**(-e)/e

def svs(rmin, n):
    return np.linalg.svd(G(rmin, n), compute_uv=False)

print("="*84)
print("1) confirmar: H_mn = int_0^1 u^(m+2) u^(n+2) du")
print("="*84)
n = 6
H = 1.0/(np.arange(2,2+n)[:,None]+np.arange(2,2+n)[None,:]+5.0)
Hg = np.array([[__import__('scipy.integrate',fromlist=['quad']).quad(
    lambda u: u**(m+2)*u**(k+2), 0, 1)[0] for k in range(2,2+n)] for m in range(2,2+n)])
print(f"  max|H_analitica - H_integral| = {np.max(np.abs(H-Hg)):.3e}")
print("  => H e' a Gram dos monomios u^2..u^(n+1) em [0,1] com Lebesgue.")

print()
print("="*84)
print("2) a razao sigma_(k+1)/sigma_k e' o que, entao?")
print("="*84)
print("  Cap([0,1]) = 1/4 = 0.25. Para D escalar a razao seria 0.25.")
print("  D nao e' escalar (L67), entao medir e comparar:")
print(f"  {'r_min':>7}{'razao k=10':>13}{'k=14':>10}{'k=18':>10}"
      f"{'1/(4r)':>10}{'1/(4r)^?':>11}")
for rmin in (2.0, 3.2, 5.0, 10.0):
    s = svs(rmin, 22)
    rr = s[1:]/s[:-1]
    print(f"  {rmin:>7.1f}{rr[9]:>13.5f}{rr[13]:>10.5f}{rr[17]:>10.5f}"
          f"{1/(4*rmin):>10.5f}{np.log(rr[17])/np.log(1/(4*rmin)):>11.2f}")
print()
print("  A razao NAO e' 1/(4r). A congruencia D H D (L67) impede o produto.")
print("  Mas o expoente geometrico deve ser o mesmo: medir por regressao.")

print()
print("="*84)
print("3) expoente geometrico: ln sigma_k vs k")
print("="*84)
for rmin in (2.0, 3.2, 5.0):
    s = svs(rmin, 24)
    k = np.arange(len(s))
    ok = s > 1e-15*s[0]
    A = np.column_stack([np.ones(ok.sum()), k[ok]])
    co,*_ = np.linalg.lstsq(A, np.log(s[ok]), rcond=None)
    print(f"  r_min={rmin:>4.1f}: sigma_k ~ exp({co[1]:.4f} k), "
          f"razao={np.exp(co[1]):.5f},  1/(4r)={1/(4*rmin):.5f}, "
          f"1/(4r)^2={1/(4*rmin)**2:.5f}")

print()
print("="*84)
print("4) DISCREPANCIA #20 vs #21: objetos diferentes")
print("="*84)
print("  #20: projetado em ortogonal de span{r^1.5,1}, peso r^-6, grade [3.2,200]")
print("  #21: NAO projetado, integral [r_min, inf).  Sao matrizes distintas.")
print()
def posto_projetado(rmin, rmax, nord, N=1200, c=C_W, base=1.5):
    r = np.geomspace(rmin, rmax, N); w = r**(-c)
    X = np.column_stack([r**base, np.ones_like(r)])
    A = X.T @ (X*w[:,None]); T=[]
    for m in np.arange(2, 2+nord):
        t = r**(-float(m)); b = np.linalg.solve(A, X.T@(t*w)); T.append(t-X@b)
    s = np.linalg.svd(np.sqrt(w)[:,None]*np.column_stack(T), compute_uv=False)
    return int(np.sum(s > 1e-8*s[0]))
print(f"  {'r_min':>7}{'posto PROJETADO (#20)':>23}{'posto NAO projetado':>21}")
for rmin in (2.0, 3.2, 5.0):
    p1 = posto_projetado(rmin, 200.0, 20)
    s = svs(rmin, 20)
    p2 = int(np.sum(s > 1e-8*s[0]))
    print(f"  {rmin:>7.1f}{p1:>23}{p2:>21}")
print()
print("  => o 7 do #20 era do objeto PROJETADO. Para a Gram crua o posto e' 3.")
print("  O #22 (lei de variancia) vale para a Gram CRUA -- la' nao ha projetor,")
print("  entao a identidade G = D H D e' exata. Consistente.")
print("  Mas qualquer numero de 'posto' do #20 NAO se transporta para #21/#22.")
