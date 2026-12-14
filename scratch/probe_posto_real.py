"""O INVARIANTE REAL: posto numerico das deformacoes projetadas.

Achado: 7 modos com s>1e-8*s1, INDEPENDENTE de r_max (10 a 200) e de n (8 a 16).
Isso e' a versao fisica e robusta do que o PR tentava medir.

Verificar:
 (1) estabilidade do posto com o limiar (1e-6..1e-12)
 (2) estabilidade com r_min
 (3) o que muda se mudar o PESO (c=6 e' o correto)
 (4) o que muda se mudar a base do modelo (span{r^1.5,1})
"""
import numpy as np

def posto(RMIN,RMAX,N,C_W,ms,limiar=1e-8,base_pow=1.5):
    r=np.geomspace(RMIN,RMAX,N); w=r**(-C_W)
    X=np.column_stack([r**base_pow,np.ones_like(r)])
    A=X.T@(X*w[:,None])
    T=[]
    for m in ms:
        t=r**(-float(m)); b=np.linalg.solve(A,X.T@(t*w)); T.append(t-X@b)
    T=np.column_stack(T)
    s=np.linalg.svd(np.sqrt(w)[:,None]*T,compute_uv=False)
    return int(np.sum(s>limiar*s[0])), s

ms=np.arange(2,18)
print("="*84)
print("1) ESTABILIDADE DO POSTO COM O LIMIAR")
print("="*84)
print(f"  {'limiar':>9}" + "".join(f"{'r_max='+str(int(x)):>12}" for x in (10,50,200,1000)))
for lim in (1e-4,1e-6,1e-8,1e-10,1e-12):
    linha=""
    for rmax in (10,50,200,1000):
        p,_=posto(3.2,rmax,800,6.0,ms,lim)
        linha+=f"{p:>12}"
    print(f"  {lim:>9.0e}{linha}")

print()
print("="*84)
print("2) ESTABILIDADE COM r_min")
print("="*84)
print(f"  {'r_min':>8}" + "".join(f"{'r_max='+str(int(x)):>12}" for x in (50,200,1000)))
for rmin in (1.5,2.0,3.2,5.0):
    linha=""
    for rmax in (50,200,1000):
        p,_=posto(rmin,rmax,800,6.0,ms)
        linha+=f"{p:>12}"
    print(f"  {rmin:>8.1f}{linha}")

print()
print("="*84)
print("3) DEPENDE DO PESO? (c=6 e' o correto fisico)")
print("="*84)
print(f"  {'c':>4}{'posto':>8}{'s1/s_n':>13}")
for c in (0,2,4,6,8,10):
    p,s=posto(3.2,200.0,800,c,ms)
    print(f"  {c:>4}{p:>8}{s[0]/s[-1]:>13.2e}")

print()
print("="*84)
print("4) DEPENDE DA BASE DO MODELO?")
print("="*84)
print(f"  {'base':>16}{'posto':>8}{'s1/s_n':>13}")
for pw,nome in ((1.5,"span{r^1.5,1}"),(0.5,"span{r^0.5,1}"),(3.0,"span{r^3,1}"),(1.0,"span{r,1}")):
    p,s=posto(3.2,200.0,800,6.0,ms,base_pow=pw)
    print(f"  {nome:>16}{p:>8}{s[0]/s[-1]:>13.2e}")

print()
print("="*84)
print("5) O POSTO CRESCE COM O NUMERO DE ORDENS DISPONIVEIS?")
print("="*84)
print("  (se satura, ha um teto de informacao; se cresce, nao ha)")
print(f"  {'n ordens':>10}{'posto (1e-8)':>15}{'posto (1e-11)':>15}")
for n in (8,12,16,24,40,80):
    ms2=np.arange(2,2+n)
    p8,_=posto(3.2,200.0,1000,6.0,ms2,1e-8)
    p11,_=posto(3.2,200.0,1000,6.0,ms2,1e-11)
    print(f"  {n:>10}{p8:>15}{p11:>15}")
