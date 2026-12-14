"""O CUSTO REAL de identificar K ordens, e o CROSSOVER.

Seja R a matriz de correlacao. Autovalores lam_k = variancia do modo k.
Para identificar K modos distintos com SNR z cada:
    c_k * sqrt(lam_k) >= z   =>   c_k >= z/sqrt(lam_k)
    Energia minima: E_min(K) = z^2 * sum_{k=1..K} 1/lam_k

A familia e' MELHOR se E_min(K) e' MENOR (menos sinal necessario).

Lei de potencia: lam decai geometricamente apos ~PR modos => 1/lam explode
Triangular estreito: lam ~ const => 1/lam cresce linear => CROSSOVER
"""
import numpy as np

def R_kernel(u, rho):
    return rho(u[:,None]-u[None,:])

def custo(rho, span=40.0, N=400, z=3.0, Kmax=None):
    u=np.linspace(0,span,N)
    R=R_kernel(u,rho)
    ev=np.linalg.eigvalsh(R)[::-1]
    ev=ev[ev>1e-10]
    Kmax=Kmax or min(len(ev),60)
    E=np.array([z*z*np.sum(1.0/ev[:k]) for k in range(1,Kmax+1)])
    return E, ev

cands={
 "potencias sech(t/2)": lambda t: 1/np.cosh(t/2),
 "triang a=2":          lambda t: np.maximum(0,1-np.abs(t)/2),
 "triang a=1":          lambda t: np.maximum(0,1-np.abs(t)),
 "triang a=0.5":        lambda t: np.maximum(0,1-2*np.abs(t)),
}
print("="*84)
print("E_min(K) = z^2 sum 1/lam_k  -- energia para identificar K modos (z=3)")
print("="*84)
Ks=[1,2,3,5,8,12,20,30,40,50]
res={}
for k,f in cands.items():
    E,_=custo(f,Kmax=max(Ks))
    res[k]={K:E[K-1] for K in Ks if K<=len(E)}
print(f"  {'familia':<22}" + "".join(f"{'K='+str(K):>10}" for K in Ks))
for k in cands:
    linha="".join(f"{res[k][K]:>10.1f}" if K in res[k] else f"{'-':>10}" for K in Ks)
    print(f"  {k:<22}{linha}")

print()
print("="*84)
print("O CROSSOVER: para cada K, qual familia e' a mais barata?")
print("="*84)
print(f"  {'K':>4}{'melhor familia':<24}{'E_min':>10}{'2a melhor':<22}{'E_min':>10}{'razao':>8}")
for K in Ks:
    disp=[(v[K],k) for k,v in res.items() if K in v]
    if len(disp)<2: continue
    disp.sort()
    print(f"  {K:>4}{disp[0][1]:<24}{disp[0][0]:>10.1f}"
          f"{disp[1][1]:<22}{disp[1][0]:>10.1f}{disp[1][0]/disp[0][0]:>8.2f}x")

print()
print("="*84)
print("PERFIL DOS AUTOVALORES (por que o crossover existe)")
print("="*84)
print(f"  {'k':>4}" + "".join(f"{k:>12}" for k in cands))
evs={}
for k,f in cands.items():
    _,ev=custo(f,Kmax=1)
    evs[k]=ev
show=[1,2,3,5,10,20,40,80]
for idx in show:
    linha=""
    for k in cands:
        e=evs[k]
        linha += f"{e[idx-1]:>12.3e}" if len(e)>=idx else f"{'-':>12}"
    print(f"  {idx:>4}{linha}")
print()
print("  Potencias: lam1=61 cai para 5.7e-2 em k=10 -> 1/lam explode.")
print("  Triangular: lam~5 CONSTANTE por 118 modos -> 1/lam plano.")
print()
print("  => Para K pequeno (1-10), potencias vencem (concentram sinal).")
print("  => Para K grande, a base quase-ortogonal vence (nao tem cauda nula).")
