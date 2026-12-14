"""Por que o expoente do #20 era 7.302 e nao 7?

G(r) = D H D com D = diag(r^-(m+2.5)).
Se os autovetores de G fossem localizados em ordens, s_k ~ r^-(m_k+2.5) e
    s_1/s_8 = r^(m_8 - m_1) = r^7   ->  ln razao = 7 ln r
Medido: 7.302. A diferenca e' a MISTURA de autovetores da Hilbert.

Decomposicao exata: o desvio do expoente e' d/dln r de ln(s1/s8), e
s_k = ||G v_k|| com v_k autovetor. Como G = D H D, escreva
s_k = r^-(m_k+2.5) * ||(D/r^-(m_k+2.5)) H D v_k||
"""
import numpy as np

N=16; ms=np.arange(2,2+N); C_W=6.0
S=(ms+2.5).sum()

def G(r): return r**(-(ms[:,None]+ms[None,:]+C_W-1))/(ms[:,None]+ms[None,:]+C_W-1)

def expoente_medido(lo,hi,pts=7):
    lr=np.linspace(np.log(lo),np.log(hi),pts)
    ys=[]
    for u in lr:
        ev=np.linalg.eigvalsh(G(np.exp(u)))[::-1]
        s=np.sqrt(ev)
        ys.append(np.log(s[0]/s[7]))
    A=np.column_stack([np.ones(len(lr)),lr])
    co,*_=np.linalg.lstsq(A,np.array(ys),rcond=None)
    return -co[1]

print("="*84)
print("1) o expoente de s1/s8 vs r_min")
print("="*84)
print(f"  previsao ingenua (localizada): m_8 - m_1 = {ms[7]-ms[0]}")
print(f"  {'r_min lo':>9}{'r_min hi':>9}{'expoente':>11}{'excesso':>10}")
for lo,hi in ((1.0,3.0),(2.0,5.0),(3.2,10.0),(5.0,20.0),(10.0,50.0)):
    e=expoente_medido(lo,hi)
    print(f"  {lo:>9.1f}{hi:>9.1f}{e:>11.4f}{e-7:>10.4f}")

print()
print("="*84)
print("2) de onde vem o excesso: participacao das ordens no autovetor 1")
print("="*84)
for r in (1.5,3.2,10.0):
    ev,V=np.linalg.eigh(G(r)); v=V[:,-1]
    p=v**2
    ip=np.argmax(p)
    print(f"  r={r:>5.1f}: ordem dominante m={ms[ip]}, peso={p[ip]:.4f}, "
          f"ordens com p>0.01: {int(np.sum(p>0.01))}")
print()
print("  Se p estivesse 100% em UMA ordem, expoente = 7 exato.")
print("  A mistura entre ordens vizinhas (m e m+1) cria o excesso.")

print()
print("="*84)
print("3) o excesso desaparece quando a Hilbert fica mal condicionada?")
print("="*84)
print("  (r grande => D domina => autovetores ficam localizados)")
print(f"  {'r_min':>8}{'expoente local':>17}{'ordens com p>0.01':>20}")
for r in (1.0,2.0,3.2,5.0,10.0,30.0,100.0):
    ev,V=np.linalg.eigh(G(r)); v=V[:,-1]; p=v**2
    e=expoente_medido(r,r*1.5)
    print(f"  {r:>8.1f}{e:>17.4f}{int(np.sum(p>0.01)):>20}")
print()
print("  => o expoente tende a 7 quando D domina (r grande).")
print("     Em r_min=3.2 (ISCO) a mistura ainda acrescenta ~0.3.")
print("     O 7.302 do #20 nao era ruido: era 7 + mistura.")

print()
print("="*84)
print("4) a lei EXATA que substitui o ajuste do #20")
print("="*84)
print("  s_k(r) = sqrt(eig_k(D(r) H D(r)))   -- calculavel sem grade")
print("  e det G(r) = r^(-2S) det H,  S = sum(m+c/2)")
print(f"  N={N}: S={S:.0f}, expoente do det = {2*S:.0f} = {-2*S:.0f}")
print()
print("  Nao ha ajuste. Nao ha grade. Nao ha projecao de span{r^1.5,1}.")
print("  A estrutura inteira e' algebrica.")
