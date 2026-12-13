"""A CONSTRUCAO: os MODOS PRINCIPAIS DE DEFORMACAO.

R = D H D, H a Hilbert deslocada H_mn=1/(m+n+c), D=diag(sqrt(2m+c)).

R nao e' diagonal em ordem. MAS podemos MUDAR DE BASE:
    phi_k(r) = sum_m V_mk r^-m   (V = autovetores de R)
e entao <phi_j, phi_k>_w = lambda_k delta_jk.

Isto e' um construto observacional: em vez de testar "o coeficiente de r^-2",
testa-se "o modo k". Se os modos forem mediveis independentemente, o
problema DETECTAR (modo 1) e IDENTIFICAR (modos k>=2) se separam.

Pergunta quantitativa: qual e o SNR de cada modo?
"""
import numpy as np
C_W = 6

def R_mat(ms, c=C_W):
    x = np.array([2.0*m+c for m in ms])
    return 2*np.sqrt(np.outer(x, x))/(x[:, None]+x[None, :])

def modos(N, c=C_W, top=6):
    ms = list(range(2, 2+N))
    R = R_mat(ms, c)
    ev, V = np.linalg.eigh(R)
    idx = np.argsort(ev)[::-1]
    return ms, ev[idx], V[:, idx]

print("="*80)
print("1) A BASE DE MODOS: V^T R V = diag(lambda)")
print("="*80)
ms, ev, V = modos(10)
print("  autovalores (N=10, m=2..11):")
for k in range(6):
    print(f"    modo {k+1}: lambda = {ev[k]:.6e}   (fracao {ev[k]/ev.sum():.4f})")
print()
print("  perfil do modo 1 (pesos sobre as ordens m=2..11):")
for m, w in zip(ms, V[:,0]):
    print(f"    m={m:>2}: {w:>+8.4f}")
print()
print("  perfil do modo 2:")
for m, w in zip(ms, V[:,1]):
    print(f"    m={m:>2}: {w:>+8.4f}")

print()
print("="*80)
print("2) A LEI: SNR do modo k. Se a amplitude de cada ordem e' ~igual,")
print("   o sinal cai no modo 1 e a INFORMACAO DE ORDEM esta nos modos 2+.")
print("="*80)
print(f"  {'N':>4}{'lam1':>10}{'lam2':>11}{'lam3':>11}{'amp2/amp1':>11}{'custo id/det':>14}")
for N in (4, 6, 8, 10, 14, 20):
    ms2, ev2, V2 = modos(N)
    a1 = np.sqrt(ev2[0]); a2 = np.sqrt(ev2[1]) if ev2[1] > 0 else 0
    print(f"  {N:>4}{ev2[0]:>10.4f}{ev2[1]:>11.3e}{ev2[2]:>11.3e}"
          f"{a2/a1:>11.3e}{ev2[0]/ev2[1]:>14.3e}")

print()
print("="*80)
print("3) MODOS EM r-ESPACO: o perfil radial que se deve medir")
print("="*80)
r = np.logspace(np.log10(3.2), np.log10(60), 9)
ms3, ev3, V3 = modos(10)
print(f"  {'r':>8}" + "".join(f"{'modo'+str(k+1):>12}" for k in range(3)))
for rr in r:
    vals = [sum(V3[j,k]/rr**m for j, m in enumerate(ms3)) for k in range(3)]
    print(f"  {rr:>8.2f}" + "".join(f"{v:>+12.3e}" for v in vals))
print()
print("  modo 1 = soma quase uniforme (o sinal de deteccao)")
print("  modo 2+ = combinacoes com troca de sinal (a informacao de ordem)")
print("  O modo 2 tem zeros -> sao os raios onde NADA se aprende sobre a ordem.")

print()
print("="*80)
print("4) A LEI DE ESCALA DO POSTO: PR(N) ~ a + b ln N")
print("="*80)
dados=[]
for N in (2,3,4,5,6,8,10,12,16,20,25,30,40,50,60,80,100,120,150,200,300,400):
    ms4, ev4, _ = modos(N)
    e = ev4[ev4>1e-14]
    pr = (e.sum()**2)/np.sum(e**2)
    dados.append((N,pr))
    if N in (2,4,10,30,100,400):
        print(f"  N={N:>3}: PR={pr:.5f}   ({pr/N*100:.3f}% das ordens)")
Ns=np.array([d[0] for d in dados if d[0]>=4],float)
Ps=np.array([d[1] for d in dados if d[0]>=4])
A=np.column_stack([np.ones_like(Ns),np.log(Ns)])
co,*_=np.linalg.lstsq(A,Ps,rcond=None)
res=Ps-A@co
print()
print(f"  PR = {co[0]:.4f} + {co[1]:.4f} ln(N)   R^2={1-np.sum(res**2)/np.sum((Ps-Ps.mean())**2):.5f}")
print(f"  residuo max = {np.max(np.abs(res)):.2e}")
print(f"  PR(400) medido = {[d[1] for d in dados if d[0]==400][0]:.4f} vs previsto {co[0]+co[1]*np.log(400):.4f}")
