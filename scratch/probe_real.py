"""A LEI VALE NA BASE FISICA REAL? Teste no Gram projetado de verdade.

Sintetico (grade densa uniforme em u):  lam1*PR = N*int(rho)/int(rho^2) = N*pi/2
Real (#13-#18): r em [3.2,200] N=400, peso r^-6, projecao span{r^1.5,1},
                ordens m=2..11 -> u = ln(2m+6) em [2.303, 3.332], span=1.03
                N_ordens = 10 (nao 400!)
"""
import numpy as np
M,A,EPS=1.5,0.8,1e-5
C_W=6.0

def R_de_logx(lx):
    dl=np.asarray(lx,float)[:,None]-np.asarray(lx,float)[None,:]
    return 1.0/np.cosh(0.5*dl)

def PR_traco(R):
    t1=np.trace(R); t2=np.sum(R*R); return float(t1*t1/t2)

print("="*84)
print("1) LEI SINTETICA (grade densa uniforme) -- deve valer")
print("="*84)
print(f"  {'span':>6}{'N':>6}{'lam1':>10}{'PR':>9}{'lam1*PR':>11}{'N*pi/2':>10}{'razao':>8}")
for span,N in ((20,400),(40,800),(80,1600)):
    u=np.linspace(0,span,N)
    R=R_de_logx(u); ev=np.linalg.eigvalsh(R)[::-1]
    pr=PR_traco(R)
    print(f"  {span:>6}{N:>6}{ev[0]:>10.3f}{pr:>9.3f}{ev[0]*pr:>11.2f}"
          f"{N*np.pi/2:>10.1f}{ev[0]*pr/(N*np.pi/2):>8.4f}")

print()
print("="*84)
print("2) LEI NA BASE FISICA REAL (10 ordens, span=1.03)")
print("="*84)
ms=np.arange(2,12,dtype=float)
lx=np.log(2*ms+C_W)
R=R_de_logx(lx)
ev=np.linalg.eigvalsh(R)[::-1]
pr=PR_traco(R)
n=len(ms)
print(f"  ordens m=2..11, n={n}, span={lx[-1]-lx[0]:.4f}")
print(f"  lambda_max = {ev[0]:.4f}")
print(f"  PR         = {pr:.4f}")
print(f"  lambda*PR  = {ev[0]*pr:.4f}")
print(f"  n*(pi/2)   = {n*np.pi/2:.4f}")
print(f"  razao      = {ev[0]*pr/(n*np.pi/2):.4f}")
print()
print(f"  {'k':>3}{'lambda_k':>14}{'lambda_k/sum':>14}")
tot=ev.sum()
for k in range(min(6,len(ev))):
    print(f"  {k+1:>3}{ev[k]:>14.5e}{ev[k]/tot:>14.6f}")

print()
print("="*84)
print("3) ONDE A LEI QUEBRA: grade esparsa vs densa")
print("="*84)
print("  A formula lam1 = N*int(rho)/span assume du pequeno (Szego continuo).")
print("  Com n=10 em span=1.03: du=0.114, largura do kernel=2.63 -> du<<largura.")
print(f"  {'n':>4}{'span':>7}{'du':>8}{'lam1':>10}{'N*2pi/span':>13}{'N*mean(R)':>12}{'PR':>8}")
for n_,span in ((10,1.03),(10,5.0),(10,20.0),(20,1.03),(50,1.03),(200,1.03)):
    u=np.linspace(0,span,n_)
    R=R_de_logx(u); ev=np.linalg.eigvalsh(R)[::-1]
    meanR=np.mean(R)
    print(f"  {n_:>4}{span:>7.2f}{span/(n_-1):>8.4f}{ev[0]:>10.3f}"
          f"{n_*2*np.pi/span:>13.2f}{n_*meanR:>12.3f}{PR_traco(R):>8.2f}")
print()
print("  Conclusao esperada: lam1 -> n*mean(R) quando a grade e' esparsa,")
print("  e -> n*2pi/span quando densa. Ate la, a lei de conservacao tem")
print("  uma versao FINITA que depende do espacamento.")
