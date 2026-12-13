"""Os INVARIANTES. R = D H D com H a matriz de Hilbert deslocada:
   H_mn = 1/(m+n+c),  D = diag(sqrt(2m+c))
Porque R_mn = sqrt((2m+c)(2n+c))/(m+n+c).

Invariantes independentes de a,b:
   det R      (fechado, Cauchy)
   rho_eff = det(R)^{2/(N(N-1))}  = media GEOMETRICA das correlacoes de par
   decaimento lambda_{k+1}/lambda_k
   PR(N)
"""
import numpy as np
import mpmath as mp
mp.mp.dps = 80
C_W = 6

def xv(ms, c=C_W): return np.array([2.0*m+c for m in ms])

def R_mat(ms, c=C_W):
    x = xv(ms, c)
    return 2*np.sqrt(np.outer(x, x))/(x[:, None]+x[None, :])

def R_mp(ms, c=C_W):
    N = len(ms); x = [mp.mpf(2*m+c) for m in ms]
    return mp.matrix([[2*mp.sqrt(x[i]*x[j])/(x[i]+x[j])
                       for j in range(N)] for i in range(N)])

print("="*80)
print("1) DECAIMENTO ESPECTRAL: lambda_{k+1}/lambda_k constante?")
print("="*80)
for NN in (6, 10, 20):
    ms = list(range(2, 2+NN))
    ev = np.linalg.eigvalsh(R_mat(ms))[::-1]
    ev = ev[ev > 0]
    rr = ev[1:]/ev[:-1]
    print(f"  N={NN:>2}: ratios = " + " ".join(f"{r:.3f}" for r in rr[:6]))
    print(f"        |  final = {rr[-1]:.4f}  -> 1/{rr[-1]:.3f} = {1/rr[-1]:.3f}")

print()
print("="*80)
print("2) A PERGUNTA-CHAVE: e' Hilbert? Hilbert puro 1/(m+n+1) da o mesmo PR?")
print("="*80)
def PR(ev):
    ev = np.array([e for e in ev if e > 0], float)
    return (ev.sum()**2)/np.sum(ev**2)
def hilbert(N, shift=0.0):
    i = np.arange(N)
    return 1.0/(i[:, None]+i[None, :]+1.0+shift)
print(f"  {'N':>4}{'PR nosso':>12}{'PR Hilbert':>13}{'PR H+c=6':>12}{'razao':>10}")
for NN in (4, 6, 8, 10, 15, 20, 30):
    ms = list(range(2, 2+NN))
    p1 = PR(np.linalg.eigvalsh(R_mat(ms)))
    p2 = PR(np.linalg.eigvalsh(hilbert(NN)))
    p3 = PR(np.linalg.eigvalsh(hilbert(NN, 5.0)))
    print(f"  {NN:>4}{p1:>12.5f}{p2:>13.5f}{p3:>12.5f}{p1/p2:>10.4f}")
print()
print("  Nossos x_m=2m+6 sao ARITMETICOS com passo 2 e deslocamento 6.")
print("  Hilbert e' passo 1 deslocamento 1. Se PR escala igual, a estrutura")
print("  e' a de Hilbert; se nao, o passo/deslocamento mudam a classe.")

print()
print("="*80)
print("3) rho_eff = det(R)^{2/(N(N-1))}: media geometrica das correlacoes")
print("="*80)
print(f"  {'N':>4}{'det R':>16}{'rho_eff':>12}{'1-rho_eff':>13}{'N(N-1)/2*log10':>18}")
vals=[]
for NN in (3, 4, 5, 6, 8, 10, 15, 20, 30, 50, 80, 120, 200):
    ms = list(range(2, 2+NN))
    R = R_mp(ms)
    d = float(mp.det(R))
    re = d**(2.0/(NN*(NN-1)))
    vals.append((NN, re))
    print(f"  {NN:>4}{d:>16.5e}{re:>12.7f}{1-re:>13.3e}{NN*(NN-1)/2*np.log10(d):>18.2f}")
print()
print("  Se 1-rho_eff decai como lei de potencia em N, rho_eff -> 1:")
Ns = np.array([v[0] for v in vals if v[0] >= 5], float)
ys = np.array([1-v[1] for v in vals if v[0] >= 5])
A = np.column_stack([np.ones_like(Ns), np.log(Ns)])
co, *_ = np.linalg.lstsq(A, np.log(ys), rcond=None)
print(f"  log(1-rho_eff) = {co[0]:.4f} + {co[1]:.4f} ln(N)")
print(f"  => 1-rho_eff ~ {np.exp(co[0]):.4f} * N^{co[1]:.4f}")
print(f"  expoente {co[1]:.4f}  (se ~-2, rho_eff -> 1 como 1/N^2)")
