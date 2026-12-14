"""A LEI CORRETA. R_mn = sech((u_m-u_n)/2), u = ln(2m+c).
Kernel EXATAMENTE translacional em u => o numero de modos e' controlado
pelo SPAN em u, nao por N.

Previsao: PR = 1 + u_span / Delta_comprimento
(transformada de Fourier de sech(du/2) e' pi*sech(pi*k): banda ~ 1 em k)

Teste A: varre u_span com grade log-uniforme (u igualmente espacado)
Teste B: a mesma u_span com N diferente (a lei nao deve depender de N)
Teste C: previsao fisica do custo
"""
import numpy as np

def R_de_u(u, c=6.0):
    """Constroi R a partir de u = ln(2m+c) diretamente."""
    x = np.exp(u)                      # x = 2m+c
    return 2*np.sqrt(np.outer(x, x))/(x[:, None]+x[None, :])

def R_de_ms(ms, c=6.0):
    return R_de_u(np.log(np.array([2.0*m+c for m in ms])), c)

def PR(ev):
    ev = np.asarray([e for e in ev if e > 1e-13], float)
    return float(ev.sum()**2/np.sum(ev**2))

print("="*80)
print("A) PR vs u_span (grade log-uniforme, N=12 fixo)")
print("="*80)
print(f"  {'u_span':>8}{'PR':>9}{'PR-1':>9}{'span/(PR-1)':>13}")
dados=[]
N=12
for span in (1,2,3,4,6,8,10,14,18,25,35,50):
    u = np.linspace(0, span, N)
    ev = np.linalg.eigvalsh(R_de_u(u))[::-1]
    p = PR(ev)
    dados.append((span,p))
    print(f"  {span:>8.0f}{p:>9.4f}{p-1:>9.4f}{(span/(p-1) if p>1.001 else float('nan')):>13.3f}")

print()
print("="*80)
print("B) a lei independe de N? (span fixo = 12, varia N)")
print("="*80)
print(f"  {'N':>4}{'PR':>9}")
for Nn in (4,6,8,12,16,24,40):
    u = np.linspace(0,12,Nn)
    ev = np.linalg.eigvalsh(R_de_u(u))[::-1]
    print(f"  {Nn:>4}{PR(ev):>9.4f}")
print("  Se PR e' ~constante em N, o span e' o unico controle. Lei confirmada.")

print()
print("="*80)
print("C) fit final: PR = 1 + u_span/C")
print("="*80)
S = np.array([d[0] for d in dados if d[1]>1.01], float)
P = np.array([d[1] for d in dados if d[1]>1.01])
A = np.column_stack([np.ones_like(S), S])
co,*_ = np.linalg.lstsq(A,P,rcond=None)
res = P - A@co
r2 = 1-np.sum(res**2)/np.sum((P-P.mean())**2)
print(f"  PR = {co[0]:.4f} + {co[1]:.5f} * u_span     R^2={r2:.6f}")
print(f"  => 1 ordem resolvivel a cada {1/co[1]:.3f} e-folds de x=2m+c")
print(f"  (2*pi = {2*np.pi:.3f}; pi = {np.pi:.3f})")
print(f"  residuo max = {np.max(np.abs(res)):.3f}")

print()
print("="*80)
print("D) A CONSEQUENCIA FISICA: custo de identificar K ordens")
print("="*80)
print("  Para PR = K precisa u_span = C*(K-1), isto e',")
print("  x_max/x_min = exp(C*(K-1)). Como x = 2m+c:")
print(f"  {'K':>3}{'u_span':>10}{'x_max/x_min':>15}{'m_min..m_max':>18}{'r_min^-m (log10)':>19}")
C = 1/co[1]
for K in (2,3,4,5,6,8):
    span = C*(K-1)
    ratio = np.exp(span)
    mmin = 2
    mmax = (ratio*(2*mmin+6)-6)/2
    print(f"  {K:>3}{span:>10.2f}{ratio:>15.3e}{f'{mmin:.0f}..{mmax:.0f}':>18}"
          f"{mmax*np.log10(3.2):>19.1f}")
print()
print("  Cada ordem adicional custa exp(C) em razao de expoentes e")
print("  r_min^m em sinal. O custo cresce DUPLAMENTE exponencial em K.")
