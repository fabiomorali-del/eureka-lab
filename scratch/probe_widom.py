"""TESTE CORRETO: a razao espectral tende a rho = 17-12sqrt2 = 0.0294373?
(Constante classica de Widom-Wilf para a matriz de Hilbert.)

Meu teste anterior olhou as razoes em N=18 e viu queda monotona.
MAS: para N pequeno, a calda da matriz finita decai MAIS RAPIDO que rho
(corte de tamanho finito). O teste certo e': fixar k e CRESCER N, ou
olhar a calda de uma matriz grande.

Dois testes independentes:
  (A) numpy N=150: razoes no topo (autovalores com digitos confiaveis)
  (B) mpmath N=26 dps=120: a calda inteira, incl. os minusculos
"""
import numpy as np
import mpmath as mp
mp.mp.dps = 120
RHO = 17 - 12*np.sqrt(2)
print(f"rho = 17-12*sqrt2 = {RHO:.10f}   ln(rho) = {np.log(RHO):.6f}")
print()

def R_np(N, c=6.0):
    x = np.array([2.0*m+c for m in range(2, 2+N)])
    return 2*np.sqrt(np.outer(x, x))/(x[:, None]+x[None, :])

print("="*78)
print("(A) numpy N=150 -- razoes onde ainda ha digitos (lambda > 1e-13)")
print("="*78)
ev = np.linalg.eigvalsh(R_np(150))[::-1]
ok = ev > 1e-13
ev = ev[ok]
print(f"  autovalores confiaveis: {len(ev)} de 150")
rr = ev[1:]/ev[:-1]
print(f"  {'k':>4}{'lambda':>14}{'ratio':>12}{'ratio/rho':>11}")
for k in range(len(rr)):
    if k < 6 or k % 5 == 0 or k >= len(rr)-3:
        print(f"  {k+1:>4}{ev[k]:>14.5e}{rr[k]:>12.5f}{rr[k]/RHO:>11.4f}")
print()
print("  tendencia final:", " ".join(f"{x:.4f}" for x in rr[-6:]))
print(f"  media das 5 ultimas razoes = {np.mean(rr[-5:]):.5f}  vs rho = {RHO:.5f}")

print()
print("="*78)
print("(B) mpmath N=26, dps=120 -- a calda inteira")
print("="*78)
N = 26
x = [mp.mpf(2*m+6) for m in range(2, 2+N)]
Rm = mp.matrix([[2*mp.sqrt(x[i]*x[j])/(x[i]+x[j]) for j in range(N)] for i in range(N)])
evm = sorted([e for e in mp.eigsy(Rm, eigvals_only=True)], reverse=True)
rr2 = [evm[i+1]/evm[i] for i in range(len(evm)-1)]
print(f"  {'k':>4}{'lambda':>16}{'ratio':>11}{'ratio/rho':>11}")
for k in range(len(rr2)):
    if k < 4 or k % 4 == 0 or k >= len(rr2)-4:
        print(f"  {k+1:>4}{mp.nstr(evm[k], 8):>16}{mp.nstr(rr2[k], 7):>11}"
              f"{mp.nstr(rr2[k]/RHO, 7):>11}")
print()
print("  ultimas 6 razoes:", " ".join(mp.nstr(v, 6) for v in rr2[-6:]))
print(f"  media ultimas 5 = {mp.nstr(sum(rr2[-5:])/5, 8)}")
print(f"  rho             = {mp.nstr(RHO, 8)}")
