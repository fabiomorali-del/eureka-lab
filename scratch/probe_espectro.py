"""Hipotese: lambda_{k+1}/lambda_k -> (sqrt2-1)^4 = 0.0294373 (independente de c)
E' o mesmo fator que governa a matriz de Hilbert. Se confirmar, a estrutura
espectral tem constante de Ouro-2 e nao depende do deslocamento c.

Teste com mpmath (precisao alta), N grande, varios c.
Nao construir R denso e diagonalizar em float -- usar eigsy do mpmath.
"""
import mpmath as mp
mp.mp.dps = 120
Q = (mp.sqrt(2)-1)**4
print(f"(sqrt2-1)^4 = {mp.nstr(Q, 15)}")
print()

def espectro(N, c):
    x = [mp.mpf(2*m+c) for m in range(2, 2+N)]
    R = mp.matrix([[2*mp.sqrt(x[i]*x[j])/(x[i]+x[j]) for j in range(N)]
                   for i in range(N)])
    ev = mp.eigsy(R, eigvals_only=True)
    return sorted([e for e in ev], reverse=True)

print("="*78)
print("A) razoes consecutivas vs (sqrt2-1)^4")
print("="*78)
for c in (1, 6, 12, 30):
    N = 14
    ev = espectro(N, c)
    rr = [ev[i+1]/ev[i] for i in range(len(ev)-1)]
    print(f"\n  c={c}, N={N}")
    print("  k: ratio        ratio/Q")
    for k in range(min(8, len(rr))):
        print(f"  {k+1}: {mp.nstr(rr[k], 9):>12}  {mp.nstr(rr[k]/Q, 8):>8}")

print()
print("="*78)
print("B) a razao CAI para Q? (N=18, c=6, mais modos)")
print("="*78)
ev = espectro(18, 6)
rr = [ev[i+1]/ev[i] for i in range(len(ev)-1)]
for k in range(len(rr)):
    print(f"  k={k+1:>2}: {mp.nstr(rr[k], 10):>14}  ratio/Q = {mp.nstr(rr[k]/Q, 9):>10}")
