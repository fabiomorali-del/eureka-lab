"""AUTOCRITICA: o "posto ~1" e' propriedade da fisica ou do meu desenho?

Em variavel de log, R_mn = sech((u_m-u_n)/2),  u_m = ln(2m+c).
Isso e' um kernel TRANSLACIONAL em u (Toeplitz) SO SE os u_m forem
igualmente espacados. Com m=2,3,4,... o espacamento ln((2m+8)/(2m+6))
-> 0 quando m cresce: os pontos AMONTOAM.

Se PR depende do espacamento, entao "posto 1" e' artefato de eu ter
escolhido expoentes consecutivos. Teste com 4 familias de expoentes.
"""
import numpy as np

def R_de(ms, c=6.0):
    x = np.array([2.0*m+c for m in ms])
    return 2*np.sqrt(np.outer(x, x))/(x[:, None]+x[None, :])

def PR(ev):
    ev = np.asarray([e for e in ev if e > 1e-13], float)
    return float(ev.sum()**2/np.sum(ev**2))

print("="*80)
print("PR para diferentes ESCOLHAS de expoentes (mesmo numero de ordens)")
print("="*80)
print(f"  {'familia':<26}{'N':>4}{'PR':>9}{'PR/N':>9}{'u_span':>9}{'du_min':>9}{'cond':>11}")
for N in (6, 10):
    fams = {
        "consecutivos m=2..N+1": list(range(2, 2+N)),
        "passo 2: 2,4,6,...":    [2+2*i for i in range(N)],
        "passo 4":               [2+4*i for i in range(N)],
        "geometrico x2: 2,4,8..":[2*2**i for i in range(N)],
        "geometrico x4":         [2*4**i for i in range(N)],
        "log-unif (u igual)":    None,   # construido abaixo
    }
    # log-uniforme: escolhe m tal que 2m+c seja geometrico
    xs = np.geomspace(8, 8*3**(N-1), N)
    fams["log-unif (u igual)"] = list(((xs-6)/2))
    for nome, ms in fams.items():
        R = R_de(ms)
        ev = np.linalg.eigvalsh(R)[::-1]
        u = np.log(np.array([2*m+6 for m in ms]))
        du = np.diff(u)
        cond = ev[0]/max(ev[-1], 1e-300)
        print(f"  {nome:<26}{len(ms):>4}{PR(ev):>9.4f}{PR(ev)/len(ms):>9.4f}"
              f"{u[-1]-u[0]:>9.2f}{du.min():>9.4f}{cond:>11.2e}")
    print()

print("="*80)
print("A PERGUNTA CERTA: para N fixo, qual familia da MAIS informacao?")
print("  (PR perto de N = ordens bem separadas = identificaveis)")
print("="*80)
N = 8
print(f"  {'passo':<10}{'PR':>9}{'PR/N':>9}   expoentes")
for passo in (1, 2, 3, 5, 10, 30):
    ms = [2+passo*i for i in range(N)]
    ev = np.linalg.eigvalsh(R_de(ms))[::-1]
    print(f"  passo {passo:<4}{PR(ev):>9.4f}{PR(ev)/N:>9.4f}   {ms[0]}..{ms[-1]}")
print()
ms_geo = [2*2**i for i in range(N)]
ev = np.linalg.eigvalsh(R_de(ms_geo))[::-1]
print(f"  GEOM 2x   {PR(ev):>9.4f}{PR(ev)/N:>9.4f}   {ms_geo[0]}..{ms_geo[-1]}")
