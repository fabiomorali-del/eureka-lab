"""Minimax: se m e' DESCONHECIDO, qual desenho maximiza a pior detectabilidade?
Um desenho otimo para m=2 pode ser pessimo para m>=4. Isso e' a pergunta
que o desenho otimo "de livro" nao responde.
"""
import numpy as np
M,A,EPS = 1.5,0.8,1e-5
RMIN,RMAX,N = 3.2,200.0,120
def om(r): return np.sqrt(M)/(r**1.5 + A*np.sqrt(M))

def e_norm(r, m):
    """e com amplitude normalizada: amp = rmin^m, para comparar ordens."""
    X = np.column_stack([r**1.5, np.ones_like(r)])
    d = r[0]**m / r**m
    w = om(r)**4
    sw = np.sqrt(w/w.max())
    b,*_ = np.linalg.lstsq(X*sw[:,None], d*sw, rcond=None)
    res = d - X@b
    return float(np.sqrt(np.mean(w*res**2)/EPS**2))

ms = [2,3,4,5,6]
t = np.linspace(0,1,N)

def desenho(a):
    """r = rmin + (rmax-rmin) t^a ; a=1 linear, a=2+ concentra no horizonte."""
    return RMIN + (RMAX-RMIN)*t**a

print("="*78)
print("e(m) com amplitude NORMALIZADA amp=rmin^m (ordens comparaveis)")
print("="*78)
print(f"  {'a':>5}" + "".join(f"{'m='+str(m):>11}" for m in ms) + f"{'pior':>10}")
melhor_pior = (-1,None)
for a in (0.5,1.0,1.5,2.0,2.5,3.0,4.0,6.0,8.0):
    r = desenho(a)
    es = [e_norm(r,m) for m in ms]
    pior = min(es)
    if pior > melhor_pior[0]: melhor_pior = (pior,a)
    print(f"  {a:>5.1f}" + "".join(f"{e:>11.3f}" for e in es) + f"{pior:>10.3f}")
print(f"\n  MINIMAX: a={melhor_pior[1]} com pior caso = {melhor_pior[0]:.3f}")

print()
print("="*78)
print("Quanto custa ser robusto? (otimo para cada m vs minimax)")
print("="*78)
print(f"  {'m':>3}{'a otimo':>9}{'e otimo':>11}{'e no minimax':>14}{'perda':>9}")
a_min = melhor_pior[1]
for m in ms:
    best = max(((e_norm(desenho(a),m), a) for a in np.arange(0.5,8.1,0.1)))
    e_min = e_norm(desenho(a_min), m)
    print(f"  {m:>3}{best[1]:>9.1f}{best[0]:>11.3f}{e_min:>14.3f}"
          f"{(1-e_min/best[0])*100:>8.0f}%")
print()
print("  Leitura: se voce NAO sabe a ordem do termo novo, o desenho otimo")
print("  para m=2 e' arriscado. O minimax e' um compromisso com perda")
print("  mensuravel -- e essa perda e' o PRECO DE NAO SABER.")
