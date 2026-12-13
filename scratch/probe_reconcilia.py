"""Reconcilia: por que a=6 (denso no horizonte) e' OTIMO mas
[3.2,4.5] (truncado) e' PESSIMO? Resposta: densidade != truncamento.
"""
import numpy as np
M,A,EPS = 1.5,0.8,1e-5
RMIN,RMAX,N = 3.2,200.0,120
def om(r): return np.sqrt(M)/(r**1.5 + A*np.sqrt(M))
def e_de(r,m=2):
    X = np.column_stack([r**1.5, np.ones_like(r)])
    d = 1.0/r**m; w = om(r)**4; sw=np.sqrt(w/w.max())
    b,*_ = np.linalg.lstsq(X*sw[:,None], d*sw, rcond=None)
    res = d - X@b
    return float(np.sqrt(np.mean(w*res**2)/EPS**2))
t = np.linspace(0,1,N)
base = e_de(np.geomspace(RMIN,RMAX,N))
print("="*72)
print("MESMA densidade (t^6), so muda o TETO da faixa")
print("="*72)
print(f"  {'r_max':>8}{'e(m=2)':>12}{'e(m=4)':>12}{'ganho':>9}")
for rmax in (4.5,6,10,20,50,100,200,400):
    r = RMIN + (rmax-RMIN)*t**6
    print(f"  {rmax:>8.1f}{e_de(r,2):>12.4f}{e_de(r,4):>12.4f}{e_de(r,2)/base:>9.2f}x")
print()
print("="*72)
print("MESMA faixa [3.2,200], so muda a densidade")
print("="*72)
print(f"  {'a':>6}{'e(m=2)':>12}{'e(m=4)':>12}{'ganho':>9}")
for a in (1,2,3,4,5,6,8,12):
    r = RMIN + (RMAX-RMIN)*t**a
    print(f"  {a:>6}{e_de(r,2):>12.4f}{e_de(r,4):>12.4f}{e_de(r,2)/base:>9.2f}x")
print()
print("  VEREDITO: truncar a faixa destroi (perde identificabilidade);")
print("  adensar perto do horizonte MANTENDO a cauda ate r_max melhora.")
print("  Sao duas coisas diferentes -- meu teste [3.2,4.5] confundiu as duas.")
