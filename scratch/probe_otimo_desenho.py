"""O desenho otimo: nem log-uniforme, nem concentrado. Precisa dos dois.
Sinal vem de r pequeno (pi e r_eff), IDENTIFICABILIDADE vem da faixa.
"""
import numpy as np
M, A, EPS = 1.5, 0.8, 1e-5
RMIN, RMAX, N = 3.2, 200.0, 120

def om(r): return np.sqrt(M)/(r**1.5 + A*np.sqrt(M))
def pk(r): return om(r)**4

def e_de(r, m=2, amp=1.0):
    X = np.column_stack([r**1.5, np.ones_like(r)])
    d = amp/r**m
    w = pk(r); sw = np.sqrt(w/w.max())
    b,*_ = np.linalg.lstsq(X*sw[:,None], d*sw, rcond=None)
    res = d - X@b
    return float(np.sqrt(np.mean(w*res**2)/EPS**2))

def desenho(frac, r_hi_split):
    """frac dos pontos em [rmin, r_hi_split], resto em [r_hi_split, rmax]."""
    n1 = int(frac*N); n2 = N-n1
    if n1<2 or n2<3: return None
    return np.concatenate([np.geomspace(RMIN,r_hi_split,n1),
                           np.geomspace(r_hi_split,RMAX,n2)])

print("="*76)
print("Varrer (frac perto, raio de split) e achar o otimo")
print("="*76)
best=(-1,None,None)
base = e_de(np.geomspace(RMIN,RMAX,N))
print(f"  log-uniforme puro: e = {base:.4f}")
print(f"\n  {'split':>7}{'frac':>7}{'e':>12}{'ganho':>9}")
for split in (5,6,8,10,15,25):
    for frac in (0.1,0.2,0.3,0.5,0.7,0.9):
        r = desenho(frac, split)
        if r is None: continue
        e = e_de(r)
        if e>best[0]: best=(e,split,frac)
        if frac in (0.3,0.5,0.7):
            print(f"  {split:>7}{frac:>7.1f}{e:>12.4f}{e/base:>9.2f}x")
print(f"\n  OTIMO: split={best[1]} frac={best[2]:.1f} e={best[0]:.4f} "
      f"({best[0]/base:.2f}x o log-uniforme)")

print()
print("="*76)
print("Densidade: mais pontos em r pequeno com o MESMO N")
print("="*76)
print(f"  {'expoente':>10}{'e':>12}{'ganho':>9}   (r = rmin + (rmax-rmin)*t^a)")
t = np.linspace(0,1,N)
for a in (1.0,1.5,2.0,2.5,3.0,4.0,6.0):
    r = RMIN + (RMAX-RMIN)*t**a
    e = e_de(r)
    print(f"  {a:>10.1f}{e:>12.4f}{e/base:>9.2f}x")
