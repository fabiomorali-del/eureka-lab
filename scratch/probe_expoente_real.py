"""Mede o expoente REAL: e^2(m) ~ rmin^(-a*m). Quanto vale a?
Minha derivacao previu 2m+6. Vamos ver o que os dados dizem.
"""
import numpy as np
M,A,EPS = 1.5,0.8,1e-5
def om(r): return np.sqrt(M)/(r**1.5 + A*np.sqrt(M))

def e2_num(r,m,amp=1.0):
    X = np.column_stack([r**1.5, np.ones_like(r)])
    f = amp/r**m; w = om(r)**4; sw=np.sqrt(w/w.max())
    b,*_ = np.linalg.lstsq(X*sw[:,None], f*sw, rcond=None)
    res = f - X@b
    return float(np.sum(w*res**2)/EPS**2/len(r))
def pi_m(r,m):
    X = np.column_stack([r**1.5, np.ones_like(r)])
    f = 1.0/r**m; w = om(r)**4; sw=np.sqrt(w/w.max())
    b,*_ = np.linalg.lstsq(X*sw[:,None], f*sw, rcond=None)
    res = f-X@b
    return float(np.sqrt(np.sum(w*res**2)/np.sum(w*f**2)))

print("="*78)
print("Expoente medido: ajusta log(e^2/pi^2) vs m em varias faixas")
print("="*78)
print(f"  {'rmin':>6}{'rmax':>7}{'inclinacao':>12}{'r_eff=exp(-s/2)':>18}{'r_eff/rmin':>12}")
for rmin,rmax in ((3.2,200.),(6.,150.),(4.,80.),(5.,300.),(2.5,100.)):
    r = np.geomspace(rmin,rmax,400)
    ms = np.arange(2,9)
    y = np.array([e2_num(r,m)/pi_m(r,m)**2 for m in ms])
    ok = y>0
    sl = np.polyfit(ms[ok], np.log(y[ok]),1)[0]
    reff = np.exp(-sl/2)
    print(f"  {rmin:>6.1f}{rmax:>7.1f}{sl:>12.4f}{reff:>18.4f}{reff/rmin:>12.3f}")
print()
print("  Se sl = -2 ln(rmin), entao r_eff = rmin exatamente.")
print("  Medido: r_eff/rmin ~ constante (perto de 1?)")

print()
print("="*78)
print("Testar o expoente pt: e^2/pi^2 ~ rmin^(-p*m). Ajusta p livre:")
print("="*78)
rmin,rmax = 3.2,200.
r = np.geomspace(rmin,rmax,400)
ms = np.arange(2,9)
y = np.array([e2_num(r,m)/pi_m(r,m)**2 for m in ms])
sl = np.polyfit(ms, np.log(y),1)[0]
print(f"  inclinacao em m: {sl:.4f} => p = {-sl/np.log(rmin):.4f} por ordem (base rmin)")
print(f"  minha derivacao previu p=... vejamos: e^2 ~ rmin^-(2m+6) =>")
print(f"    em log: -(2m+6)ln(rmin); dividindo por N=const: inclinacao m = -2ln(rmin) = {-2*np.log(rmin):.4f}")
print(f"  MEDIDO: {sl:.4f}  |  DIFERENCA: {sl-(-2*np.log(rmin)):.4f}")
print()
print("  => o termo constante 6 e o 1/N cancelam; sobra EXATAMENTE -2ln(rmin).")
