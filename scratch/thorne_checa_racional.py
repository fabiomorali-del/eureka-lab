import numpy as np
from scipy.optimize import curve_fit
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sqv(v): return np.sqrt(np.clip(v,0,None))
r = np.geomspace(3.05,60.0,20000)
g = lambda r: sqv(1-(RS/r)*np.exp(-0.6/r))
y = g(r)

# a/(r-b): expansao em 1/r -> a/r + ab/r^2 + ab^2/r^3 + ... (geometrica)
# exponencial precisa c_m = -RS*0.6^(m-1)/m! (fatorial). NAO e geometrica.
# Entao e=0.0015 e' suspeito.

def f_rac(r,rs,a,b): return np.sqrt(np.clip(1-rs/r + a/(r-b),0,None))
p,cov = curve_fit(f_rac,r,y,p0=[3.0,-1.0,-1.0],maxfev=400000)
print("params racionais: rs=%.6f a=%.6f b=%.6f" % tuple(p))
print("  -> se b > 0 dentro da faixa, ha POLO em r=b; ajuste e' artificial")
print("  b =", p[2], "   r_min=3.05  -> polo dentro da janela?" , 3.05 < p[2] < 60)
res = y - f_rac(r,*p)
e = np.sqrt(np.mean(res**2))/SIGMA
print(f"  e dentro da faixa = {e:.6f}")
# extrapola
rx = np.geomspace(2.9, 3.05, 9)
print("  extrapolando para r<3.05 (perto do horizonte):")
for x in rx:
    print(f"    r={x:.3f}  verdade={g(np.array([x]))[0]:.6f}  racional={f_rac(np.array([x]),*p)[0]:.6f}")

print("\n=== o mesmo com b FORCADO negativo (sem polo na faixa) ===")
def f_rac2(x,rs,a,b): 
    b=-np.abs(b)
    return np.sqrt(np.clip(1-rs/x + a/(x-b),0,None))
p2,_ = curve_fit(f_rac2,r,y,p0=[3.0,-1.0,5.0],maxfev=400000)
e2=np.sqrt(np.mean((y-f_rac2(r,*p2))**2))/SIGMA
print(f"  b forcado = {-abs(p2[2]):.4f}  e={e2:.6f}")
