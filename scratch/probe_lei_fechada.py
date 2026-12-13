"""A LEI FECHADA. Derivacao analitica + verificacao numerica.

DERIVACAO
---------
lambda = (A/sigma)^2 * ||M_w (1/r^m)||^2_w = (A/sigma)^2 pi(m)^2 * sum_i w_i r_i^{-2m}

Peso correto: w_i = Omega_i^4 = 1/sigma_u^2.  Para r grande, Omega ~ sqrt(M) r^{-3/2}
=> Omega^4 ~ M^2 r^{-6}.  Logo w_i r_i^{-2m} ~ M^2 r^{-(2m+6)}.

Media log-uniforme em [rmin, rmax]:
  (1/L) * integral r^{-(2m+6)} dln r = (rmin^{-(2m+6)} - rmax^{-(2m+6)})/((2m+6)L)

Para rmax >> rmin o segundo termo morre:
  e^2 = lambda/N = (A M/sigma)^2 pi(m)^2 rmin^{-(2m+6)}/((2m+6)L)

LEI:  e(m) = (A M/sigma) * pi(m) * rmin^{-(m+3)} / sqrt((2m+6) L)
"""
import numpy as np
M,A,EPS = 1.5,0.8,1e-5
def om(r): return np.sqrt(M)/(r**1.5 + A*np.sqrt(M))

def e_num(r, m, amp):
    X = np.column_stack([r**1.5, np.ones_like(r)])
    f = amp/r**m; w = om(r)**4; sw = np.sqrt(w/w.max())
    b,*_ = np.linalg.lstsq(X*sw[:,None], f*sw, rcond=None)
    res = f - X@b
    return float(np.sqrt(np.sum(w*res**2)/EPS**2))   # lambda, depois /N

def pi_m(r, m):
    X = np.column_stack([r**1.5, np.ones_like(r)])
    f = 1.0/r**m; w = om(r)**4; sw=np.sqrt(w/w.max())
    b,*_ = np.linalg.lstsq(X*sw[:,None], f*sw, rcond=None)
    res = f - X@b
    return float(np.sqrt(np.sum(w*res**2)/np.sum(w*f**2)))

print("="*80)
print("VERIFICACAO DA LEI FECHADA (amostragem log-uniforme)")
print("="*80)
for rmin,rmax,Np,amp in ((3.2,200.,120,1.0),(3.2,200.,400,1.0),(6.,150.,200,2.5),(4.,80.,300,0.7)):
    L = np.log(rmax/rmin)
    r = np.geomspace(rmin,rmax,Np)
    print(f"\n  rmin={rmin} rmax={rmax} N={Np} L={L:.3f} A={amp}")
    print(f"  {'m':>3}{'e^2 medido':>15}{'e^2 lei':>15}{'razao':>8}")
    for m in range(2,9):
        lam = e_num(r,m,amp)
        e2_med = lam/Np
        p = pi_m(r,m)
        e2_lei = (amp*M/EPS)**2 * p**2 * rmin**(-(2*m+6))/((2*m+6)*L)
        print(f"  {m:>3}{e2_med:>15.4e}{e2_lei:>15.4e}{e2_med/e2_lei:>8.3f}")
