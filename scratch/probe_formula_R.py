"""FORMULA FECHADA para a correlacao entre ordens adjacentes.

Com peso w ~ r^-6 (porque sigma_u ~ r^-3):
  R(m,m+1) = <r^-m, r^-(m+1)>_w / sqrt(<r^-m,r^-m>_w <r^-(m+1),r^-(m+1)>_w)

Integrais: int_a^b r^-k dr/r = (a^-k - b^-k)/k ~ a^-k/k para b>>a

  numerador   ~ rmin^-(2m+7)/(2m+7)
  denominador ~ sqrt( rmin^-(2m+6)/(2m+6) * rmin^-(2m+8)/(2m+8) )

Os rmin cancelam! (2m+6)+(2m+8) = 4m+14 = 2(2m+7) EXATAMENTE.

  R(m,m+1) = sqrt((2m+6)(2m+8)) / (2m+7) = sqrt(1 - 1/(2m+7)^2)

FORMULA:   R(m,m+1) = sqrt(1 - 1/(2m+7)^2)
"""
import numpy as np
M,A,EPS=1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0
def om_kerr(r): return np.sqrt(M)/(r**1.5+A*np.sqrt(M))

def R_numerico(m,N=1600,rmin=RMIN,rmax=RMAX):
    r=np.geomspace(rmin,rmax,N); u0=1.0/om_kerr(r); su=EPS*u0**2
    w=1.0/su**2; X=np.column_stack([r**1.5,np.ones_like(r)])
    t1=1.0/r**m; t2=1.0/r**(m+1)
    b1=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t1*w)); d1=t1-X@b1
    b2=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t2*w)); d2=t2-X@b2
    return float(np.mean(w*d1*d2))/np.sqrt(float(np.mean(w*d1**2))*float(np.mean(w*d2**2)))

def R_formula(m):
    return np.sqrt(1.0-1.0/(2*m+7)**2)

print("="*76)
print("A FORMULA: R(m,m+1) = sqrt(1 - 1/(2m+7)^2)")
print("="*76)
print(f"  {'m':>3}{'R numerico':>14}{'R formula':>14}{'dif':>12}")
for m in range(2,12):
    rn=R_numerico(m); rf=R_formula(m)
    print(f"  {m:>3}{rn:>14.7f}{rf:>14.7f}{rn-rf:>12.2e}")
print()
print("="*76)
print("Independencia de rmin (a formula NAO tem rmin)")
print("="*76)
print(f"  {'rmin':>7}{'R num (m=3)':>15}{'formula':>12}{'dif':>11}")
for rmin in (2.0,3.2,5.0,8.0):
    rn=R_numerico(3,1600,rmin,200.0); print(f"  {rmin:>7.1f}{rn:>15.7f}{R_formula(3):>12.7f}{rn-R_formula(3):>11.2e}")
print()
print("="*76)
print("Consequencia: RESOLUCAO entre ordens ~ 1-R ~ 1/(2(2m+7)^2)")
print("="*76)
print(f"  {'m':>3}{'R':>10}{'1-R':>13}{'1/(2(2m+7)^2)':>17}")
for m in (2,4,6,8,10,20,50):
    R=R_formula(m); ap=1/(2*(2*m+7)**2)
    print(f"  {m:>3}{R:>10.6f}{1-R:>13.3e}{ap:>17.3e}")
print("\n  Ordem superior = mais indistinguivel da vizinha.")
print("  m=50: 1-R ~ 5e-5 -- precisa de 1e4 mais precisao para separar.")
