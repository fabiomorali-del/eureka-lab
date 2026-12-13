"""SONDA: a coordenada de deficit de massa remove a degenerescencia?

f = 1 - r_s/r + deformacao   -> r_s e a deformacao sao correlacionadissimos
m(r) = r(1-f)/2              -> m/r_s = 1 + delta(r)

Se delta(r) ~ -C*(l/r)^p, entao (C, l, p) NAO tem r_s. A degenerescencia
desaparece por construcao? Testar.
"""
import numpy as np
from scipy.optimize import curve_fit
from scipy.stats import linregress
np.seterr(all='ignore')
RS = 3.0
def sqv(v): return np.sqrt(np.clip(v,0,None))

# f(r) de cada geometria
F = {
 "Hayward":     lambda r: 1 - RS*r**2/(r**3+1.0**3),
 "Bardeen":     lambda r: 1 - RS*r**2/(r**2+1.0**2)**1.5,
 "SimpVisser":  lambda r: 1 - RS/np.sqrt(r**2+1.0**2),
 "Exponencial": lambda r: 1 - (RS/r)*np.exp(-0.6/r),
 "Schwarz":     lambda r: 1 - RS/r,
}
r = np.geomspace(3.05, 60.0, 4000)

print("="*72)
print("1. O DEFICIT DE MASSA delta(r) = 2m/r_s - 1 = (1-f)*r/r_s - 1")
print("="*72)
print(f"{'geometria':<13}{'p ajustado':>12}{'C = l^p':>12}{'l deduzido':>12}")
print("-"*50)
P = {}
for n,f in F.items():
    delta = (1-f(r))*r/RS - 1
    # ajusta so o rabo: r > 8
    msk = r > 8
    x = np.log(r[msk]); y = np.log(np.abs(delta[msk]))
    sl, ic, rv, pv, se = linregress(x, y)
    p = -sl
    C = np.exp(ic)
    l = C**(1.0/p)
    P[n] = (p, C, l)
    print(f"{n:<13}{p:>12.4f}{C:>12.4e}{l:>12.4f}")

print("\n>>> Se p e' 2,2,3,3(Schwarz?), a ORDEM e' um inteiro limpo.")
print("    SimpVisser era AMBIGUO no #09 (4/6). Aqui veja se e' estavel.")

print("\n" + "="*72)
print("2. A DEGENERESCENCIA: Fisher em f(r) vs em delta(r)")
print("="*72)
# em f(r): 2 params (rs, l). em delta: 2 params (C, l). Sem ruido, usa jacobiano.
def jac_rho(fun, p, step=1e-6):
    """rho de correlacao dos parametros via J^T J."""
    p = np.asarray(p, float)
    J = np.zeros((r.size, p.size))
    for i in range(p.size):
        pp = p.copy(); pp[i] += step*max(1,abs(p[i]))
        pm = p.copy(); pm[i] -= step*max(1,abs(p[i]))
        J[:,i] = (fun(r,pp)-fun(r,pm))/(pp[i]-pm[i])
    # normaliza: correlacao de parametros = inv(J^T J) normalizada
    C = np.linalg.pinv(J.T@J)
    d = np.sqrt(np.diag(C))
    return C[0,1]/(d[0]*d[1])

# modelo f com (rs,l)
def f_hay(r,rs,l): return 1 - rs*r**2/(r**3+l**3)
def f_bar(r,rs,l): return 1 - rs*r**2/(r**2+l**2)**1.5
def f_sv(r,rs,l):  return 1 - rs/np.sqrt(r**2+l**2)
# modelo delta com (C,l), p fixo no valor verdadeiro
def d_hay(r,C,l,p=3): return -C/(r**p+l**p)
def d_bar(r,C,l,p=2): return -C*1.5*l**2/r**2/blob if False else -C*(l/r)**2
def d_generic(r,C,l,p): 
    with np.errstate(all='ignore'):
        return -C*(l/r)**p

print(f"{'geometria':<13}{'rho em f(r)':>14}{'rho em delta(r)':>18}")
print("-"*47)
for n, ff, dd, ptrue in (("Hayward",f_hay,d_hay,3.0),
                         ("Bardeen",f_bar,d_bar,2.0),
                         ("SimpVisser",f_sv,lambda r,C,l,p=2: -C*(l/r)**p,2.0)):
    rho_f = jac_rho(ff, [RS,1.0])
    rho_d = jac_rho(lambda rr,C,l: dd(rr,C,l), [P[n][1],1.0])
    print(f"{n:<13}{rho_f:>14.4f}{rho_d:>18.4f}")

print("\n>>> Se |rho| cai perto de 0 em delta, a massa central fatorizou e a")
print("    degenerescencia do #02 (rho=0.92) desaparece por construcao.")
