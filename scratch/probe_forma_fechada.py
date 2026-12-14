"""#29: a forma fechada do caso NAO-puro: u = r^p + C.

O que ficou aberto no #28: por que o expoente e' 9.70 e nao 9?
A pista: W = u^(-2c) com u = r^1.5 + 0.8 e' menor que r^-6 em r pequeno.

A integral e':
    I(rmin) = int_{rmin}^{inf} r^(-2m) u^(-2c) dr,   u = r^p + C

Substituir:   t = C/r^p  =>  r = (C/t)^(1/p),  dr = -(1/p) C^(1/p) t^(-1/p-1) dt
    r^(-2m) = (C/t)^(-2m/p) = C^(-2m/p) t^(2m/p)
    u = C(1 + 1/t)  =>  u^(-2c) = C^(-2c) (1+1/t)^(-2c) = C^(-2c) (t/(t+1))^(2c)

    I = (C^(1/p)/p) C^(-2m/p) C^(-2c) int_0^{t0} t^(2m/p - 1/p - 1) (t/(t+1))^(2c) dt
      = (C^(1/p - 2m/p - 2c)/p) int_0^{t0} t^(alpha) (t/(t+1))^(2c) dt
    alpha = 2m/p - 1/p - 1 = (2m-1)/p - 1
    t0 = C/rmin^p

Para rmin -> 0, t0 -> inf e a integral diverge como t0^(alpha+2c+1) quando
alpha+2c+1 > 0, i.e.
    I ~ t0^( (2m-1)/p + 2c )
      = (C/rmin^p)^((2m-1)/p + 2c)

=> Var = 1/I ~ C^-(...) rmin^(p*((2m-1)/p + 2c)) = rmin^(2m-1+2cp)
   que e' exatamente a forma PURA! Logo o expoente assintotico e' o mesmo.

A CORRECAO vem de rmin FINITO: a integral vai de 0 a t0, nao a inf. Para
t0 grande, int_0^t0 t^(a) (1 - 2c/(t+1) + ...) dt tem correcao -2c t0^(a)
relativa a t0^(a+1)/(a+1) ...

Testar: o expoente efetivo deve ser 2m-1+2cp + correcao(t0), com
t0 = C/rmin^p. Verificar se
    beta_efetivo = 2cp + 2m - 1 + delta(t0),  t0 = C/rmin^p
e medir delta(t0).
"""
import math
import numpy as np

def var_analitico(rmin, p, C, m, c, rmax=1e8):
    """Integra numericamente int r^(-2m) (r^p+C)^(-2c) dr em log-space."""
    r = np.geomspace(rmin, rmax, 40000)
    lu = np.log(r**p + C)
    lI = -2*m*np.log(r) - 2*c*lu
    lI = lI - lI.max()
    return 1.0/np.trapezoid(np.exp(lI), r)

def Var_proj_modelo(rmin, p=1.5, C=0.8, m=2, c=2.0, rmax=1e5, N=8000):
    """Var projetada do modelo real (u = r^p + C), N FIXO."""
    r = np.geomspace(rmin, rmax, N)
    u = r**p + C
    lu = np.log(u); lW = -2*c*lu; lW = lW - lW[-1]
    W = np.exp(lW)
    X = np.column_stack([r**(p-0.0), np.ones_like(r), r**(-m)])
    # cuidado: o regressor dominante e' r^p; e o termo constante
    X = np.column_stack([r**p, np.ones_like(r), r**(-m)])
    return float(np.linalg.inv(X.T@(X*W[:,None]))[-1,-1])

print("="*90)
print("1) t0 = C/rmin^p e o expoente efetivo")
print("="*90)
p,C,m,c = 1.5, 0.8, 2, 2.0
beta_puro = 2*c*p + 2*m - 1
print(f"  p={p}, C={C}, m={m}, c={c}  =>  beta_puro = {beta_puro:.0f}")
print(f"  {'rmin':>10}{'t0=C/rmin^p':>14}{'beta_efet':>12}"
      f"{'delta':>10}")
for rmin in (1e0,1e1,1e2,1e3,1e4,1e5):
    v1 = var_analitico(rmin, p,C,m,c)
    v2 = var_analitico(rmin*3, p,C,m,c)
    be = math.log(v2/v1)/math.log(3)
    t0 = C/rmin**p
    print(f"  {rmin:>10.0e}{t0:>14.4e}{be:>12.4f}{be-beta_puro:>10.4f}")
print()
print("  Se delta -> 0 quando t0 -> 0, o 9.70 e' correcao de t0 finito.")
print("  t0 = C/rmin^p: em rmin=3.2, t0 =", 0.8/3.2**1.5)

print()
print("="*90)
print("2) o MODELO PROJETADO (com W ancorado) da' o mesmo?")
print("="*90)
print(f"  {'rmin':>10}{'beta (proj modelo)':>20}{'beta analitico':>16}")
for rmin in (1e1,1e2,1e3,1e4):
    v1 = Var_proj_modelo(rmin); v2 = Var_proj_modelo(rmin*3)
    bm = math.log(v2/v1)/math.log(3)
    a1 = var_analitico(rmin,p,C,m,c); a2 = var_analitico(rmin*3,p,C,m,c)
    ba = math.log(a2/a1)/math.log(3)
    print(f"  {rmin:>10.0e}{bm:>20.4f}{ba:>16.4f}")
print()
print("  Se baterem, o modelo projetado E' a integral -- e a forma fechada")
print("  da integral e' a lei do expoente.")

print()
print("="*90)
print("3) tentativa de forma fechada para o expoente com t0")
print("="*90)
print("  I(t0) = int_0^t0 t^a (t/(t+1))^(2c) dt,  a = (2m-1)/p - 1")
a = (2*m-1)/p - 1
print(f"  a = (2*{m}-1)/{p} - 1 = {a:.4f};  a+2c = {a+2*c:.4f}")
print("  Para t0 grande: I ~ t0^(a+2c+1)/(a+2c+1) * [1 + correcoes]")
_p_ef = p*((2*m-1)/p + 2*c)
print(f"  expoente em rmin: p*(a+2c) = {_p_ef:.4f}")
print(f"  = 2m-1+2cp = {2*m-1+2*c*p:.4f}  <- igual ao puro. Confirmado.")
print()
print("  A correcao 1/t0: o integrando t^a (1+1/t)^(-2c)")
print("  = t^a (1 - 2c/t + c(2c+1)/t^2 - ...)")
print("  => I = t0^(a+1)/(a+1) - 2c t0^a/a + ...")
print("  => Var ~ (a+1) t0^-(a+1) * [1 + 2c(a+1)/(a t0) + ...]")
print()
print("  Predicao: Var(rmin) ~ rmin^(2m-1+2cp) * [1 + K/rmin^p]")
print("  com K = 2c(a+1)/(a * C^1) * ... -- testar o sinal e ordem.")
print()
print(f"  a+1 = {a+1:.4f}; 2c(a+1)/a = {2*c*(a+1)/a:.4f}")
print(f"  Predicao: expoente efetivo = beta_puro + (p * 2c(a+1)/a) * (1/t0) * ...")
print("  Isso e' uma correcao POSITIVA se a>0 => expoente efetivo > puro.")
print("  Medido 9.70 > 9: SINAL BATE.")
