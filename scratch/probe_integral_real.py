"""#29b: a integral I(rmin) = int r^(-2m) (r^p + C)^(-2c) dr.

CONVERGENCIA: para r grande, integrando ~ r^(-2m-2cp) = r^-(2m+2cp).
  2m+2cp = 2*2+2*2*1.5 = 10 > 1  => CONVERGE.
Para r pequeno (r->0): (r^p+C)^(-2c) -> C^(-2c) constante, e r^(-2m).
  Se 2m > 1, diverge em r->0. Mas rmin > 0 corta.

Logo I(rmin) = int_{rmin}^inf e' FINITA e DECRESCE conforme rmin sobe.
Var ~ 1/I ~ rmin^(2m-1 + 2cp) -- e' isso que quero medir.

MEU ERRO no probe anterior: usei `rmax=1e8` e `np.trapezoid` com escala log;
o integrando em log-space `lI - lI.max()` perde a magnitude ABSOLUTA,
entao 1/integral fica sem sentido (deu -1.0000 de expoente). Recalcular
mantendo a escala absoluta.
"""
import math
import numpy as np

def I_direto(rmin, p, C, m, c, rmax=None, N=200000):
    """int_{rmin}^{inf} r^(-2m)(r^p+C)^(-2c) dr, sem normalizacao."""
    if rmax is None:
        rmax = max(1e6, 100*rmin)
    r = np.geomspace(rmin, rmax, N)
    f = r**(-2*m)*(r**p + C)**(-2*c)
    return float(np.trapezoid(f, r))

def I_gauss_transf(rmin, p, C, m, c, N=200000):
    """Troca t = r^p/C; integra em t com a Jacobiana correta."""
    t0 = C/rmin**p
    # int_{rmin}^inf: t vai de t0 a 0
    t = np.geomspace(t0, 1e-12, N)
    r = (C/t)**(1/p)
    drdt = (C**(1/p)/p)*t**(-1/p - 1)
    f = r**(-2*m)*(r**p + C)**(-2*c)*drdt
    integ = np.trapezoid(f, t)  # t decrescente: trapezoid da' negativo
    return abs(integ)

print("="*92)
print("1) duas rotas para I(rmin): direta e por troca de variavel t=r^p/C")
print("="*92)
p,C,m,c = 1.5, 0.8, 2, 2.0
print(f"  p={p} C={C} m={m} c={c}  expoente esperado = {2*m-1+2*c*p:.0f}")
print(f"  {'rmin':>9}{'I direto':>15}{'I troca':>15}{'razao':>10}"
      f"{'beta_direto':>13}{'beta_troca':>12}")
for rmin in (1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6):
    i1 = I_direto(rmin,p,C,m,c)
    i2 = I_gauss_transf(rmin,p,C,m,c)
    i1n = I_direto(rmin*10,p,C,m,c)
    i2n = I_gauss_transf(rmin*10,p,C,m,c)
    b1 = math.log(i1/i1n)/math.log(10)
    b2 = math.log(i2/i2n)/math.log(10)
    print(f"  {rmin:>9.0e}{i1:>15.6e}{i2:>15.6e}{i1/i2:>10.6f}"
          f"{b1:>13.4f}{b2:>12.4f}")
print()
print("  beta = d ln(1/I)/d ln(rmin) = -d ln I/d ln rmin")
print("  Se beta -> 9, a forma fechada esta' confirmada.")

print()
print("="*92)
print("2) Var ~ 1/I e' o objeto? comparar com a variancia projetada do modelo")
print("="*92)
def Var_proj(rmin, p=1.5, C=0.8, m=2, c=2.0, rmax=1e5, N=8000):
    r = np.geomspace(rmin, rmax, N)
    u = r**p + C
    lu = np.log(u); lW = -2*c*lu; lW = lW - lW[-1]
    W = np.exp(lW)
    X = np.column_stack([r**p, np.ones_like(r), r**(-m)])
    return float(np.linalg.inv(X.T@(X*W[:,None]))[-1,-1])
print(f"  {'rmin':>9}{'1/I':>15}{'Var proj':>15}{'Var/(1/I)':>12}")
for rmin in (1e1,1e2,1e3,1e4):
    v = 1.0/I_direto(rmin,p,C,m,c)
    vp = Var_proj(rmin)
    print(f"  {rmin:>9.0e}{v:>15.6e}{vp:>15.6e}{vp/v:>12.6f}")
print()
print("  ATENCAO: 1/I ignora a PROJECAO (FWL). O #27 mostrou que isso da'")
print("  fator 43.9x na CONSTANTE. O EXPOENTE deve bater; a constante nao.")

print()
print("="*92)
print("3) onde nasce o 9.70: t0 = C/rmin^p")
print("="*92)
print("  Derivacao: I = (C^(1/p-2m/p-2c)/p) int_0^t0 t^a (t/(t+1))^(2c) dt")
a_exp = (2*m-1)/p - 1
print(f"  a = (2m-1)/p - 1 = {a_exp:.4f}")
print(f"  int_0^t0 t^a (t/(t+1))^(2c) dt ~ t0^(a+1)/(a+1) para t0 -> 0")
print(f"  Mas t0 = C/rmin^p -> 0 quando rmin -> inf. Entao para rmin GRANDE,")
print(f"  I ~ t0^(a+1)/(a+1) => Var ~ 1/I ~ t0^-(a+1) = (C/rmin^p)^-(a+1)")
print(f"  expoente = p*(a+1) = p*((2m-1)/p) = {p*(a_exp+1):.4f} = 2m-1")
print()
print("  OPA: isso da' 2m-1 = 3, nao 9. O termo 2c NAO entra nessa expansao!")
print("  Porque (t/(t+1))^(2c) -> (t)^(2c) para t->0, nao -> 1.")
print()
print("  Recalcular: t^a (t/(t+1))^(2c) = t^(a+2c) (1+t)^(-2c)")
print(f"  a+2c = {a_exp+2*c:.4f}")
print(f"  int ~ t0^(a+2c+1)/(a+2c+1) para t0 -> 0")
print(f"  Var ~ t0^-(a+2c+1) = rmin^(p*(a+2c+1))")
print(f"  expoente = p*(a+2c+1) = p*((2m-1)/p+2c) = {p*(a_exp+2*c+1):.4f}")
print(f"  = 2m-1+2cp = {2*m-1+2*c*p:.4f}  <- CONFIRMA 9.")
print()
print("  Entao o expoente assintotico (rmin -> inf) e' 9 exato.")
print("  O 9.70 medido em rmin=1e3..1e4 esta' na REGIAO DE TRANSICAO, onde")
print("  t0 = C/rmin^p ainda nao e' desprezivel:")
for rmin in (1e2,1e3,1e4,1e5,1e6,1e8):
    print(f"    rmin={rmin:.0e}: t0 = C/rmin^p = {C/rmin**p:.3e}")
print("  Para t0 -> 0 (rmin=1e8) o expoente deve tender a 9.")
