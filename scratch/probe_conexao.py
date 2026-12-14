"""#27: LIGAR A ALGEBRA AO MODELO REAL DO PROJETO.

O modelo real (exp 07/13):
    1/Omega = r^1.5/sqrt(M) + a + k * a * R0^2 / r^2
base = {r^1.5, 1, r^-2},  deformacao = r^-2  (m=2 da minha familia)

ENTAO: o objeto FISICO e' a Gram do r^-2 PROJETADO no ortogonal de
span{r^1.5, 1} -- que e' exatamente o objeto do #20, nao o do #22-#25.

No #23 eu conclui "o #20 mede outro objeto e o 7 nao se transporta". Correto
como algebra, mas ERRADO em importancia: o objeto projetado E' o fisico.
O erro foi meu, ao tratar a Gram crua (#21-#25) como "o" objeto.

A LEI DO #22 ainda vale, mas para a matriz ERRADA. Preciso da versao
projetada:

    G_proj = Gram de Proj(r^-2) com peso w
    Var(k_hat) = sigma^2 / G_proj

e comparar com:
  (a) a formula crua     sigma^2 r_min^9 (H^-1)_22   (#22)
  (b) a variancia GLS real do ajuste de 3 parametros

Se (a) != (b), entao a lei do #22 NAO se aplica ao modelo do projeto, e isso
tem que ser dito.
"""
import numpy as np

M, A, R0 = 1.5, 0.8, 10.0
EPS = 1e-5
C_W = 6.0

def om_def(r, k):
    return np.sqrt(M)/(r**1.5 + A*(1.0+k*(R0/r)**2)*np.sqrt(M))

def base(r):
    return np.column_stack([r**1.5, np.ones_like(r), r**-2.0])

print("="*90)
print("1) o modelo real: 1/Omega = r^1.5/sqrt(M) + a + k*a*R0^2/r^2 ?")
print("="*90)
r = np.geomspace(3.2, 200.0, 50)
k0 = 0.013
# pela definicao
u1 = 1.0/om_def(r, k0)
# pela algebra
u2 = r**1.5/np.sqrt(M) + A + k0*A*R0**2/r**2
print(f"  max|definicao - algebra| = {np.max(np.abs(u1-u2)):.3e}")
print("  => a base e' {r^1.5, 1, r^-2} e a deformacao e' r^-2. CONFIRMADO.")

print()
print("="*90)
print("2) a variancia GLS REAL de k no modelo de 3 parametros")
print("="*90)
# sigma_u = eps/Omega^2 (do exp13)
sigma_u = EPS/om_def(r, k0)**2
W = 1.0/sigma_u**2
X = base(r)
XtWX = X.T @ (X*W[:,None])
cov = np.linalg.inv(XtWX)
print(f"  cov diagonal = {np.diag(cov)}")
print(f"  Var(k) real   = {cov[2,2]:.6e}")
print(f"  sigma(k) real = {np.sqrt(cov[2,2]):.6e}")
print()
print("  (esta e' a resposta honesta para o modelo do projeto)")

print()
print("="*90)
print("3) a formula do #22 aplicada a este caso")
print("="*90)
print("  #22: Var = sigma^2 r_min^(2m+c-1) (H^-1)_mm")
print("  Mas o #22 assume Gram CRUA, sem projetar. Aqui ha' projeto.")
print()
# Gram crua da deformacao sozinha (N=1)
G_cru = np.sum(W * (r**-2.0)**2)
print(f"  Gram CRUA de r^-2:  G = sum w (r^-2)^2 = {G_cru:.6e}")
print(f"  Var_assim = 1/G    = {1/G_cru:.6e}")
print(f"  vs Var real        = {cov[2,2]:.6e}   (razao {cov[2,2]*G_cru:.3f}x)")
print()
print("  A formula crua IGNORA que r^1.5 e 1 estao no modelo e absorvem")
print("  parte da informacao. Por isso subestima a variancia.")

print()
print("="*90)
print("4) Gram PROJETADA (o objeto do #20) e a variancia certa")
print("="*90)
# projetar r^-2 no ortogonal de span{r^1.5,1} com peso W
X2 = np.column_stack([r**1.5, np.ones_like(r)])
A2 = X2.T @ (X2*W[:,None])
t = r**-2.0
b = np.linalg.solve(A2, X2.T @ (t*W))
tproj = t - X2@b
G_proj = np.sum(W*tproj**2)
print(f"  ||r^-2 projetado||^2_W = {G_proj:.6e}")
print(f"  Var = 1/G_proj          = {1/G_proj:.6e}")
print(f"  Var real (GLS 3 param)  = {cov[2,2]:.6e}")
print(f"  razao                   = {cov[2,2]*G_proj:.6f}")
print()
print("  Se a razao for 1.000, a Gram PROJETADA da' a variancia exata --")
print("  e entao o objeto do #20 E' o fisico, e o #22 precisa dessa correcao.")

print()
print("="*90)
print("5) o expoente de r_min vale para a versao PROJETADA?")
print("="*90)
print("  Var(k) ~ r_min^(2m+c-1) era do #22 CRU. Testar o mesmo expoente")
print("  para a versao projetada, que e' a fisica.")
print(f"  {'r_min':>8}{'Var real':>16}{'Var/ r_min^9':>18}")
for rmin in (2.0, 3.2, 4.36, 6.0, 10.0):
    rr = np.geomspace(rmin, 200.0, 200)
    su = EPS/om_def(rr, k0)**2
    Wl = 1.0/su**2
    Xl = base(rr)
    cv = np.linalg.inv(Xl.T @ (Xl*Wl[:,None]))
    print(f"  {rmin:>8.2f}{cv[2,2]:>16.6e}{cv[2,2]/rmin**9:>18.6e}")
print()
print("  Expoente 2m+c-1 = 2*2+5 = 9. Se Var/r_min^9 for constante, o")
print("  expoente do #22 VALE para a versao projetada. Se nao, o #22 so'")
print("  vale para o modelo estilizado e precisa de ressalva.")
