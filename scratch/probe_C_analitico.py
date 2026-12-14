"""De onde vem 4.51? A constante e' analitica?

R = Toeplitz em u com gerador rho(du) = sech(du/2).
Simbolo (transformada de Fourier):  rho_hat(k) = pi * sech(pi*k)
Autovalores de Toeplitz com tamanho L e' ~ amostra de rho_hat em k.
PR = (sum lam)^2/sum lam^2. Para simbolo com banda:
  se rho_hat(k) = pi sech(pi k), entao rho_hat(k)^2 ~ pi^2 sech^2(pi k)
  integral de sech(pi k) dk = 1;  integral de sech^2(pi k) dk = 2/pi

Se o numero de amostras e' L/(2*pi) (densidade de Fourier), entao
  PR = [L/(2pi) int rho_hat]^2 / [L/(2pi) int rho_hat^2]
     = (L/(2pi)) * (int rho_hat)^2/(int rho_hat^2)
Com int pi sech(pi k) dk = 1 (normalizando) => PR = L/(2pi) * 1/(2/pi)... 
Calculando numericamente as integrais para nao errar.
"""
import numpy as np
from scipy import integrate

f  = lambda k: np.cosh(np.pi*k)**-1
f2 = lambda k: np.cosh(np.pi*k)**-2
I1 = integrate.quad(f, -40, 40, limit=400)[0]
I2 = integrate.quad(f2, -40, 40, limit=400)[0]
print(f"int sech(pi k) dk   = {I1:.10f}   (= 1)")
print(f"int sech^2(pi k) dk = {I2:.10f}   (= 2/pi = {2/np.pi:.10f})")
C_analitico = 2*np.pi * I2/I1**2
print(f"\nC = 2*pi * I2/I1^2 = {C_analitico:.6f}")
print(f"medido empiricamente = 4.51")
print(f"razao = {C_analitico/4.51:.4f}")

print()
print("="*78)
print("VERIFICACAO DIRETA: PR ~ (u_span)/(2*pi) * I1^2/I2 + 1")
print("="*78)
def R_de_u(u):
    x = np.exp(u)
    return 2*np.sqrt(np.outer(x,x))/(x[:,None]+x[None,:])
def PR(ev):
    ev=np.asarray([e for e in ev if e>1e-13],float)
    return float(ev.sum()**2/np.sum(ev**2))
print(f"  {'u_span':>8}{'PR medido':>11}{'C=4.51':>10}{'C_analit':>10}{'erro%':>8}")
for span in (2,4,6,8,10,14,18,25,35,50,80):
    u=np.linspace(0,span,20)
    ev=np.linalg.eigvalsh(R_de_u(u))[::-1]
    p=PR(ev)
    print(f"  {span:>8}{p:>11.4f}{1+span/4.51:>10.4f}{1+span/C_analitico:>10.4f}"
          f"{100*abs(p-(1+span/C_analitico))/p:>8.2f}")

print()
print("="*78)
print("PREDITOR PARA O EXPERIMENTO REAL (#13/#14/#15/#16)")
print("="*78)
print("  Para as ordens m=2..mmax com x=2m+6:")
print(f"  {'mmax':>5}{'u_span':>9}{'PR previsto':>13}{'PR medido':>11}")
for mmax in (3,5,8,11,20,50,100,400):
    ms=list(range(2,mmax+1))
    x=np.array([2*m+6 for m in ms],float)
    u=np.log(x)
    ev=np.linalg.eigvalsh(R_de_u(u))[::-1]
    span=u[-1]-u[0]
    print(f"  {mmax:>5}{span:>9.3f}{1+span/C_analitico:>13.4f}{PR(ev):>11.4f}")
print()
print("  => o 'PR=1.27 em 400 ordens' do #16 vem de u_span=2.78, nao de N.")
print("     A fisica tem ~1.6 modos. Adicionar ordens nao muda nada.")
