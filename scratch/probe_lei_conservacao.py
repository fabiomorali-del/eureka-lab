"""A LEI DE CONSERVACAO DO DESENHO:

    lambda_1 * PR = N * K(rho),     K(rho) = int(rho) / int(rho^2)

Derivacao:
  lambda_1 ~ N * int(rho) / span      (Szego, phi(0)=sum rho = int rho)
  PR       = span / int(rho^2)        (Szego, ja' verificado)
  produto  = N * int(rho)/int(rho^2)  [span cancela]

Interpretacao: o "sinal maximo" (lambda_1) e o "numero de modos" (PR) sao
inversamente proporcionais. CONCENTRAR o kernel compra SNR e paga em modos.
"""
import numpy as np
from scipy import integrate

def R_kernel(u,rho): return rho(u[:,None]-u[None,:])

def med(rho, span=40.0, N=500):
    u=np.linspace(0,span,N)
    ev=np.linalg.eigvalsh(R_kernel(u,rho))[::-1]
    ev=ev[ev>1e-12]
    PR=(ev.sum()**2)/np.sum(ev**2)
    return ev[0], PR

def integrais(rho):
    I1=integrate.quad(lambda t: float(rho(np.array([t]))[0]),-200,200,limit=500)[0]
    I2=integrate.quad(lambda t: float(rho(np.array([t]))[0])**2,-200,200,limit=500)[0]
    return I1,I2

fam={
 "sech(t/2) potencias": (lambda t: 1/np.cosh(t/2), "2pi/4"),
 "sech(t)":             (lambda t: 1/np.cosh(t),   "pi/2"),
 "exp(-|t|)":           (lambda t: np.exp(-np.abs(t)), "2/1"),
 "gauss exp(-t^2/2)":   (lambda t: np.exp(-t*t/2), "sqrt(2pi)/sqrt(pi)=sqrt2"),
 "triang a=1":          (lambda t: np.maximum(0,1-np.abs(t)), "1/(2/3)=1.5"),
 "triang a=4":          (lambda t: np.maximum(0,1-np.abs(t)/4), "4/(8/3)=1.5"),
}
print("="*88)
print("lambda_1 * PR = N * int(rho)/int(rho^2)   [span cancela]")
print("="*88)
print(f"  {'familia':<22}{'K medido':>10}{'K=int1/int2':>13}{'erro %':>8}"
      f"{'lam1PR/N':>11}{'K analitico':>13}")
for k,(f,nota) in fam.items():
    l1,pr=med(f)
    I1,I2=integrais(f)
    K=I1/I2
    medido=l1*pr/500
    print(f"  {k:<22}{medido:>10.4f}{K:>13.4f}{100*abs(medido-K)/K:>8.2f}"
          f"{medido:>11.3f}{K:>13.5f}")
print()
print("  K analitico por kernel:")
print("    sech(t/2): int=2pi=6.2832, int^2=4      -> K = 1.5708")
print("    sech(t):   int=pi=3.1416,  int^2=2      -> K = 1.5708  (MESMO!)")
print("    exp(-|t|): int=2,          int^2=1      -> K = 2.0000")
print("    gauss/2:   int=sqrt(2pi),  int^2=sqrt(pi) -> K = sqrt(2)=1.4142")
print("    triang a:  int=a,          int^2=2a/3   -> K = 1.5000  (indep de a)")

print()
print("="*88)
print("CONSEQUENCIA: o orcamento. N e' fixo, entao lam1*PR e' FIXO.")
print("Quer mais modos? Paga com SNR. Quer mais SNR? Paga com modos.")
print("="*88)
print(f"  {'familia':<22}{'K':>8}{'lam1 (N=500)':>14}{'PR':>9}{'modos com SNR>3':>17}")
for k,(f,_) in fam.items():
    l1,pr=med(f)
    print(f"  {k:<22}{integrais(f)[0]/integrais(f)[1]:>8.3f}{l1:>14.2f}{pr:>9.2f}"
          f"{min(pr,l1/9):>17.1f}")
print()
print("  ultima coluna = min(PR, lam1/9): modos identificaveis com z=3 e")
print("  energia unitaria. O limite e' o MENOR dos dois, e ambos vem de K.")
