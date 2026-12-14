"""A FAMILIA OTIMA: qual base de funcoes maximiza PR com span fixo?

Lei: PR = span / int(rho^2). Maximizar PR = MINIMIZAR int(rho^2)
sujeito a rho(0)=1 (correlacao propria = 1) e rho sendo kernel de
correlacao valido (PSD).

Truque: para span FIXO, isso e' um problema variacional classico.
Cauchy-Schwarz: int rho^2 >= (int rho)^2 / L ... nao ajuda porque
rho nao tem sinal fixo.

Mas: rho(t) = exp(-|t|^(2nu)) (familia estavel). nu=1/2 e' exponencial,
nu=1 e' gaussiana. Vamos:
  (a) varrer nu e achar o otimo
  (b) testar rho com cauda COMPACTA (kernel de suporte finito):
      rho(t) = 1-|t|/a para |t|<a  (triangular) => int rho^2 = 2a/3
      Como span/PR = int rho^2, e queremos int pequeno, a deve ser pequeno
      MAS entao rho decai rapido em u => as funcoes-base sao quase ortogonais
"""
import numpy as np
from scipy import integrate

def PR_traco(R):
    t1=np.trace(R); t2=np.sum(R*R); return float(t1*t1/t2)

def run_kernel(rho, span=40.0, N=400):
    u=np.linspace(0,span,N)
    R=rho(u[:,None]-u[None,:])
    return PR_traco(R)

print("="*82)
print("A) FAMILIA EXP(-|t|^(2nu)) -- varre nu")
print("="*82)
print(f"  {'nu':>6}{'int rho^2':>12}{'PR med':>10}{'span/int':>10}")
best=(0,None)
for nu in (0.15,0.25,0.35,0.5,0.7,1.0,1.5,2.0,3.0):
    rho=lambda t,nu=nu: np.exp(-np.abs(t)**(2*nu))
    I=integrate.quad(lambda t: float(np.exp(-np.abs(t)**(2*nu)))**2,-60,60,limit=400)[0]
    pr=run_kernel(rho)
    print(f"  {nu:>6.2f}{I:>12.5f}{pr:>10.3f}{40.0/I if I>0 else 0:>10.3f}")
    if pr>best[0]: best=(pr,nu)
print(f"  melhor nu = {best[1]}  (PR={best[0]:.2f})")

print()
print("="*82)
print("B) KERNEL DE SUPORTE COMPACTO: rho(t)=max(0,1-|t|/a)")
print("   int rho^2 = 2a/3  =>  PR = span*3/(2a)")
print("="*82)
print(f"  {'a':>7}{'int rho^2':>12}{'PR med':>10}{'span*3/(2a)':>13}{'erro %':>8}")
for a in (0.5,1.0,2.0,4.0,8.0):
    rho=lambda t,a=a: np.maximum(0.0,1.0-np.abs(t)/a)
    I=2*a/3
    pr=run_kernel(rho)
    pred=40*3/(2*a)
    print(f"  {a:>7.1f}{I:>12.4f}{pr:>10.3f}{pred:>13.3f}{100*abs(pr-pred)/pr:>8.2f}")
print(f"  a->0: PR -> N (=400). Todos os modos resolviveis.")
print(f"  MAS rho(a) -> 0 rapido significa kernel quase-delta em u,")
print(f"  isto e', as funcoes-base ficam quase-ortogonais.")

print()
print("="*82)
print("C) O LIMITE FISICO: quao rapido PODE decorrelacionar?")
print("   Uma base de potencia 1/r^m tem rho(t) = sech(t/2) OBRIGATORIAMENTE.")
print("   Para rho mais estreito, precisa de OUTRA familia de funcoes.")
print("   Exemplos com o MESMO span e seus ganhos:")
print("="*82)
cands={
 "leis de potencia (sech(t/2))": lambda t: 1/np.cosh(t/2),
 "exponencial em u (exp(-|t|))": lambda t: np.exp(-np.abs(t)),
 "gaussiana em u":               lambda t: np.exp(-t*t/2),
 "gauss estreita":               lambda t: np.exp(-2*t*t),
 "triangular a=1":               lambda t: np.maximum(0,1-np.abs(t)),
 "triangular a=0.5":             lambda t: np.maximum(0,1-2*np.abs(t)),
}
print(f"  {'família':<32}{'PR':>9}{'ganho':>9}{'N colunas':>11}")
base=run_kernel(cands["leis de potencia (sech(t/2))"])
for k,f in cands.items():
    pr=run_kernel(f)
    print(f"  {k:<32}{pr:>9.2f}{pr/base:>9.2f}x")
