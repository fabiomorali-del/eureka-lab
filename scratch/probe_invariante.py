"""O INVARIANTE: lambda_1 * PR = K * span, com K ~ 15?

Se vale para TODAS as familias, e' uma lei de conservacao do desenho:
    (sinal maximo no modo 1) x (numero de modos) = constante * span

Teste em 6 familias, variando span e N.
"""
import numpy as np

def R_kernel(u, rho):
    return rho(u[:,None]-u[None,:])

def stats(rho, span, N=500):
    u=np.linspace(0,span,N)
    ev=np.linalg.eigvalsh(R_kernel(u,rho))[::-1]
    ev=ev[ev>1e-12]
    PR=(ev.sum()**2)/np.sum(ev**2)
    return ev[0], PR, ev[0]*PR/span, ev[0]*PR

fam={
 "sech(t/2) potencias": lambda t: 1/np.cosh(t/2),
 "sech(t)":             lambda t: 1/np.cosh(t),
 "exp(-|t|)":           lambda t: np.exp(-np.abs(t)),
 "gauss exp(-t^2/2)":   lambda t: np.exp(-t*t/2),
 "triang a=1":          lambda t: np.maximum(0,1-np.abs(t)),
 "triang a=4":          lambda t: np.maximum(0,1-np.abs(t)/4),
}
print("="*84)
print("lambda_1 * PR / span  -- e' constante universal?")
print("="*84)
print(f"  {'familia':<22}{'span':>6}{'lam1':>10}{'PR':>9}{'lam1*PR/span':>15}")
for k,f in fam.items():
    for span in (20.0,40.0,80.0):
        l1,pr,inv,_=stats(f,span)
        print(f"  {k:<22}{span:>6.0f}{l1:>10.3f}{pr:>9.2f}{inv:>15.3f}")
    print()

print("="*84)
print("VERIFICACAO ANALITICA")
print("="*84)
print("  Para Toeplitz: lam_1 ~ N * phi(0)/... e PR = span/int(rho^2).")
print("  Se lam1 = c1*N*w/span (w=largura efetiva) e PR = span/(c2*w)")
print("  entao lam1*PR = c1*N/c2 independente de span. Mas medimos /span const.")
print("  => lam1 ~ c*span/N * something. Vamos isolar N:")
print()
print(f"  {'familia':<20}{'N':>5}{'span':>7}{'lam1':>10}{'lam1*N/span':>13}{'lam1*PR/span':>15}")
for k,f in (("sech(t/2)",lambda t:1/np.cosh(t/2)),("triang a=1",lambda t:np.maximum(0,1-np.abs(t)))):
    for N in (200,500,1000):
        l1,pr,inv,_=stats(f,40.0,N)
        print(f"  {k:<20}{N:>5}{40:>7}{l1:>10.3f}{l1*N/40:>13.3f}{inv:>15.3f}")
