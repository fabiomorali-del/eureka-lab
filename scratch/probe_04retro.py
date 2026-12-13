import numpy as np
from scipy import stats
# O que o #04 realmente exigia?
N=200; dof=N-2; CORTE=1.5
sd=np.sqrt(2/dof)
print(f"#04: N={N}, dof={dof}, corte fixo chi2_red>{CORTE}")
print(f"  sd do null em chi2_red = {sd:.4f}")
print(f"  corte em unidades de sd acima do null = {(CORTE-1)/sd:.2f} sigma")
print(f"  e necessario para passar o corte = {np.sqrt((CORTE-1)*dof/N):.4f} sigma")
print(f"  limiar EXATO a 3 sigma (FPR 0.27%) = {stats.chi2.isf(2.7e-3,dof)/dof:.4f}")
print(f"  -> o #04 operou efetivamente a ~{(CORTE-1)/sd:.1f} sigma, nao 3\n")
print("Poder a N=200 com o limiar calibrado (3 sigma):")
for nome,e in (("Hayward",0.3088),("Bardeen",0.2766),("SimpVisser",0.0652),("Exponencial",1.5655)):
    from scipy.stats import norm
    lam=N*e**2; z=lam/np.sqrt(2*dof)
    print(f"  {nome:<12} e={e:.4f} lam={lam:.1f} z={z:.2f} poder=Phi({z:.2f}-3.00)={norm.cdf(z-3.0)*100:.1f}%")
print("\nN necessario p/ 95% com limiar calibrado (z_a=3, z_b=1.645):")
for nome,e in (("Hayward",0.3088),("Bardeen",0.2766),("SimpVisser",0.0652),("Exponencial",1.5655)):
    N95=2*((3.0+1.645)/e**2)**2
    print(f"  {nome:<12} N95={N95:>10.0f}  (o #04 usou 200)")
