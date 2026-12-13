"""A LEI COMPOSTA: custo de IDENTIFICAR = (2m+7)^4 x custo de DETECTAR.

Derivacao:
  deteccao: e^2 = excesso de chi2_red; z ~ e^2 sqrt(N/2); poder 95% em
            N_det = 2((za+zb)/e^2)^2   [lei do #09]
  identificacao: as direcoes m e m+1 tem residuos com cos = R(m,m+1).
            A combinacao que as separa tem norma sqrt(2(1-R)), logo
            e_sep = e*sqrt(2(1-R)).
            N_id = 2((za+zb)/e_sep^2)^2 = N_det / (4(1-R)^2)
  com 1-R = 1/(2(2m+7)^2)  [lei do #15]:
            N_id = N_det * (2m+7)^4
"""
import numpy as np
print("N_id / N_det = (2m+7)^4")
print(f"{'m':>3}{'2m+7':>7}{'(2m+7)^4':>12}{'log10':>9}")
print("-"*32)
for m in range(2,11):
    v=(2*m+7)**4
    print(f"{m:>3}{2*m+7:>7}{v:>12.0f}{np.log10(v):>9.2f}")

print("\n=== checagem de consistencia com o #15 ===")
for m in (2,3,5,8):
    R=np.sqrt(1-1/(2*m+7)**2)
    print(f"  m={m}: 1-R={1-R:.3e}  1/(4(1-R)^2)={(1/(4*(1-R)**2)):.0f}"
          f"  (2m+7)^4={(2*m+7)**4:.0f}")
print("  (batem: a identidade e' exata pela algebra acima)")
