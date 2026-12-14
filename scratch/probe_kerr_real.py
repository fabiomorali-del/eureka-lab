"""#26 (CORRIGIDO): r_min=3.2 NAO e' o ISCO. O ISCO real e' 4.36.

FATO ESTABELECIDO AGORA:
  O projeto usa M=1.5, A=0.8 (experimento_02/03/06/07/08).
  r_isco(a=0.8, M=1.5) = 4.3600.
  R_MIN = 3.2 (experimento_13 em diante) e' o limite INFERIOR DA GRADE,
  nao o ISCO. Esta' 27% ABAIXO do ISCO.

Isso invalida a leitura fisica que eu vinha repetindo desde o #20
("r_min=3.2 e' o ISCO de Kerr, fisicamente fixo"). Nao e' fixo: e' escolha
de grade, e a grade entra DENTRO do ISCO -- regiao onde nao ha orbita estavel.

O QUE ISSO SIGNIFICA PARA #22/#24/#25:
  - A algebra (G = D H D, Var ~ r_min^(2m), det ~ r^-N^2) NAO depende de
    interpretacao fisica. Continua valida como matematica.
  - Mas a frase "r_min e' fixado pela fisica no ISCO" esta ERRADA. r_min e'
    escolha de grade, logo e' uma alavanca LIVRE -- o que e' melhor, nao pior.
  - E a grade entra em r < r_isco, onde nao ha orbita estavel: o modelo
    extrapola para dentro da regiao sem trajetorias. Isso e' um problema de
    VALIDADE do modelo, nao da algebra.

O GANHO REAL: se a grade fosse comecar no ISCO (4.36) em vez de 3.2, a
variancia AUMENTARIA por (4.36/3.2)^(2m+5). Baixar r_min ABAIXO do ISCO
"melhora" a precisao mas mede uma regiao que nao existe fisicamente.
"""
import numpy as np

M, A = 1.5, 0.8

def r_isco(a, M=M):
    a = float(a)
    if a >= 1.0: return M
    z1 = 1.0+(1.0-a**2)**(1/3)*((1+a)**(1/3)+(1-a)**(1/3))
    z2 = np.sqrt(3*a*a + z1*z1)
    return M*(3.0 + z2 - np.sqrt((3-z1)*(3+z1+2*z2)))

print("="*88)
print("1) O ISCO REAL do modelo (M=1.5, a=0.8)")
print("="*88)
ris = r_isco(A)
print(f"  M = {M}, a = {A}")
print(f"  r_isco(a={A}, M={M}) = {ris:.6f}")
print(f"  R_MIN usado na grade  = 3.2")
print(f"  razao R_MIN/r_isco    = {3.2/ris:.4f}  ({100*(1-3.2/ris):.1f}% abaixo)")
print()
print("  => r_min=3.2 NAO e' o ISCO. E' o piso da grade, dentro do ISCO.")
print()
print("  Tabela de ISCO para varios spins (M=1.5):")
print(f"  {'a':>6}{'r_isco':>10}{'R_MIN=3.2 esta':>20}")
for a in (0.0,0.3,0.5,0.7,0.8,0.9,0.95,0.99,1.0):
    r = r_isco(a)
    rel = "abaixo do ISCO" if 3.2 < r else "acima do ISCO"
    print(f"  {a:>6.2f}{r:>10.4f}{rel:>20}")
print()
print("  O R_MIN=3.2 fica dentro do ISCO para a < ~0.92:")
for a in (0.8,0.9,0.95,1.0):
    r = r_isco(a)
    print(f"    a={a}: r_isco={r:.4f}, 3.2 {'<' if 3.2<r else '>='} r_isco"
          f"  => {'INVALIDO (dentro)' if 3.2<r else 'ok'}")

print()
print("="*88)
print("2) consequencia: quanto custa usar r_min=3.2 em vez do ISCO?")
print("="*88)
print("  Var(c_m) ~ r_min^(2m+5). Usar 3.2 em vez de 4.36 INFLA a variancia.")
print("  (infla = pior; mas o numero fica 'bonito' por medir regiao inexistente)")
print(f"  {'m':>3}{'(4.36/3.2)^(2m+5)':>22}{'fator':>12}")
for m in (2,4,6,8):
    f = (ris/3.2)**(2*m+5)
    print(f"  {m:>3}{f:>22.3f}{f:>12.1f}x")
print()
print("  Entao a Var real (se a grade comecasse no ISCO) seria de 16x a 662x")
print("  MAIOR que a que eu reportei. O #22 nao errou a formula -- so' o")
print("  r_min usado nao corresponde ao que eu disse que era.")

print()
print("="*88)
print("3) o que a algebra NAO perde")
print("="*88)
print("  Identidades do #21: G = D H D, G(cr)=D_c G D_c, det G = r^-2S det H.")
print("  Todas sao identidades ALGEBRICAS em r. Valem para qualquer r, fecha")
print("  grade, ISCO ou nao. O que muda e' a INTERPRETACAO de r.")
print()
print("  Lei de variancia #22: Var = sigma^2 r^(2m+c-1) (H^-1)_mm. Tambem")
print("  algebrica. O r pode ser qualquer coisa; o que eu errei foi CHAMAR")
print("  r=3.2 de 'ISCO fixado pela fisica'.")
print()
print("  A leitura correta: r_min e' uma ALAVANCA LIVRE de desenho, e a")
print("  fisica impoe um piso (o ISCO) para que a medida faca sentido. Baixar")
print("  r_min abaixo do ISCO 'melhora' a precisao mas mede o vazio.")
