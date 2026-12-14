"""A LEI UNIFICADA:  razao_assintotica = min( 1/(4 r_min), (sqrt2-1)^2 )

LEITURA DOS DADOS (n=40, dps=100):
  r=1.0: max 0.2607 (k=4), depois CRUZA (sqrt2-1)^2=0.171573 em k=19
         (0.170792, 0.50% de erro) e colapsa por imprecisao.
  r=3.2: max 0.078503 (k=24)  vs 1/(4r)=0.078125   (0.48% de erro)
  r=5.0: max 0.049657 (k=29)  vs 1/(4r)=0.050000   (0.69% de erro)
  r=10 : max 0.024719 (k=29)  vs 1/(4r)=0.025000   (1.1% de erro)
  r=20 : max 0.012314 (k=29)  vs 1/(4r)=0.012500   (1.5% de erro)

A LEI: o decaimento satura no MAIOR dos dois mecanismos de perda:
  - (sqrt2-1)^2 = 0.171573  (Widom: estrutura de Hilbert, piso absoluto)
  - 1/(4 r_min)  = Cap([0,1/r])  (escala: o intervalo compactado)
  razao_inf = min dos dois.

CROSSOVER em 1/(4r) = (sqrt2-1)^2  =>  r* = 1/(4 (sqrt2-1)^2) = 1.4571

CONSEQUENCIA: para r_min=3.2 (ISCO) estamos 2.2x acima do crossover, entao o
decaimento e' 1/(4*3.2) = 0.078125. E o numero de ordens utilizaveis tem
forma fechada SEM a constante de Widom.
"""
import mpmath as mp
mp.mp.dps = 120

C2 = (mp.sqrt(2)-1)**2
RSTAR = 1/(4*C2)

print("="*92)
print("0) o crossover teorico")
print("="*92)
print(f"  (sqrt2-1)^2 = {mp.nstr(C2,12)}")
print(f"  r* = 1/(4(sqrt2-1)^2) = {mp.nstr(RSTAR,10)}")

def ratios(r, n, klist):
    rr = mp.mpf(r)
    ms = [mp.mpf(2+i) for i in range(n)]
    M = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            e = ms[i]+ms[j]+5
            M[i, j] = rr**(-e)/e
    E, _ = mp.eigsy(M)
    lam = sorted([float(e) for e in E], reverse=True)
    lam = [x for x in lam if x > 1e-320]
    s = [mp.sqrt(mp.mpf(x)) for x in lam]
    return [float(s[k+1]/s[k]) for k in klist if k+1 < len(s)]

klist = list(range(2, 45))
print()
print("="*92)
print("1) razao MAXIMA medida (o pico antes do colapso) vs a lei min(...)")
print("="*92)
print(f"  {'r_min':>7}{'pico medido':>14}{'k do pico':>11}{'1/(4r)':>12}"
      f"{'(sqrt2-1)^2':>13}{'lei min':>11}{'erro %':>9}"    )
ok = 0; tot = 0
for r in ('1.0','1.1','1.3','1.4571','1.6','2.0','2.5','3.2','5.0','8.0','10.0','20.0'):
    rr = ratios(r, 40, klist)
    if not rr: continue
    mx = max(rr); kx = klist[rr.index(mx)]
    cap = 1/(4*float(r)); c2f = float(C2)
    lei = min(cap, c2f)
    err = abs(mx-lei)/lei*100
    tot += 1; ok += (err < 2)
    print(f"  {r:>7}{mx:>14.6f}{kx:>11}{cap:>12.6f}{c2f:>13.6f}"
          f"{lei:>11.6f}{err:>9.2f}")
print()
print(f"  {ok}/{tot} dentro de 2% da lei min(1/(4r), (sqrt2-1)^2).")

print()
print("="*92)
print("2) consistencia: em r=1 o pico NAO e' o assimotico (Widom e' lento)")
print("="*92)
print("  r=1 e' Hilbert classica: o assintotico e' (sqrt2-1)^2, atingido")
print("  em k~19 e depois destruido por imprecisao numerica. O 'pico' em")
print("  k=4 e' transiente pre-assintotico, nao o limite.")
print("  Isso explica porque a lei min() so' comeca a valer em r>~1.5:")
print("  abaixo do crossover, quem manda e' Widom e a convergencia e' lenta.")

print()
print("="*92)
print("3) o numero de ordens: forma fechada em cada regime")
print("="*92)
print("  razao_inf = rho. Ordens acima de tol: n_max = 1 + ln(1/tol)/ln(1/rho)")
print()
for r in ('3.2','5.0','10.0'):
    rho = 1/(4*float(r))
    print(f"  r_min={r}: rho=1/(4r)={rho:.6f}, ln(1/rho)={np.log(1/rho) if False else __import__('math').log(1/rho):.5f}")
    for tol in (1e-6, 1e-8, 1e-12):
        import math
        n = 1 + math.log(1/tol)/math.log(1/rho)
        print(f"     tol={tol:<8} n_max = {n:.2f}")
    print()
print("  Comparar com o posto medido do #20 (projetado, r=3.2): 7.")
print("  Para a Gram CRUA o posto medido em r=3.2 foi 3 (probe_capacidade).")
print("  Os dois numeros sao de OBJETOS DIFERENTES -- registrado no #23.")
