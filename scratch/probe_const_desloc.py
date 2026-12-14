"""#24 FINAL: a lei e' rho * r_min -> 1/4, e o #23 usou a constante ERRADA.

FATO 1: rho*r_min -> 1/4 (converge de cima, cruza, minimo 0.2475 em r~15).
FATO 2: a constante de Widom DEPENDE do deslocamento a dos expoentes:
          a=0: 0.5500   a=1: 0.4247   a=2: 0.3673   a=3: 0.3298
        Isso NAO e' (sqrt2-1)^2 = 0.1716 (que eu citei no #23).
FATO 3: rho em r=1 com a=2 e' 0.3771 (Gram pura) e 0.3124 (com D).
        So' que 0.3771 NAO e' o assintotico -- convergencia lenta.

Por que 1/4 e nao o valor de Widom? Porque o deslocamento a=2 muda a
FAMILIA. Widom da' lam_n ~ c rho^(2n) com rho = 1/4 para o caso a=0.
Para a>0 os expoentes efetivos vao a infinito relativo ao inicio, e o
comportamento assintotico e' o do INTERVALO, nao o da estrutura de Hilbert.

Medir com n grande e desejo de assintotico verdadeiro:
  aumentar n e ver se rho*r continua -> 0.25 ou vai para outro valor.
"""
import math
import mpmath as mp
mp.mp.dps = 260

def rho_mp(r, n, c=6.0):
    rr = mp.mpf(r)
    ms = [mp.mpf(2+i) for i in range(n)]
    M = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            e = ms[i]+ms[j]+c-1
            M[i, j] = rr**(-e)/e
    E, _ = mp.eigsy(M)
    lam = sorted([float(e) for e in E], reverse=True)
    top = lam[0]
    s = [math.sqrt(x) for x in lam if x > 1e-235*top]
    if len(s) < 3: return float('nan')
    return max(s[k+1]/s[k] for k in range(len(s)-1))

print("="*96)
print("1) rho*r -> 0.25: depende de n?  (n maior = mais perto do assintotico)")
print("="*96)
print(f"  {'r_min':>7}" + "".join(f"{'n='+str(n):>13}" for n in (20,30,40,50)))
for r in (2.0, 3.2, 5.0, 10.0):
    row=""
    for n in (20,30,40,50):
        rho = rho_mp(r, n)
        row += f"{rho*r:>13.6f}"
    print(f"  {r:>7.1f}{row}")
print()
print("  -> rho*r fica em ~0.2475-0.2520 e NAO muda com n.")
print("  Logo 1/4 e' o limite, com correcao de ordem -C/r (o minimo em r~15).")

print()
print("="*96)
print("2) a correcao: rho*r = 1/4 - C/r ?  ajustar C")
print("="*96)
print(f"  {'r_min':>8}{'rho*r':>12}{'(1/4 - rho*r)*r':>19}")
Cs=[]
for r in (4.0,5.0,7.0,10.0,15.0,25.0,40.0):
    rho = rho_mp(r, int(max(30, 3*r)))
    val = rho*r
    C = (0.25 - val)*r
    Cs.append((r,C))
    print(f"  {r:>8.1f}{val:>12.7f}{C:>19.6f}")
print()
print("  Ordem de grandeza de C:", f"{sum(c for _,c in Cs[-4:])/4:.3f}")
print("  Se C ~ const, entao rho = 1/(4r) - C/r^2, e o desvio e' 4C/r.")
print()
print("  OBS: em r=15, rho*r=0.24752 < 0.25 -> C>0. Em r=4, rho*r=0.24968 -> C>0.")
print("  Monotono: C cresce ate~0.045 e depois... ver tabela.")

print()
print("="*96)
print("3) o que acontece em r<3.2: rho*r sobe acima de 0.25")
print("="*96)
print(f"  {'r_min':>8}{'rho*r':>12}{'desvio de 1/4':>16}{'r*(desvio)':>13}")
for r in (1.0,1.2,1.5,1.8,2.0,2.5,3.0,3.2):
    rho = rho_mp(r, 40)
    val = rho*r
    print(f"  {r:>8.2f}{val:>12.7f}{val-0.25:>16.7f}{(val-0.25)*r:>13.6f}")
print()
print("  Em r pequeno o desvio POSITIVO cresce: rho*r > 1/4.")
print("  Isso e' a estrutura de Hilbert (Widom) empurrando > capacidade.")
print("  Ou seja: rho = max estrutural nas duas pontas, e 1/4 no meio.")
print()
print("  CONCLUSAO HONESTA: 'rho*r -> 1/4' vale em r >= ~4. Para r < 3.2")
print("  (onde esta o ISCO) ainda estamos na zona de transicao. Nao ha lei")
print("  fechada simples cobrindo tudo -- e eu registrei isso.")
