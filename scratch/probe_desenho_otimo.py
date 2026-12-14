"""A LEI EXATA e o DESENHO OTIMO.

Hipotese A: grade uniforme em u (x=2m+c geometrico) com span << N:
    PR = span / 4      (constante 4, nao 2pi)
Hipotese B: a familia natural m=2..M (u amontoado) tem span maior mas
    efetividade muito menor: PR = 1.02 + 0.062 span.

Se A vale, o desenho otimo escolhe x geometrico e ganha ~4x por e-fold.

Testes:
 1) constante exata: span grande, N bem maior que span/4
 2) o ganho do desenho geometrico vs aritmetico com MESMO numero de ordens
 3) a previsao para um experimento real com M ordens
"""
import numpy as np

def R_u(u):
    x=np.exp(np.asarray(u,float))
    return 2*np.sqrt(np.outer(x,x))/(x[:,None]+x[None,:])
def PR(ev):
    ev=np.asarray([e for e in ev if e>1e-12],float)
    return float(ev.sum()**2/np.sum(ev**2))

print("="*78)
print("1) A CONSTANTE: PR = span/c. c converge para quanto?")
print("="*78)
print(f"  {'span':>7}{'N':>6}{'PR':>10}{'span/PR':>10}")
for span,N in ((50,600),(100,900),(200,1400),(300,1900),(400,2400)):
    u=np.linspace(0,span,N)
    ev=np.linalg.eigvalsh(R_u(u))[::-1]
    p=PR(ev)
    print(f"  {span:>7}{N:>6}{p:>10.4f}{span/p:>10.4f}")

print()
print("="*78)
print("2) O GANHO: geometrico vs aritmetico com o MESMO numero de ordens")
print("="*78)
print(f"  {'M':>4}{'aritm PR':>10}{'span_ar':>9}{'geom PR':>10}{'span_ge':>9}{'ganho':>8}")
for M in (8,12,20,30,50,100):
    ms_a=list(range(2,2+M))
    ua=np.log(np.array([2*m+6 for m in ms_a],float))
    pa=PR(np.linalg.eigvalsh(R_u(ua))[::-1])
    # geometrico com o MESMO span
    x0,x1=10.0,(2*ms_a[-1]+6)
    ug=np.linspace(np.log(x0),np.log(x1),M)
    pg=PR(np.linalg.eigvalsh(R_u(ug))[::-1])
    print(f"  {M:>4}{pa:>10.4f}{ua[-1]-ua[0]:>9.3f}{pg:>10.4f}"
          f"{ug[-1]-ug[0]:>9.3f}{pg/pa:>8.2f}x")

print()
print("="*78)
print("3) A LEI UNIFICADA: PR = min(N, span/c). Teste nos dois regimes")
print("="*78)
print(f"  {'span':>7}{'N':>5}{'PR med':>9}{'min(N,span/4)':>15}{'dif':>8}")
for span,N in ((4,600),(8,600),(20,600),(40,600),(60,600),(80,600),
               (30,12),(30,20),(30,40),(50,20)):
    u=np.linspace(0,span,N)
    p=PR(np.linalg.eigvalsh(R_u(u))[::-1])
    pred=min(N,span/4.0)
    print(f"  {span:>7}{N:>5}{p:>9.4f}{pred:>15.4f}{p-pred:>8.3f}")
print()
print("  Regime 1 (span/4 < N): PR = span/4  -- limitado pelo SPAN")
print("  Regime 2 (span/4 > N): PR -> N      -- limitado pelo NUMERO de pontos")
print()
print("  A familia natural m=2..M esta no regime 2 com span ~ ln M:")
print("  adicionar ordens quase nao ajuda porque o span cresce logaritmicamente.")
print("  O desenho geometrico usa o span LINEARMENTE -> ganho ~4x por e-fold.")
