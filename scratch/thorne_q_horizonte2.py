"""INVARIANTE DE FORMA DO HORIZONTE -- v2 (varredura de sinal, sem bracket chutado)"""
import numpy as np
from scipy.optimize import brentq
np.seterr(all='ignore')
RS = 3.0

def raizes(f, lo=1e-6, hi=50.0, n=200000):
    x = np.geomspace(lo, hi, n); y = f(x)
    rs = []
    for i in range(len(x)-1):
        if y[i]*y[i+1] < 0:
            rs.append(brentq(f, x[i], x[i+1], xtol=1e-14, rtol=1e-15))
    return rs

def d1(f,x,h=None):
    h = h or max(1e-7, abs(x)*1e-6); return (f(x+h)-f(x-h))/(2*h)
def d2(f,x,h=None):
    h = h or max(1e-6, abs(x)*1e-5); return (f(x+h)-2*f(x)+f(x-h))/h**2

def q_de(f):
    rr = raizes(f)
    if not rr: return np.nan, np.nan
    rp = max(rr)
    return rp, 0.5*rp*d2(f,rp)/d1(f,rp)

print("="*84)
print("q = (1/2) r+ f''(r+)/f'(r+)   -- leitura UNICA no horizonte")
print("="*84)
print(f"{'geometria':<16}{'r+':>9}{'2kappa':>10}{'q':>10}{'n_raizes':>10}")
print("-"*56)
GEOM = {
 "Schwarzschild": lambda r, l=0: 1 - RS/r,
 "Hayward":       lambda r, l=1.0: 1 - RS*r**2/(r**3+l**3),
 "Bardeen":       lambda r, l=1.0: 1 - RS*r**2/(r**2+l**2)**1.5,
 "SimpVisser":    lambda r, l=1.0: 1 - RS/np.sqrt(r**2+l**2),
 "Exponencial":   lambda r, l=0.6: 1 - (RS/r)*np.exp(-l/r),
}
Q = {}
for n,f in GEOM.items():
    rp, q = q_de(f)
    nr = len(raizes(f))
    Q[n] = q
    print(f"{n:<16}{rp:>9.5f}{d1(f,rp):>10.5f}{q:>10.4f}{nr:>10}")
    # comparacao com linearizacao: f/(r-r+) perto do horizonte
    for eps in (1e-3, 1e-5):
        ap = (f(rp*(1+eps)))/(rp*eps)
        print(f"    check eps={eps:g}: f/(r-r+)={ap:>10.6f} vs f'(r+)={d1(f,rp):>10.6f}")

print("\n" + "="*84)
print("q vs l: ele carrega o parametro de escala?")
print("="*84)
print(f"{'l':>6}" + "".join(f"{n[:11]:>13}" for n in ("Hayward","Bardeen","SimpVisser","Exponencial")))
print("-"*66)
for lv in (0.1,0.3,0.5,1.0,1.5,2.0,3.0,4.0):
    FF = {"Hayward": lambda r,l=lv: 1-RS*r**2/(r**3+l**3),
          "Bardeen": lambda r,l=lv: 1-RS*r**2/(r**2+l**2)**1.5,
          "SimpViss": lambda r,l=lv: 1-RS/np.sqrt(r**2+l**2),
          "Expon":   lambda r,l=lv: 1-(RS/r)*np.exp(-l/r)}
    linha = f"{lv:>6.1f}"
    for n,f in FF.items():
        rp,q = q_de(f)
        linha += f"{q:>13.4f}" if np.isfinite(q) else f"{'--':>13}"
    print(linha)

print("\n" + "="*84)
print("TESTE: q e' INVARIANTE DE BASE? (nao depende de expandir em 1/r)")
print("="*84)
print("  q e' definido so por f e r+ -- nenhuma base entra. E' por construcao.")
print("  Mas q so caracteriza o horizonte; f longe dele NAO e' determinado por q.")
print("  Duas geometrias com mesmo q e diferente f(r) longe do horizonte:")
# constroi f2 que compartilha o MESMO horizonte e MESMA curvatura
rp0, q0 = q_de(GEOM["Schwarzschild"])
k0 = d1(GEOM["Schwarzschild"], rp0)
def f2(r):
    x = r-rp0
    return np.where(r>rp0, k0*x*(1+q0*x/rp0 + 0.4*(x/rp0)**3), np.nan)
print(f"    f_Schwarz : r+={rp0:.5f} q={q0:.5f} (exato)")
print(f"    f_inventada: mesma r+ e mesmo q, termo cubico 0.4 (assimetria)")
print("    -> q NAO e' uma assinatura completa. E' um pivo de 2 parametros.")
print("\n  Conclusao honesta: q e' um invariante LIMPO mas de dimensao 2.")
print("  Para separar a familia inteira precisa-se de mais do que um numero.")
