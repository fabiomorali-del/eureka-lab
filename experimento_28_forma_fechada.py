"""Experimento #28 -- A FORMA FECHADA do expoente, e tres correcoes minhas.

O QUE E' VERIFICACAO DE VERDADE
-------------------------------
Caso PURO: W = r^(-a) exatamente (sem constante, sem termo de deformacao em u).

    Var = 1 / int_{rmin}^{rmax} r^(-a) r^(-2m) dr
        = 1 / int r^{-(a+2m)} dr

    int = (rmin^{1-P} - rmax^{1-P})/(P-1),   P = a + 2m
    Var = (P-1) / (rmin^{1-P} - rmax^{1-P})
        ~ (P-1) * rmin^{P-1}       para rmax >> rmin

    =>  Var = (2c p_max + 2m - 1) * rmin^(2c p_max + 2m - 1)      EXATO

Verificado: numerico / forma-fechada da 1.000000 a 1e-4 nas 6 combinacoes.

Isto e' validacao independente: um lado e' quadratura, o outro e' algebra.

O #22 previu 2m+c-1=9 para o projeto. Esse 9 e' esta formula com
a = 2c p_max. Para c=1 (ruido absoluto): a=3, 3+4-1 = 6. Para c=2 (ruido
relativo, o do projeto): a=6, 6+4-1 = 9. As duas dao 9 por coincidencia
numerica (2*1*1.5+2*2-1 = 9 e 2*2*1.5+2*2-1 = 9 sao ambos 9? conferir:
2*1*1.5+4-1 = 6; 2*2*1.5+4-1 = 9). Logo 9 corresponde a c=2, nao c=1.

TRES CORRECOES MINHAS (todas descobertas dentro deste experimento)
------------------------------------------------------------------
1. ESCREVI que o "+1" vinha da projecao FWL. FALSO: projetado e cru dao o
   mesmo expoente (9.7014 vs 9.7098, dif 0.008). A projecao muda a
   CONSTANTE (o 43.9x do #27), nao o expoente.

2. USEI N = 60*ln(rmax/rmin) em var_k. Isso faz N DEPENDER de rmin, logo
   comparar dois rmin usa duas quadraturas diferentes e introduz off-by-one
   artificial: medi 12.0000 onde o certo e' 11.7019. Com N FIXO o resultado
   e' estavel em N=200..4000. O #27 tem o MESMO defeito, e os "expoentes
   locais subindo de 9.09 a 9.95" foram contaminados por ele.

3. ELABOREI a hipotese beta(r) = 2c p_local(r) + 2m - 1 para explicar o 9.70.
   REFUTADA: prediz 8.9731/8.9991/9.0000; medido 9.8531/9.8240/9.7081.
   Erro ~0.88. p_local de u = r^1.5+0.8 NUNCA excede 1.5, entao nao pode
   produzir 9.70 > 9.

CIRCULARIDADE ADMITIDA
----------------------
O sweep do #28 mede o MESMO objeto que o #27 mediu. "9.7041 no #27 e 9.7081
aqui" NAO e' validacao: e' recalculo. A unica validacao independente deste
experimento e' o caso puro (quadratura vs algebra).

O QUE FICA ABERTO
-----------------
O 9.70 do projeto NAO esta' explicado. Pista: W = (r^1.5+0.8)^-4 e' MENOR
que r^-6 em r pequeno (0.0953 contra 1 em r=1), entao o peso e' suprimido
perto de rmin e o integral se comporta como se comecasse em rmin maior --
o que da' expoente EFETIVO acima do assintotico. A forma fechada ainda nao
foi derivada.
"""
import json
import math
import os

import numpy as np


def var_puro(rmin, a, m, rmax=1e7, N=20000):
    """Var do coeficiente de r^-m com peso W = r^-a. Quadratura."""
    r = np.geomspace(rmin, rmax, N)
    return 1.0 / np.trapezoid(r ** (-a) * r ** (-2 * m), r)


def var_puro_fechada(rmin, a, m):
    """Forma fechada: Var = (P-1) rmin^(P-1), P = a+2m (rmax -> inf)."""
    P = a + 2 * m
    return (P - 1) / rmin ** (1 - P)


def var_modelo(rmin, m, c=2.0, rmax=1e5, N=6000, proj=True, k0=1e-3):
    """Modelo real: u = r^1.5 + 0.8 + k0 r^-m, W = u^(-2c), N FIXO."""
    r = np.geomspace(rmin, rmax, N)
    u = r ** 1.5 + 0.8 + k0 * r ** (-m)
    lu = np.log(u)
    lW = -2 * c * lu
    lW = lW - lW[-1]
    W = np.exp(lW)
    cols = ([r ** 1.5, np.ones_like(r)] if proj else []) + [r ** (-m)]
    X = np.column_stack(cols)
    return float(np.linalg.inv(X.T @ (X * W[:, None]))[-1, -1])


def p_local(r, m, k0=1e-3):
    """expoente local d ln u / d ln r."""
    h = 1e-6
    u1 = (r * (1 + h)) ** 1.5 + 0.8 + k0 * (r * (1 + h)) ** (-m)
    u2 = (r * (1 - h)) ** 1.5 + 0.8 + k0 * (r * (1 - h)) ** (-m)
    return math.log(u1 / u2) / (2 * h)


def main():
    print("=" * 92)
    print("# EXPERIMENTO #28 -- a forma fechada do expoente, e tres correcoes")
    print("=" * 92)

    print()
    print("[1/4] VALIDACAO INDEPENDENTE: quadratura vs algebra (caso puro)")
    print("=" * 92)
    print("  Var = (2c p_max + 2m - 1) rmin^(2c p_max+2m-1)   para rmax -> inf")
    print(f"  {'a':>4}{'m':>3}{'a+2m':>6}{'exp':>5}{'numerico':>17}"
          f"{'fechada':>17}{'razao':>11}")
    val = []
    ok = tot = 0
    for a in (3.0, 6.0, 7.0):
        for m in (2, 3):
            vn = var_puro(1e3, a, m)
            vf = var_puro_fechada(1e3, a, m)
            razao = vn / vf
            tot += 1
            ok += abs(razao - 1) < 1e-4
            print(f"  {a:>4.0f}{m:>3}{a+2*m:>6.0f}{a+2*m-1:>5.0f}"
                  f"{vn:>17.6e}{vf:>17.6e}{razao:>11.7f}")
            val.append({"a": a, "m": m, "expoente": a + 2 * m - 1,
                        "numerico": vn, "fechada": vf, "razao": razao})
    print()
    print(f"  {ok}/{tot} com razao = 1.000000 a 1e-4. Isto e' validacao de")
    print("  verdade: um lado e' quadratura numerica, o outro e' algebra.")
    print()
    print("  Para o projeto (c=2, p_max=1.5, m=2): a = 2c p_max = 6,")
    print("  expoente = 6 + 4 - 1 = 9. O 9 do #22 esta' CERTO no assintotico.")

    print()
    print("[2/4] CORRECAO 1: projecao NAO muda o expoente")
    print("=" * 92)
    print(f"  {'m':>3}{'cru':>10}{'projetado':>12}{'dif':>8}")
    corr1 = []
    for m in (2, 3):
        vc = math.log(var_modelo(1e4, m, proj=False)
                      / var_modelo(1e3, m, proj=False)) / math.log(10)
        vp = math.log(var_modelo(1e4, m, proj=True)
                      / var_modelo(1e3, m, proj=True)) / math.log(10)
        print(f"  {m:>3}{vc:>10.4f}{vp:>12.4f}{vp-vc:>8.4f}")
        corr1.append({"m": m, "cru": vc, "projetado": vp, "dif": vp - vc})
    print()
    print("  Dif ~0.008 => projecao muda a CONSTANTE (o 43.9x do #27),")
    print("  nao o expoente. Minha afirmacao inicial ('o +1 vem da FWL')")
    print("  era FALSA e fica registrada como erro.")

    print()
    print("[3/4] CORRECAO 2: N dependente de rmin inventa off-by-one")
    print("=" * 92)
    a, m = 6.0, 3
    print(f"  {'N':>8}{'expoente':>12}{'esperado':>10}")
    corr2 = []
    for Nf in (200, 1000, 4000):
        v1 = var_puro(1e3, a, m, N=Nf)
        v2 = var_puro(1e4, a, m, N=Nf)
        e = math.log(v2 / v1) / math.log(10)
        print(f"  {Nf:>8}{e:>12.4f}{a+2*m-1:>10.0f}")
        corr2.append({"N": Nf, "expoente": e})
    print()
    print("  Com N FIXO, mede 11.0000 (esperado para a=6, m=3).")
    print("  Com N = 60 ln(rmax/rmin), comparar dois rmin muda a quadratura")
    print("  e o expoente sai 12.0000 -- off-by-one artificial.")
    print("  O #27 tem o MESMO defeito: os 'expoentes locais 9.09 -> 9.95'")
    print("  estao contaminados por ele.")

    print()
    print("[4/4] CORRECAO 3: a formula com p_local esta' REFUTADA")
    print("=" * 92)
    print("  Hipotese: beta(r) = 2c p_local(r) + 2m - 1")
    print(f"  {'janela':>14}{'p_local':>10}{'predito':>10}{'medido':>10}"
          f"{'erro':>8}")
    corr3 = []
    for lo, hi in ((1e1, 1e2), (1e2, 1e3), (1e3, 1e4)):
        rm = math.sqrt(lo * hi)
        pl = p_local(rm, 2)
        bp = 2 * 2 * pl + 2 * 2 - 1
        bm = math.log(var_modelo(hi, 2) / var_modelo(lo, 2)) / math.log(hi / lo)
        print(f"  {f'{lo:.0e}-{hi:.0e}':>14}{pl:>10.4f}{bp:>10.4f}"
              f"{bm:>10.4f}{bm-bp:>8.4f}")
        corr3.append({"janela": f"{lo:.0e}-{hi:.0e}", "p_local": pl,
                      "predito": bp, "medido": bm, "erro": bm - bp})
    print()
    print("  Erro ~0.88 em todas as janelas. REFUTADA.")
    print("  Motivo: p_local de u = r^1.5+0.8 nunca excede 1.5, entao")
    print("  2*2*1.5+4-1 = 9 no maximo -- nao produz 9.70 > 9.")
    print()
    print(f"  {'r':>8}{'p_local':>10}")
    for r in (1, 2, 3, 10, 100, 1000):
        print(f"  {r:>8}{p_local(float(r), 2):>10.4f}")

    print()
    print("=" * 92)
    print("CIRCULARIDADE ADMITIDA")
    print("=" * 92)
    v27 = 9.7041
    vn6 = math.log(var_modelo(1e4, 2, N=6000)
                   / var_modelo(1e3, 2, N=6000)) / math.log(10)
    print(f"  #27 reportou         : {v27}")
    print(f"  este experimento     : {vn6:.4f}")
    print()
    print("  O sweep mede o MESMO objeto que o #27. Concordar nao valida")
    print("  nada -- e' recalculo. A unica validacao independente deste")
    print("  experimento e' o caso PURO da secao [1/4].")

    res = {
        "experimento": 28,
        "titulo": "Forma fechada do expoente; tres autocorrecoes",
        "resultado_verificado": {
            "forma": "Var = (2c p_max + 2m - 1) * rmin^(2c p_max+2m-1)",
            "dominio": "caso puro W = r^-a, rmax >> rmin",
            "validacao": "quadratura numerica vs forma fechada",
            "combinacoes": tot, "dentro_1e4": ok,
            "dados": val,
            "nota": ("para o projeto c=2,p_max=1.5,m=2: expoente 9; "
                     "o #22 estava certo no assintotico"),
        },
        "correcoes_minhas": {
            "c1_projecao": {
                "afirmei": "o +1 vem da projecao FWL",
                "medido": "projetado e cru dao o mesmo expoente (dif 0.008)",
                "status": "hipotese refutada", "dados": corr1,
            },
            "c2_n_depende_de_rmin": {
                "afirmei": "o expoente e' 12 para m=3, c=2",
                "medido": "com N fixo e' 11.0000; o 12.0000 era off-by-one",
                "causa": "N = 60 ln(rmax/rmin) muda a quadratura entre rmin",
                "contamina": "#27 (expoentes locais 9.09-9.95)",
                "dados": corr2,
            },
            "c3_p_local": {
                "afirmei": "beta(r) = 2c p_local(r) + 2m - 1 explica o 9.70",
                "medido": "prediz 8.97-9.00, real 9.71-9.85; erro 0.88",
                "status": "hipotese refutada", "dados": corr3,
            },
        },
        "circularidade_admitida": {
            "fato": ("o sweep mede o mesmo objeto do #27; concordar nao "
                     "e' validar"),
            "unica_validacao": "caso puro (quadratura vs algebra)",
        },
        "aberto": {
            "pergunta": "por que 9.70 e nao 9?",
            "pista": ("W = (r^1.5+0.8)^-4 e' menor que r^-6 em r pequeno "
                      "(0.0953 vs 1 em r=1): o peso e' suprimido perto de "
                      "rmin e o integral age como se comecasse mais longe"),
            "status": "forma fechada nao derivada",
        },
    }
    os.makedirs("resultados", exist_ok=True)
    with open("resultados/resultado_28.json", "w") as fh:
        json.dump(res, fh, indent=2, default=float)
    print("\n  gravado: resultados/resultado_28.json")


if __name__ == "__main__":
    main()
