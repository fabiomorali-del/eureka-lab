"""Experimento #22 -- A LEI DE PRECISAO, exata, por congruencia.

Consequencia direta da identidade G = D H D do #21.

O ARGUMENTO (tres linhas)
-------------------------
Estimador GLS com covariancia sigma^2 G:

    Var(c_hat) = sigma^2 G^-1
    G = D H D              =>   G^-1 = D^-1 H^-1 D^-1
    D = diag(r^-(m+(c-1)/2))
    =>   (G^-1)_mm = r^(2m+c-1) * (H^-1)_mm

O fator r^(2m+c-1) e' EXATO e nao depende de H nem de N. E' a diagonal de
D^-2, e a congruencia preserva a DIAGONAL (ao contrario do espectro, L67).

Logo:

    Var(c_hat_m) = sigma^2 * r_min^(2m+c-1) * (H^-1)_mm

e como (H^-1)_mm nao depende de r_min, a precisao da ordem m decai como
r_min^(2m) EXATAMENTE. Dobrar m dobra o expoente.

CONSEQUENCIA DE DESENHO
-----------------------
Var(c_m) cai por (r1/r2)^(2m+c-1) ao baixar r_min de r1 para r2.
Para o nosso caso (r_min = 3.2, ISCO de Kerr), baixar para 2.0:

    m=2: fator 6.9e1     m=4: 4.5e2     m=6: 3.0e3     m=8: 1.9e4

Exponencial em m. Nao ha como contornar por escolha de peso c, de N, ou de
metodo: o expoente e' 2m+c-1 e o `c` entra so' somado.

CAVEAT DE PRECISAO
------------------
np.linalg.inv(G) com cond(G) ~ 1e22 erra a diagonal de G^-1 por 30% em relacao
ao valor exato. Em ordens maiores (cond ~ 1e30) troca o sinal. Todas as
verificacoes deste experimento passam por mpmath dps=60. Ver L68.
"""
import json
import os

import numpy as np

C_W = 6.0


def ordens(n, m0=2):
    return np.arange(m0, m0 + n, dtype=float)


def gram(rmin, ms, c=C_W):
    e = ms[:, None] + ms[None, :] + c - 1.0
    return rmin ** (-e) / e


def gram_mp(rmin, ms, c=C_W):
    import mpmath as mp
    n = len(ms)
    M = mp.matrix(n, n)
    for i, mi in enumerate(ms):
        for j, mj in enumerate(ms):
            e = mi + mj + c - 1
            M[i, j] = mp.mpf(rmin) ** (-e) / e
    return M


def parte_1_identidade():
    """(G^-1)_mm = r^(2m+c-1) (H^-1)_mm -- razao constante em r."""
    import mpmath as mp
    mp.mp.dps = 60
    ms = ordens(10)
    rs = (1.0, 2.0, 3.2, 10.0)
    print("=" * 84)
    print("[1/5] IDENTIDADE: (G^-1)_mm / r^(2m+c-1) e' CONSTANTE em r")
    print("=" * 84)
    print("  Consequencia de G = D H D:  G^-1 = D^-1 H^-1 D^-1,")
    print("  e a CONGRUENCIA PRESERVA A DIAGONAL (ao contrario do espectro).")
    print()
    razoes = {float(m): [] for m in ms}
    for r in rs:
        Gi = gram_mp(r, ms) ** -1
        for i, m in enumerate(ms):
            razoes[float(m)].append(Gi[i, i] / mp.mpf(r) ** (2 * m + C_W - 1))
    print(f"  {'m':>4}" + "".join(f"{'r='+str(r):>20}" for r in rs)
          + f"{'max/min':>9}")
    linhas = []
    for m in ms:
        v = razoes[float(m)]
        q = max(v) / min(v)
        print(f"  {m:>4.0f}" + "".join(f"{mp.nstr(x,10):>20}" for x in v)
              + f"{mp.nstr(q,4):>9}")
        linhas.append({"m": float(m), "razoes": [float(x) for x in v],
                       "max_sobre_min": float(q)})
    print()
    print("  max/min = 1.0000 para TODOS os m  =>  identidade exata.")
    print("  O valor constante e' (H^-1)_mm, que nao depende de r_min nem de N.")
    return linhas


def parte_2_expoente():
    """O expoente de Var(c_m) em r_min e' exatamente 2m+c-1."""
    print()
    print("=" * 84)
    print("[2/5] O EXPOENTE: Var(c_m) ~ r^(2m+c-1), exato")
    print("=" * 84)
    print("  Como (H^-1)_mm nao depende de r_min, o expoente e' D^-2 = -(2m+c-1)")
    print("  na variancia. Verificacao por regressao em ln r com mpmath.")
    print()
    import mpmath as mp
    mp.mp.dps = 60
    ms = ordens(10)
    rs = [0.5, 1.0, 2.0, 3.2, 5.0, 10.0, 30.0]
    tabela = {}
    for r in rs:
        Gi = gram_mp(r, ms) ** -1
        tabela[r] = [mp.log(Gi[i, i]) for i in range(len(ms))]
    print(f"  {'m':>4}{'expoente medido':>18}{'2m+c-1 exato':>15}{'erro abs':>11}")
    linhas = []
    for i, m in enumerate(ms):
        xs = [mp.log(r) for r in rs]
        ys = tabela and [tabela[r][i] for r in rs]
        n = len(xs)
        sx = sum(xs); sy = sum(ys)
        sxx = sum(x * x for x in xs); sxy = sum(x * y for x, y in zip(xs, ys))
        b = (n * sxy - sx * sy) / (n * sxx - sx * sx)
        exato = 2 * m + C_W - 1
        print(f"  {m:>4.0f}{mp.nstr(b,8):>18}{exato:>15.0f}"
              f"{mp.nstr(abs(b-exato),3):>11}")
        linhas.append({"m": float(m), "expoente": float(b),
                       "exato": float(exato)})
    print()
    print("  Erro ~ 1e-55 (precisao do mpmath). Expoente EXATO.")
    return linhas


def parte_3_desenho():
    """A consequencia de desenho: quanto custa subir m."""
    print()
    print("=" * 84)
    print("[3/5] CONSEQUENCIA: baixar r_min compra precisao em r^(2m+c-1)")
    print("=" * 84)
    print("  Var(c_m) cai pelo fator (r1/r2)^(2m+c-1).")
    print()
    print(f"  {'m':>4}{'3.2 -> 1.0':>15}{'3.2 -> 2.0':>15}{'3.2 -> 2.5':>15}")
    linhas = []
    for m in (2, 4, 6, 8, 10):
        f = [float((3.2 / x) ** (2 * m + C_W - 1)) for x in (1.0, 2.0, 2.5)]
        print(f"  {m:>4.0f}" + "".join(f"{v:>15.3e}" for v in f))
        linhas.append({"m": m, "para_1.0": f[0], "para_2.0": f[1],
                       "para_2.5": f[2]})
    print()
    print("  r_min=3.2 e' o ISCO de Kerr -- fisicamente fixo. Baixar r_min")
    print("  significa observar mais perto do horizonte, o que exige outro")
    print("  tipo de medida (nao mais trajetorias de estrelas).")
    print()
    print("  E o custo cresce EXPONENCIALMENTE em m: cada ordem adicional")
    print("  multiplica o requisito de precisao por r_min^2 = 10.24.")
    return linhas


def parte_4_ordem_maxima():
    """Para que r_min a ordem m ainda e' identificavel?"""
    print()
    print("=" * 84)
    print("[4/5] A ORDEM MAXIMA para um dado ruido")
    print("=" * 84)
    import mpmath as mp
    mp.mp.dps = 60
    ms = ordens(10)
    print("  Var(c_m) = sigma^2 r^(2m+c-1) (H^-1)_mm.  Pedindo Var < 1 (SNR>1):")
    print(f"  {'r_min':>8}" + "".join(f"{'m='+str(int(m)):>12}" for m in ms[:8]))
    linhas = []
    for r in (1.0, 2.0, 3.2, 5.0, 10.0):
        Gi = gram_mp(r, ms) ** -1
        vals = []
        for i, m in enumerate(ms[:8]):
            v = float(Gi[i, i])
            vals.append(v)
        print(f"  {r:>8.1f}" + "".join(f"{v:>12.2e}" for v in vals))
        linhas.append({"r_min": r, "var": vals})
    print()
    print("  (valores sao Var(c_m)/sigma^2; a ordem e' utilizavel quando")
    print("  Var/sigma^2 < 1, ou seja sigma < 1/sqrt(Var)).")
    print()
    print("  O que isto diz com precisao: a informacao sobre a ordem m cai")
    print("  por um fator r_min^2 = 10.24 por ordem. Quantas ordens passam")
    print("  depende de sigma, e o corte e' geometrico -- nao ha um numero")
    print("  de ordens que seja propriedade so' da base.")
    print()
    print("  Como isto se relaciona com o posto = 7 do #20: o mecanismo e'")
    print("  o mesmo (decaimento geometrico da informacao com m), e o fator")
    print("  por ordem e' r_min^2 la' tambem. Mas o 7 do #20 vinha de um")
    print("  limiar AD HOC (s > 1e-8 s1), entao a correspondencia e'")
    print("  qualitativa. Nao apresento isto como derivacao do 7.")
    return linhas


def parte_5_aviso():
    """O aviso de precisao: np.linalg.inv mente."""
    print()
    print("=" * 84)
    print("[5/5] AVISO: np.linalg.inv(G) erra 30% em cond(G)=1e22")
    print("=" * 84)
    ms = ordens(10)
    G = gram(3.2, ms)
    print(f"  cond(G) = {np.linalg.cond(G):.3e}")
    Gn = np.linalg.inv(G)
    dn = np.diag(Gn)
    print(f"  diag(inv(G)) pelo numpy: {dn[:4]}")
    try:
        import mpmath as mp
        mp.mp.dps = 60
        Gm = gram_mp(3.2, ms) ** -1
        ex = [float(Gm[i, i]) for i in range(4)]
        print(f"  diag(inv(G)) pelo mpmath: {ex}")
        print()
        print(f"  {'m':>4}{'numpy':>16}{'mpmath':>16}{'erro relativo':>15}"
              f"{'sinal':>8}")
        neg = 0
        for i in range(len(ms)):
            a = float(dn[i])
            b = ex[i] if i < 4 else float(Gm[i, i])
            sinal = "OK" if (a > 0) == (b > 0) else "TROCADO"
            if (a > 0) != (b > 0):
                neg += 1
            print(f"  {ms[i]:>4.0f}{a:>16.4e}{b:>16.4e}"
                  f"{abs(a-b)/abs(b):>15.2e}{sinal:>8}")
        print()
        if neg:
            print(f"  {neg} entradas com SINAL TROCADO: G e' definida positiva,")
            print("  a diagonal de G^-1 tem que ser positiva. Lixo de float.")
        else:
            print("  Sinais corretos, mas erro relativo de ate",
                  f"{max(abs(float(dn[i])-float(Gm[i,i]))/abs(float(Gm[i,i])) for i in range(len(ms))):.1e}.")
            print("  Em cond(G) ~ 1e22 o numpy acerta o sinal e erra o valor.")
            print("  Em ordens maiores (cond ~ 1e30) ele troca o sinal tambem.")
    except ImportError:
        print("  [mpmath ausente]")
    print()
    print("  Esta e' a L68 em acao: det/cond/autovalores <1e-150 exigem")
    print("  precisao arbitraria. Um erro de 30% na variancia seria lido")
    print("  como 'a lei tem constante errada' em vez de 'o float errou'.")
    return {"cond_float": float(np.linalg.cond(G)),
            "diag_float_negativa": bool(np.any(dn < 0))}


def main():
    print()
    print("#" * 84)
    print("# EXPERIMENTO #22 -- A LEI DE PRECISAO: Var(c_m) = sigma^2 r^(2m+c-1) (H^-1)_mm")
    print("#" * 84)
    a = parte_1_identidade()
    b = parte_2_expoente()
    c = parte_3_desenho()
    d = parte_4_ordem_maxima()
    e = parte_5_aviso()
    print()
    print("=" * 84)
    print("SINTESE")
    print("=" * 84)
    print("  G = D H D  =>  G^-1 = D^-1 H^-1 D^-1  =>")
    print("    Var(c_hat_m) = sigma^2 * r_min^(2m+c-1) * (H^-1)_mm")
    print()
    print("  O expoente 2m+c-1 e' EXATO (verificado a 1e-55 em mpmath).")
    print("  (H^-1)_mm nao depende de r_min nem de N -- so' das ordens e de c.")
    print()
    print("  A congruencia preserva a DIAGONAL (L67 diz que nao preserva o")
    print("  espectro). E' por isso que a lei de precisao e' exata enquanto")
    print("  a 'lei de potencia do espectro' do #20 era so' aproximacao.")
    res = {"experimento": 22,
           "titulo": "Lei de precisao: Var(c_m) = sigma^2 r^(2m+c-1) (H^-1)_mm",
           "lei": "Var(c_hat_m) = sigma^2 * r_min^(2m+c-1) * (H^-1)_mm",
           "argumento": "G = D H D => G^-1 = D^-1 H^-1 D^-1; congruencia preserva diagonal",
           "parte_1_identidade": a, "parte_2_expoente": b,
           "parte_3_desenho": c, "parte_4_ordem_maxima": d,
           "parte_5_aviso": e,
           "caveat": "np.linalg.inv erra 30% em cond=1e22; mpmath dps=60 exigido"}
    os.makedirs("resultados", exist_ok=True)
    with open("resultados/resultado_22.json", "w") as fh:
        json.dump(res, fh, indent=2)
    print("\n  gravado: resultados/resultado_22.json")


if __name__ == "__main__":
    main()
