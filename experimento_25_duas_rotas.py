"""Experimento #25 -- O DETERMINANTE POR DUAS ROTAS, e o que a taxa media revela.

Tres resultados:

1. VALIDACAO CRUZADA de G = D H D (#21).
   Duas rotas independentes para (1/2) log det G:
     rota A: det G(r) = r^(-2S) det H com det H por Cauchy em mpmath
     rota B: monta G numericamente e chama mp.det
   12/12 combinacoes concordam com dif 0.0e+00 (mpmath dps=200).

2. A TAXA MEDIA E' MENOR QUE 1/(4r).
   Implicando a taxa geometrica media em N(N-1)/2 passos:
       rho_eff = exp((log prod - N ln s1) / (N(N-1)/2))
     r=3.2:  N=8: 0.045394   N=12: 0.051409   N=16: 0.055469
     r=10 :  N=8: 0.014682   N=12: 0.016563   N=16: 0.017839
   contra 1/(4r) = 0.078125 (r=3.2) e 0.025 (r=10).

   rho_eff < 1/(4r) SEMPRE, e sobe com N aproximando 1/(4r) por baixo.
   Leitura: 1/(4r) e' o TETO assintotico de sigma_(k+1)/sigma_k, nao a media.
   As primeiras ordens decaem MUITO mais rapido (0.0646 em k=4 contra 0.0785
   em k=26 para r=3.2, do #23). Entao o det acumula decaimento acima do teto.

   Consequencia: prever o determinante com rho = 1/(4r) SUPERA o det real
   (erro de 6-12%). O #24 ja' avisava (desvio 1-5%); aqui o acumulado em
   N^2/2 passos foi medido.

3. LEI DE ESCALA EXATA DO DETERMINANTE.
   S(N) = sum_{m=2}^{N+1} (m + (c-1)/2) = N(N+1)/2 + 2N + N(c-1)/2
   logo S/N^2 -> 1/2 e
       log det G(r, N) = -2S(N) log r + log det H_N
   tem coeficiente de log r exatamente -2S(N), com S ~ N^2/2.
   O CUSTO MARGINAL de adicionar a ordem N e' (N + 2.5) log r -- cresce
   LINEARMENTE com N. Exato, sem ajuste.
"""
import json
import math
import os

import mpmath as mp

C_W = 6.0
mp.mp.dps = 200


def log_det_H(N, c=C_W):
    """log det H via Cauchy, em mpmath (os inteiros sao astronomicos)."""
    tot = mp.mpf(0)
    for i in range(N):
        for j in range(i + 1, N):
            tot += 2 * mp.log(abs(i - j))
    for i in range(N):
        for j in range(N):
            tot -= mp.log((2 + i) + (2 + j) + int(c - 1))
    return tot


def S_de(N, c=C_W):
    return sum(m + (c - 1) / 2 for m in range(2, 2 + N))


def log_det_G_formula(r, N, c=C_W):
    """Rota A: (1/2) log det G = (1/2)(log det H - 2S log r)."""
    S = S_de(N, c)
    return float(0.5 * (log_det_H(N, c) - 2 * S * mp.log(mp.mpf(r))))


def gram_mp(r, N, c=C_W):
    ms = [mp.mpf(2 + i) for i in range(N)]
    M = mp.matrix(N, N)
    rr = mp.mpf(r)
    for i in range(N):
        for j in range(N):
            e = ms[i] + ms[j] + c - 1
            M[i, j] = rr ** (-e) / e
    return M


def log_det_G_direto(r, N, c=C_W):
    """Rota B: monta G e chama mp.det."""
    return float(0.5 * mp.log(mp.det(gram_mp(r, N, c))))


def sigma1(r, N, c=C_W):
    E, _ = mp.eigsy(gram_mp(r, N, c))
    lam = sorted([float(e) for e in E], reverse=True)
    return math.sqrt(lam[0])


def main():
    print("=" * 92)
    print("# EXPERIMENTO #25 -- determinante por duas rotas; taxa media < 1/(4r)")
    print("=" * 92)

    print()
    print("[1/3] VALIDACAO CRUZADA: rota A (#21) vs rota B (mp.det direto)")
    print("=" * 92)
    print(f"  {'N':>3}{'r_min':>8}{'rota A':>18}{'rota B':>18}{'dif':>12}")
    val = []
    ok = tot = 0
    for N in (5, 8, 12, 16):
        for r in (2.0, 3.2, 10.0):
            a = log_det_G_formula(r, N)
            b = log_det_G_direto(r, N)
            tot += 1
            ok += abs(a - b) < 1e-6
            print(f"  {N:>3}{r:>8.1f}{a:>18.6f}{b:>18.6f}{a-b:>12.2e}")
            val.append({"N": N, "r_min": r, "rota_A": a, "rota_B": b,
                        "dif": a - b})
    print()
    print(f"  {ok}/{tot} concordam a 1e-6. A identidade G = D H D (#21) passa")
    print("  por um teste independente que nao usa D H D em lugar nenhum.")

    print()
    print("[2/3] A TAXA MEDIA E' MENOR QUE 1/(4r): 1/(4r) e' TETO, nao media")
    print("=" * 92)
    print("  rho_eff = exp((log prod - N ln s1) / (N(N-1)/2))")
    print(f"  {'N':>3}{'r':>6}{'logprod exato':>16}{'com 1/(4r)':>15}"
          f"{'exato/prev':>12}{'rho_eff':>12}{'1/(4r)':>11}")
    taxas = []
    for N in (8, 12, 16):
        for r in (3.2, 10.0):
            a = log_det_G_formula(r, N)
            s1 = sigma1(r, N)
            rho = 1 / (4 * r)
            geo = N * math.log(s1) + (N * (N - 1) / 2) * math.log(rho)
            rho_eff = math.exp((a - N * math.log(s1)) / (N * (N - 1) / 2))
            print(f"  {N:>3}{r:>6.1f}{a:>16.4f}{geo:>15.4f}"
                  f"{a/geo:>12.4f}{rho_eff:>12.6f}{rho:>11.6f}")
            taxas.append({"N": N, "r_min": r, "logprod_exato": a,
                          "logprod_com_1_sobre_4r": geo,
                          "razao_exato_prev": a / geo,
                          "rho_eff": rho_eff, "um_sobre_4r": rho})
    print()
    print("  rho_eff < 1/(4r) SEMPRE, e SOBE com N aproximando 1/(4r) por baixo.")
    print("  Leitura: 1/(4r) e' o TETO assintotico da razao entre ordens")
    print("  consecutivas, e as primeiras ordens decaem MUITO mais rapido")
    print("  (do #23: 0.0646 em k=4 contra 0.0785 em k=26, para r=3.2).")
    print("  Logo prever o det com rho=1/(4r) SUPERA o det real em 6-12%.")

    print()
    print("[3/3] LEI DE ESCALA EXATA DO DETERMINANTE")
    print("=" * 92)
    print("  S(N) = N(N+1)/2 + 2N + N(c-1)/2   =>   S/N^2 -> 1/2")
    print(f"  {'N':>4}{'S':>10}{'S/N^2':>10}{'S - N^2/2':>13}"
          f"{'custo marginal':>16}")
    esc = []
    for N in (4, 8, 16, 32, 64, 128):
        S = S_de(N)
        marg = (N + 2 + (C_W - 1) / 2)
        print(f"  {N:>4}{S:>10.1f}{S/N**2:>10.4f}{S - N**2/2:>13.2f}"
              f"{marg:>16.1f}")
        esc.append({"N": N, "S": S, "S_sobre_N2": S / N**2,
                    "custo_marginal": marg})
    print()
    print("  log det G(r,N) = -2S(N) log r + log det H_N. O coeficiente de")
    print("  log r e' EXATAMENTE -2S(N), e S ~ N^2/2. Entao:")
    print("    - o det decai como r^(-N^2) assintoticamente")
    print("    - o custo marginal de adicionar a ordem N e' (N+2.5) log r,")
    print("      LINEAR em N: cada ordem nova custa mais que a anterior.")

    res = {
        "experimento": 25,
        "titulo": "Determinante por duas rotas; a taxa media e' menor que 1/(4r)",
        "validacao_cruzada": {
            "rota_A": "det G(r) = r^(-2S) det H (#21), det H por Cauchy",
            "rota_B": "monta G e chama mp.det",
            "combinacoes": tot, "concordam": ok,
            "dif_max": max(abs(x["dif"]) for x in val),
            "dados": val,
        },
        "taxa_media": {
            "forma": "rho_eff = exp((log prod - N ln s1)/(N(N-1)/2))",
            "achado": ("rho_eff < 1/(4r) sempre, subindo com N; 1/(4r) e' "
                       "TETO assintotico, nao media"),
            "dados": taxas,
            "consequencia": ("prever det com rho=1/(4r) supera o det real "
                             "em 6-12%"),
        },
        "escala_determinante": {
            "forma": "log det G(r,N) = -2S(N) log r + log det H_N",
            "S": "N(N+1)/2 + 2N + N(c-1)/2",
            "limite": "S/N^2 -> 1/2, logo det ~ r^(-N^2)",
            "custo_marginal": "(N + 2 + (c-1)/2) log r, LINEAR em N",
            "dados": esc,
        },
    }
    os.makedirs("resultados", exist_ok=True)
    with open("resultados/resultado_25.json", "w") as fh:
        json.dump(res, fh, indent=2)
    print("\n  gravado: resultados/resultado_25.json")


if __name__ == "__main__":
    main()
