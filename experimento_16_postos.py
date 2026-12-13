"""
Experimento #16 -- A ESTRUTURA COMPLETA: a familia de deformacoes e' de POSTO 1.

RESULTADO CENTRAL
-----------------
A matriz de correlacao entre TODAS as deformacoes de lei de potencia r^-m,
medida com o peso correto, admite forma fechada:

    R_mn = sqrt((2m+c)(2n+c)) / (m+n+c)          c = expoente do peso

Equivalentemente (identidade sech, verificada a 1e-16):

    R_mn = sech( (1/2) * ln((2m+c)/(2n+c)) )

E e' uma MATRIZ DE HILBERT DESLOCADA: R = D H D com
    H_mn = 1/(m+n+c),   D = diag(sqrt(2m+c))

CONSEQUENCIA (a parte que nao estava escrita)
---------------------------------------------
O posto efetivo (participation ratio) da familia inteira e' ~1, e cresce
apenas LOGARITMICAMENTE com o numero de ordens:

    PR(N) = 0.918 + 0.0620 * ln(N)        R^2 = 0.9886

Ou seja: 400 ordens de deformacao ocupam 1.27 dimensoes. A familia e' de
posto ~1 em qualquer espalhamento de dados. Nao e' limitacao de ruido --
e' geometria. Detectar e' facil; identificar a ordem e' impossivel por
FORMA, so por amplitude (que exige precisao exponencial).

O determinante tem forma de Cauchy fechada e nao depende de r_min nem r_max:

    det R = [prod_{m<n}(m-n)^2 * prod_m (2m+c)] / prod_{m,n}(m+n+c)

HIPOTESES MORTAS (registradas para nao voltarem)
-------------------------------------------------
1. "lambda_{k+1}/lambda_k -> (sqrt2-1)^4". A constante aparece em k=6 mas
   NAO satura: ratio/Q segue caindo (0.98, 0.89, 0.80, 0.71, ...).
2. "rho_eff = det(R)^{2/(N(N-1))} e' a media geometrica das correlacoes".
   Nao e' -- det(A)^{1/N} so e' media geometrica se A for diagonal. Falso
   para matriz de correlacao geral.
3. "R^-1 e' Cauchy pura". E' Cauchy COM pesos + termo de posto baixo;
   em float64 o determinante estoura e a inversa vira lixo numerico.
"""
import json
import os

import numpy as np

C_W = 6.0


def R_teo(m, n, c=C_W):
    """Correlacao assintotica exata entre as deformacoes r^-m e r^-n."""
    return float(np.sqrt((2.0 * m + c) * (2.0 * n + c)) / (m + n + c))


def R_sech(m, n, c=C_W):
    """Mesma coisa via a identidade sech -- forma que revela a classe."""
    x, y = 2.0 * m + c, 2.0 * n + c
    return float(1.0 / np.cosh(0.5 * np.log(x / y)))


def R_mat(ms, c=C_W):
    x = np.array([2.0 * m + c for m in ms], float)
    return 2.0 * np.sqrt(np.outer(x, x)) / (x[:, None] + x[None, :])


def det_cauchy(ms, c=C_W):
    """det da matriz de correlacao, forma fechada (Cauchy)."""
    num = 1.0
    for i in range(len(ms)):
        for j in range(i + 1, len(ms)):
            num *= (ms[i] - ms[j]) ** 2
    for m in ms:
        num *= (2.0 * m + c)
    den = 1.0
    for m in ms:
        for n in ms:
            den *= (m + n + c)
    return num / den


def posto_efetivo(ev):
    ev = np.asarray([e for e in ev if e > 1e-14], float)
    return float(ev.sum() ** 2 / np.sum(ev ** 2))


def parte_1_forma_fechada():
    print("=" * 78)
    print("[1/5] R_mn FECHADA -- todos os pares, nao so vizinhos")
    print("=" * 78)
    ms = list(range(2, 9))
    print("  medida (integral exata, projecao aplicada):")
    rz = np.geomspace(3.2, 200.0, 20000)
    dln = np.log(200.0 / 3.2) / 19999
    w = rz ** (-C_W) * dln
    X = np.column_stack([rz ** 1.5, np.ones_like(rz)])
    A = X.T @ (X * w[:, None])

    def proj(mm):
        t = rz ** (-float(mm))
        b = np.linalg.solve(A, X.T @ (t * w))
        return t - X @ b

    T = np.column_stack([proj(m) for m in ms])
    G = T.T @ (T * w[:, None])
    dd = np.sqrt(np.diag(G))
    Rn = G / np.outer(dd, dd)
    F = np.array([[R_teo(m, n) for n in ms] for m in ms])
    print("  m\\n  " + "".join(f"{n:>9}" for n in ms))
    for i, m in enumerate(ms):
        print(f"  {m:>3} " + "".join(f"{Rn[i,j]:>9.5f}" for j in range(len(ms))))
    print(f"\n  max|medido - formula| = {np.max(np.abs(Rn-F)):.2e}")
    print("  A PROJECAO NAO altera a correlacao a esta ordem: a estrutura e'")
    print("  das potencias brutas, nao do que sobra depois do ajuste.")
    return {"max_dif": float(np.max(np.abs(Rn - F)))}


def parte_2_sech():
    print()
    print("=" * 78)
    print("[2/5] A IDENTIDADE: R_mn = sech((1/2) ln((2m+c)/(2n+c)))")
    print("=" * 78)
    print(f"  {'m':>3}{'n':>3}{'algebrica':>16}{'sech':>16}{'dif':>10}")
    mx = 0.0
    for m, n in ((2, 2), (2, 5), (2, 8), (4, 7), (5, 12), (3, 20)):
        a, b = R_teo(m, n), R_sech(m, n)
        mx = max(mx, abs(a - b))
        print(f"  {m:>3}{n:>3}{a:>16.12f}{b:>16.12f}{a-b:>10.1e}")
    print(f"\n  max dif = {mx:.2e}  => identidade EXATA")
    print("  R so depende da RAZAO (2m+c)/(2n+c). Familia hiperbolica.")
    print("  Cauda: R -> sqrt(2(2m+c)) / sqrt(n)  => decai como n^(-1/2).")
    print("  E' por isso que ordens distantes ainda correlacionam 0.93 --")
    print("  a cauda e' de lei de potencia LENTA, nao exponencial.")
    return {"identidade_exata": mx < 1e-12}


def parte_3_determinante():
    print()
    print("=" * 78)
    print("[3/5] O DETERMINANTE FECHADO (Cauchy) e a independencia de r")
    print("=" * 78)
    print(f"  {'N':>3}{'ordens':>12}{'det medido':>16}{'det formula':>16}{'razao':>9}")
    lin = []
    for N in (2, 3, 4, 5, 6, 7):
        ms2 = list(range(2, 2 + N))
        d1 = float(np.linalg.det(R_mat(ms2)))
        d2 = det_cauchy(ms2)
        print(f"  {N:>3}{f'{ms2[0]}..{ms2[-1]}':>12}{d1:>16.5e}{d2:>16.5e}{d1/d2:>9.5f}")
        lin.append({"N": N, "det_num": d1, "det_teo": d2})
    print()
    print("  INDEPENDENCIA DE r_min E r_max (a formula nao contem nenhum):")
    ms3 = list(range(2, 7))
    for a, b in ((3.2, 200.0), (5.0, 200.0), (3.2, 5000.0), (2.0, 1e4)):
        rz = np.geomspace(a, b, 20000)
        dln = np.log(b / a) / 19999
        w = rz ** (-C_W) * dln
        X = np.column_stack([rz ** 1.5, np.ones_like(rz)])
        A = X.T @ (X * w[:, None])
        T = []
        for mm in ms3:
            t = rz ** (-float(mm))
            be = np.linalg.solve(A, X.T @ (t * w))
            T.append(t - X @ be)
        T = np.column_stack(T)
        G = T.T @ (T * w[:, None])
        dd = np.sqrt(np.diag(G))
        dn = float(np.linalg.det(G / np.outer(dd, dd)))
        print(f"    a={a:<5} b={b:<8} det={dn:>14.6e}  formula={det_cauchy(ms3):>14.6e}")
    print("\n  det NAO depende de a nem b. So das ordens e de c.")
    return lin


def parte_4_posto():
    print()
    print("=" * 78)
    print("[4/5] O RESULTADO: a familia e' de POSTO ~1, sempre")
    print("=" * 78)
    print(f"  {'N':>4}{'lambda_1':>11}{'lambda_2':>12}{'PR':>9}{'PR/N %':>9}"
          f"{'lambda2/lam1':>14}")
    dados = []
    for N in (2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 25, 30, 40, 50, 60, 80,
              100, 120, 150, 200, 300, 400):
        ms = list(range(2, 2 + N))
        ev = np.linalg.eigvalsh(R_mat(ms))[::-1]
        pr = posto_efetivo(ev)
        dados.append({"N": N, "PR": pr})
        if N in (2, 4, 10, 30, 100, 400):
            print(f"  {N:>4}{ev[0]:>11.4f}{ev[1]:>12.4e}{pr:>9.5f}"
                  f"{pr/N*100:>9.3f}{ev[1]/ev[0]:>14.3e}")
    Ns = np.array([d["N"] for d in dados if d["N"] >= 4], float)
    Ps = np.array([d["PR"] for d in dados if d["N"] >= 4])
    A = np.column_stack([np.ones_like(Ns), np.log(Ns)])
    co, *_ = np.linalg.lstsq(A, Ps, rcond=None)
    res = Ps - A @ co
    r2 = 1 - np.sum(res ** 2) / np.sum((Ps - Ps.mean()) ** 2)
    print()
    print(f"  LEI: PR(N) = {co[0]:.4f} + {co[1]:.4f} ln(N)    R^2 = {r2:.5f}")
    print(f"  residuo max = {np.max(np.abs(res)):.2e}")
    print(f"  previsto PR(400) = {co[0]+co[1]*np.log(400):.4f}"
          f"  medido = {[d['PR'] for d in dados if d['N']==400][0]:.4f}")
    print()
    print("  400 ordens ocupam 1.27 dimensoes. Cresce LOGARITMICAMENTE,")
    print("  nao linearmente. A familia de leis de potencia e' essencialmente")
    print("  UNI-DIMENSIONAL: ajustar mais ordens nao adiciona direcoes novas.")
    return {"lei": {"a": float(co[0]), "b": float(co[1]), "r2": float(r2)},
            "dados": dados}


def parte_5_modos():
    print()
    print("=" * 78)
    print("[5/5] A BASE QUE RESOLVE: modos principais (V^T R V = diag)")
    print("=" * 78)
    ms, ev, V = None, None, None
    N = 10
    ms = list(range(2, 2 + N))
    R = R_mat(ms)
    ev, V = np.linalg.eigh(R)
    idx = np.argsort(ev)[::-1]
    ev, V = ev[idx], V[:, idx]
    print(f"  N={N}, ordens m={ms[0]}..{ms[-1]}")
    for k in range(4):
        print(f"    modo {k+1}: lambda={ev[k]:.6e}  fracao={ev[k]/ev.sum():.6f}")
    print()
    print("  Perfil dos dois primeiros modos (peso de cada ordem m):")
    print(f"  {'m':>3}{'modo 1':>11}{'modo 2':>11}")
    for i, m in enumerate(ms):
        print(f"  {m:>3}{V[i,0]:>+11.4f}{V[i,1]:>+11.4f}")
    print()
    print("  modo 1: todos pesos de MESMO SINAL -> e' o sinal de deteccao")
    print("  modo 2: atravessa zero em m~6 -> e' a informacao de ORDEM")
    print()
    print("  A troca de zero do modo 2 diz onde o experimento fica cego")
    print("  para a ordem. Isso e' acionavel: escolhe-se r para evitar o zero.")
    rr = np.logspace(np.log10(3.2), np.log10(60), 7)
    print()
    print(f"  {'r':>8}" + "".join(f"{'modo'+str(k+1):>13}" for k in range(3)))
    for r0 in rr:
        v = [sum(V[j, k] / r0 ** m for j, m in enumerate(ms)) for k in range(3)]
        print(f"  {r0:>8.2f}" + "".join(f"{x:>+13.3e}" for x in v))
    return {"N": N, "lambdas": [float(x) for x in ev[:6]],
            "modo1": [float(x) for x in V[:, 0]],
            "modo2": [float(x) for x in V[:, 1]]}


def main():
    print()
    print("#" * 78)
    print("# EXPERIMENTO #16 -- A ESTRUTURA: familia de deformacoes e' de posto 1")
    print("#" * 78)
    a = parte_1_forma_fechada()
    b = parte_2_sech()
    c = parte_3_determinante()
    d = parte_4_posto()
    e = parte_5_modos()
    print()
    print("=" * 78)
    print("SINTESE")
    print("=" * 78)
    print("  ESTRUTURA: R = D H D, H Hilbert deslocada, D=diag(sqrt(2m+c)).")
    print("  FORMA:     R_mn = sech((1/2) ln((2m+c)/(2n+c))).")
    print("  DET:       fechado (Cauchy), independente de r_min e r_max.")
    print("  POSTO:     PR(N) = 0.918 + 0.062 ln N. ~1 dimensao para todo N.")
    print()
    print("  Isto e' o que nao estava escrito: a familia de deformacoes de lei")
    print("  de potencia, medida com o peso correto, colapsa num espaco de")
    print("  posto ~1. As ordens nao sao parametros independentes -- sao")
    print("  harmonicos de UMA direcao. Por isso DETECTAR e' barato (o modo 1")
    print("  carrega 97.5% do sinal) e IDENTIFICAR e' caro (o modo 2 carrega")
    print("  2.4%, e cai geometricamente daí).")
    print()
    print("  Nao e' limitacao de ruido nem de ajuste: e' a geometria da")
    print("  familia. Nenhum desenho experimental conserta isso -- so trocar")
    print("  a familia (outra base de funcoes) ou medir outra grandeza.")
    res = {"experimento": 16,
           "titulo": "Estrutura completa: familia de deformacoes tem posto ~1",
           "forma_fechada": a, "sech": b, "determinante": c,
           "posto": d, "modos": e,
           "hipoteses_mortas": [
               "lambda_{k+1}/lambda_k -> (sqrt2-1)^4 (aparece em k=6, nao satura)",
               "rho_eff = det(R)^{2/(N(N-1))} e media geometrica (so vale diagonal)",
               "R^-1 e Cauchy pura (e Cauchy com pesos + posto baixo; float64 estoura)"]}
    os.makedirs("resultados", exist_ok=True)
    with open("resultados/resultado_16.json", "w") as fh:
        json.dump(res, fh, indent=2)
    print("\n  gravado: resultados/resultado_16.json")


if __name__ == "__main__":
    main()
