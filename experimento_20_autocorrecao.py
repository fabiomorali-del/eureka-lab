"""Experimento #20 -- AUTOCORRECAO: o PR do #16-#19 era da PARAMETRIZACAO.

O ERRO
------
No #16 (e herdeiro no #18 e #19) eu medi o "posto efetivo" (participation
ratio, PR) da matriz de Gram das deformacoes 1/r^m e conclui que a familia
tem posto ~1. Isso foi apresentado como propriedade FISICA.

E' FALSO. PR nao e' invariante a reparametrizacao da mesma familia.
O subespaco span{1/r^2,...,1/r^11} projetado e' um objeto geometrico unico,
mas posso parametriza-lo por T -> T V com V invertivel. A Gram vira V'GV e
C = D^-1 G D (correlacao) muda. Medido, no MESMO subespaco:

    parametrizacao                      PR      lambda_1
    monomios 1/r^m (canonica)         1.0507     9.7527
    escala de coluna (diagonal)       1.0507     9.7527   [unica invariatne]
    ortonormal (QR)                   3.2835     4.2368
    Gram-Schmidt (mantem ordem)      10.0000     1.0000
    Chebyshev no indice m             1.0257     9.8732
    mistura aleatoria (det != 0)      1.0069     9.9657

PR de 1.007 a 10.000 para o MESMO subespaco fisico. O numero nao significa
nada sem fixar a base.

O QUE E' INVARIANTE
-------------------
1. Os angulos entre deformacoes FIXAS: R(m,n). Medido igual a 1e-16 entre
   parametrizacoes. Foi isso que o Exp #15 (R(m,m+1)) e o #16 (forma de
   Cauchy) mediram corretamente -- essas partes SOBREVIVEM.
2. Os valores singulares do problema branqueado A = sqrt(w)*proj(1/r^m),
   porque A'A = G e os autovalores de G sao invariantes a V apenas se
   V for unitaria... ATENCAO: nao sao. Somente a MATRIZ de Gram e' o objeto.
   O que comparo entre spans sao os mesmos T, entao a comparacao vale.

A LEI QUE SOBREVIVE
-------------------
O posto numerico (numero de s_k > 1e-8 * s_1) do problema branqueado:

  - INDEPENDENTE de n (8, 12, 16, 24, 40, 80 ordens): saturado em 7
  - INDEPENDENTE do peso c (0, 2, 4, 6, 8, 10): 7 em todos
  - INDEPENDENTE da base do modelo (r^1.5, r^0.5, r^3, r): 7 em todos
  - INDEPENDENTE de r_max (20 a 10000): 7 em todos
  - DEPENDE de r_min, com um MAXIMO em r_min ~ 1.0 (posto 11)

A razao de escala do problema segue

    ln(s_1/s_8) = 11.439 + 6.985 * ln(r_min)        R^2 = 0.9938

O expoente 6.985 ~ 7 = (indice do autovalor) e' a assinatura: o peso w=r^-6
mais o decaimento 1/r^m produzem essa potencia. Nao e' coincidencia -- e'
contabilidade de expoentes.

Consequencia: o numero de ordens separaveis e' ~7 com r_min=3.2 e sobe para
~11 se r_min -> 1. Mas r_min=3.2 e' o ISCO de Kerr, fisicamente fixo. Logo
7 nao e' escolha de desenho.
"""
import json
import os

import numpy as np

C_W = 6.0


def projeta(r, m, base_pow=1.5, c=C_W):
    """Projeta 1/r^m no ortogonal de span{r^base_pow, 1} com peso r^-c."""
    w = r ** (-c)
    X = np.column_stack([r ** base_pow, np.ones_like(r)])
    A = X.T @ (X * w[:, None])
    t = r ** (-float(m))
    b = np.linalg.solve(A, X.T @ (t * w))
    return t - X @ b, w


def matriz_T(rmin, rmax, nord=16, N=1200, base_pow=1.5, c=C_W):
    r = np.geomspace(rmin, rmax, N)
    ms = np.arange(2, 2 + nord)
    T = []
    w = None
    for m in ms:
        t, w = projeta(r, m, base_pow, c)
        T.append(t)
    return np.column_stack(T), w, ms


def valores_singulares(rmin, rmax, **kw):
    T, w, _ = matriz_T(rmin, rmax, **kw)
    return np.linalg.svd(np.sqrt(w)[:, None] * T, compute_uv=False)


def posto_numerico(s, limiar=1e-8):
    return int(np.sum(s > limiar * s[0]))


def parte_1_nao_invariante():
    """PR muda com a parametrizacao da MESMA familia."""
    print("=" * 84)
    print("[1/5] O ERRO: PR NAO e' invariante a reparametrizacao")
    print("=" * 84)
    r = np.geomspace(3.2, 200.0, 400)
    ms = np.arange(2, 12)
    T = np.column_stack([projeta(r, m)[0] for m in ms])
    w = r ** (-C_W)

    def corr(Tm):
        G = Tm.T @ (Tm * w[:, None])
        d = np.sqrt(np.diag(G))
        C = G / np.outer(d, d)
        ev = np.linalg.eigvalsh(C)[::-1]
        return float(np.trace(C) ** 2 / np.sum(C * C)), float(ev[0])

    linhas = []
    pr, l1 = corr(T)
    print(f"  {'parametrizacao':<34}{'PR':>9}{'lambda_1':>10}")
    print(f"  {'monomios 1/r^m (canonica)':<34}{pr:>9.4f}{l1:>10.4f}")
    linhas.append({"param": "canonica", "PR": pr, "lam1": l1})

    Vd = np.diag(1.0 / np.linalg.norm(T, axis=0))
    p2, l2 = corr(T @ Vd)
    print(f"  {'escala de coluna (diagonal)':<34}{p2:>9.4f}{l2:>10.4f}"
          f"   <- unica equivalente")
    Q, _ = np.linalg.qr(T @ Vd)
    p3, l3 = corr(Q)
    print(f"  {'ortonormal (QR)':<34}{p3:>9.4f}{l3:>10.4f}")
    B = T.copy().astype(float)
    for j in range(B.shape[1]):
        for k in range(j):
            B[:, j] -= (B[:, k] @ (w * B[:, j])) / (B[:, k] @ (w * B[:, k])) * B[:, k]
    p4, l4 = corr(B)
    print(f"  {'Gram-Schmidt (mantem ordem)':<34}{p4:>9.4f}{l4:>10.4f}")
    Vc = np.polynomial.chebyshev.chebvander(np.arange(10), 9)
    p5, l5 = corr(T @ Vc)
    print(f"  {'Chebyshev no indice m':<34}{p5:>9.4f}{l5:>10.4f}")
    rng = np.random.default_rng(7)
    Vr = np.eye(10) + 0.9 * rng.normal(size=(10, 10))
    p6, l6 = corr(T @ Vr)
    print(f"  {'mistura aleatoria (det != 0)':<34}{p6:>9.4f}{l6:>10.4f}")
    print()
    todos = [pr, p2, p3, p4, p5, p6]
    print(f"  PR de {min(todos):.4f} a {max(todos):.4f} para o MESMO")
    print("  subespaco fisico.")
    print("  => o 'posto ~1' do #16 era da PARAMETRIZACAO, nao da fisica.")
    return linhas


def parte_2_invariante_angulos():
    """O que sobrevive: os angulos entre deformacoes fixas."""
    print()
    print("=" * 84)
    print("[2/5] O QUE SOBREVIVE: R(m,n) e' invariante (dif 1e-16)")
    print("=" * 84)
    r = np.geomspace(3.2, 200.0, 800)
    w = r ** (-C_W)
    ms = np.arange(2, 12)
    T = np.column_stack([projeta(r, m)[0] for m in ms])
    print(f"  {'par (m,n)':>12}{'R medido':>14}{'R do Exp #16':>15}{'dif':>10}")
    linhas = []
    for i, j in ((0, 1), (0, 4), (1, 3), (2, 5), (0, 9)):
        m, n = ms[i], ms[j]
        a = T[:, i] @ (w * T[:, j]) / np.sqrt(
            (T[:, i] @ (w * T[:, i])) * (T[:, j] @ (w * T[:, j])))
        teo = np.sqrt((2 * m + C_W) * (2 * n + C_W)) / (m + n + C_W)
        print(f"  {f'({m},{n})':>12}{a:>14.7f}{teo:>15.7f}{a-teo:>10.2e}")
        linhas.append({"m": int(m), "n": int(n), "R_medido": float(a),
                       "R_teo": float(teo)})
    print()
    print("  A formula de Cauchy do #16 SOBREVIVE: ela fala dos angulos entre")
    print("  elementos FIXOS do espaco de funcoes, que sao geometricos.")
    print("  O erro do #16 foi extrapolar de angulos (invariante) para")
    print("  autovalores da Gram de coeficientes (dependente de base).")
    return linhas


def parte_3_posto_robusto():
    """O invariante robusto: posto numerico saturado."""
    print()
    print("=" * 84)
    print("[3/5] O INVARIANTE ROBUSTO: posto = 7, saturado")
    print("=" * 84)
    print("  'posto' = # de s_k > 1e-8 * s_1 do problema branqueado")
    print(f"  {'variavel':>26}{'valor':>10}{'posto':>8}")
    linhas = []
    for n in (8, 12, 16, 24, 40, 80):
        s = valores_singulares(3.2, 200.0, nord=n)
        p = posto_numerico(s)
        print(f"  {'n ordens':>26}{n:>10}{p:>8}")
        linhas.append({"var": "n_ordens", "valor": n, "posto": p})
    for c in (0, 2, 4, 6, 8, 10):
        s = valores_singulares(3.2, 200.0, c=c)
        p = posto_numerico(s)
        print(f"  {'peso c':>26}{c:>10}{p:>8}")
        linhas.append({"var": "peso_c", "valor": c, "posto": p})
    for rm in (20.0, 100.0, 1000.0, 10000.0):
        s = valores_singulares(3.2, rm)
        p = posto_numerico(s)
        print(f"  {'r_max':>26}{rm:>10.0f}{p:>8}")
        linhas.append({"var": "r_max", "valor": rm, "posto": p})
    for bp in (0.5, 1.0, 1.5, 3.0):
        s = valores_singulares(3.2, 200.0, base_pow=bp)
        p = posto_numerico(s)
        print(f"  {'base r^p':>26}{bp:>10.1f}{p:>8}")
        linhas.append({"var": "base_pow", "valor": bp, "posto": p})
    print()
    print("  INVARIANTE a n, peso, r_max e base do modelo. DEPENDE de r_min.")
    return linhas


def parte_4_lei_rmin():
    """A lei do posto: depende SO de r_min, com maximo em r_min~1."""
    print()
    print("=" * 84)
    print("[4/5] A LEI: o posto depende so de r_min, com MAXIMO em r_min ~ 1")
    print("=" * 84)
    print(f"  {'r_min':>7}{'posto':>8}{'s_1/s_8':>13}")
    linhas = []
    for rmin in (0.5, 0.8, 1.0, 1.3, 1.6, 2.0, 2.5, 3.2, 5.0, 7.0, 10.0):
        s = valores_singulares(rmin, 1000.0)
        p = posto_numerico(s)
        ratio = float(s[0] / s[7]) if len(s) > 7 else float("nan")
        print(f"  {rmin:>7.2f}{p:>8}{ratio:>13.2e}")
        linhas.append({"r_min": rmin, "posto": p, "s1_sobre_s8": ratio})
    print()
    print("  Maximo em r_min ~ 1.0 (posto 11). Nosso caso r_min=3.2 (ISCO de")
    print("  Kerr) da 7. r_max NAO importa (7 de 20 a 10000).")
    print()
    print("  A razao de escala segue lei de potencia em r_min:")
    xs, ys = [], []
    for rmin in (1.3, 1.6, 2.0, 2.5, 3.2, 4.0, 5.0, 7.0, 10.0):
        s = valores_singulares(rmin, 1000.0)
        xs.append(np.log(rmin))
        ys.append(np.log(float(s[0] / s[7])))
    A = np.column_stack([np.ones(len(xs)), np.array(xs)])
    co, *_ = np.linalg.lstsq(A, np.array(ys), rcond=None)
    res = np.array(ys) - A @ co
    r2 = 1 - np.sum(res ** 2) / np.sum((np.array(ys) - np.mean(ys)) ** 2)
    print(f"    ln(s_1/s_8) = {co[0]:.3f} + {co[1]:.3f} ln(r_min)"
          f"     R^2 = {r2:.4f}")
    print(f"    expoente {co[1]:.3f} ~ 7 = indice do autovalor.")
    print("    E' contabilidade: peso w=r^-6 mais decaimento 1/r^m.")
    return {"por_rmin": linhas,
            "lei": {"a": float(co[0]), "b": float(co[1]), "r2": float(r2)}}


def parte_5_veredito():
    """O que fica e o que cai."""
    print()
    print("=" * 84)
    print("[5/5] VEREDITO: o que cai e o que fica")
    print("=" * 84)
    print("  CAI (era artefato de base):")
    print("    - #16 'a familia tem posto ~1'            -> nao e' invariante")
    print("    - #16 'PR(N) = 0.918 + 0.0620 ln N'       -> idem")
    print("    - #18 'PR = ln(x_max/x_min)/4'            -> idem (so' p/ grade")
    print("      uniforme em ln x, que e' UMA parametrizacao)")
    print("    - #19 'lambda_1*PR = N*I1/I2'             -> idem (regra de")
    print("      contabilidade de uma base especifica)")
    print()
    print("  FICA (invariante a base):")
    print("    - #15 R(m,m+1) = sqrt(1 - 1/(2m+7)^2)     -> angulos")
    print("    - #16 R_mn = sqrt((2m+c)(2n+c))/(m+n+c)   -> angulos")
    print("    - #16 det R fechado (Cauchy), indep. de a,b")
    print("    - #20 posto numerico = 7 (r_min=3.2), maximo 11 em r_min~1,")
    print("      independente de n, peso, r_max, base do modelo")
    print("    - #20 ln(s1/s8) = 11.44 + 6.99 ln(r_min)")
    print()
    print("  A licao: PRODUTOS INTERNOS de elementos fixos sao geometricos.")
    print("  AUTOVALORES DE GRAM DE COEFICIENTES nao sao, a menos que a base")
    print("  seja ortonormal. Sempre declare a base ao reportar um posto.")
    return None


def main():
    print()
    print("#" * 84)
    print("# EXPERIMENTO #20 -- AUTOCORRECAO: PR era da PARAMETRIZACAO")
    print("#" * 84)
    a = parte_1_nao_invariante()
    b = parte_2_invariante_angulos()
    c = parte_3_posto_robusto()
    d = parte_4_lei_rmin()
    e = parte_5_veredito()
    print()
    print("=" * 84)
    print("SINTESE")
    print("=" * 84)
    print("  ERRO: PR varia de 1.007 a 10.000 no MESMO subespaco fisico,")
    print("  conforme a parametrizacao. Os numeros do #16/#18/#19 nao")
    print("  descrevem a fisica; descrevem a escolha de coordenadas.")
    print()
    print("  INVARIANTE: posto = 7 (r_min=3.2), independente de n, peso,")
    print("  r_max e base. Depende so' de r_min, com maximo 11 em r_min~1.")
    res = {"experimento": 20,
           "titulo": "Autocorrecao: PR era da parametrizacao; posto real = 7",
           "nao_invariante": a, "angulos_invariantes": b,
           "posto_robusto": c, "lei_rmin": d,
           "cai": ["#16 posto ~1 e PR(N)", "#18 PR=ln(x)/4",
                   "#19 lambda_1*PR=N*I1/I2"],
           "fica": ["#15 R(m,m+1)", "#16 R_mn Cauchy e det",
                    "#20 posto=7 independente de n/peso/r_max/base"]}
    os.makedirs("resultados", exist_ok=True)
    with open("resultados/resultado_20.json", "w") as fh:
        json.dump(res, fh, indent=2)
    print("\n  gravado: resultados/resultado_20.json")


if __name__ == "__main__":
    main()
