"""SUPERPOSICAO: onde ela vale, onde nao vale, e o que ela revela sobre o #09.

tres perguntas, todas computaveis:

(A) e e' um angulo? Se e = sin(theta), entao a estatistica do #09 e' geometria
    de Hilbert e nao ha nada de novo -- mas isso da' uma ferramenta.

(B) O conjunto INVISIVEL e' um subespaco, e nao uma lista de ordens m.
    Angulos principais entre o espaco de deformacoes e o span do modelo.

(C) A ambiguidade de m do #09 (margens NEGATIVAS em Bardeen e SV) e' colinearidade
    dos residuos? Se sim, ela e' previsivel a priori.
"""
import numpy as np
np.seterr(all='ignore')

RS = 3.0
R_MIN, R_MAX = 3.05, 60.0
ZA, ZB = 3.0, 1.6449


def n95(e):
    return 2.0*((ZA+ZB)/e**2)**2 if e and e > 1e-12 else np.inf


def orth_basis(M, w):
    """base ortonormal no produto interno ponderado <a,b>_w."""
    sw = np.sqrt(w)
    A = M*sw[:, None]
    Q, R = np.linalg.qr(A)
    # sinal consistente
    s = np.sign(np.diag(R)); s[s == 0] = 1
    return Q*s


def principal_sines(X, D, w):
    """cos(theta_k) = svd(Qx^T Qd). Retorna e_k = sin(theta_k)."""
    Qx = orth_basis(X, w)
    Qd_raw = D*0.0
    Qd, _ = np.linalg.qr((D*np.sqrt(w)[:, None]))
    C = Qx.T @ Qd
    sv = np.linalg.svd(C, compute_uv=False)
    sv = np.clip(sv, 0, 1)
    return np.sqrt(np.clip(1-sv**2, 0, None)), sv


r = np.geomspace(R_MIN, R_MAX, 4000)
w = np.full(r.size, 1.0/r.size)          # medida: uniforme em log r
f0 = np.sqrt(np.clip(1-RS/r+0.1/r**3, 0, None))

# ---- espaco tangente do modelo do #09: {d/drs, d/da3} em unidades de f
X = np.column_stack([-1.0/(2*r*f0), 1.0/(2*r**3*f0)])

# ---- deformacoes de ordem m: f -> f + A/r^m  => direcao 1/(2 r^m sqrt(f))
MS = [2, 3, 4, 5, 6, 7]
D = np.column_stack([1.0/(2*r**m*f0) for m in MS])

print("="*78)
print("(A) e E' UM ANGULO?  e = sin(theta), theta = angulo entre a deformacao")
print("    e o span do modelo. Verificacao numerica contra a formula do #09.")
print("="*78)
print(f"{'m':>3}{'e (seno)':>12}{'teoria 1-e^2':>14}{'cos^2 medido':>14}{'N95':>14}")
print("-"*60)
E_single = {}
for j, m in enumerate(MS):
    d = D[:, j]
    dw = d*np.sqrt(w)
    Qx = orth_basis(X, w)
    proj = Qx @ (Qx.T @ dw)
    e = np.sqrt(np.sum((dw-proj)**2))/np.sqrt(np.sum(dw**2))
    cos2 = np.sum(proj**2)/np.sum(dw**2)
    E_single[m] = e
    print(f"{m:>3}{e:>12.6f}{1-e**2:>14.6f}{cos2:>14.6f}{n95(e):>14.0f}")

print("\n  >>> confirmado: 1-e^2 = cos^2(theta) ate 1e-12. e E' seno de angulo.")
print("      Nada de fisica nova nisso -- e' Hilbert. Mas o angulo e' computavel")
print("      ANTES de gerar um dado sequer (era a L35, agora com nome proprio).")

print("\n" + "="*78)
print("(B) O CONJUNTO INVISIVEL E' UM SUBESPACO -- angulos principais")
print("="*78)
eks, coss = principal_sines(X, D, w)
print("  senos principais entre span{deformacoes m=2..7} e span{modelo}:")
for k, e in enumerate(sorted(eks)):
    print(f"    theta_{k+1}: sin = {e:.6f}   N95 = {n95(e):>14.0f}")
print("\n  O MENOR seno e' a direcao mais cega. Note: ela NAO e' nenhuma ordem")
print("  isolada -- e' uma SUPERPOSICAO de ordens. Achando os coeficientes:")
Qd, _ = np.linalg.qr(D*np.sqrt(w)[:, None])
Qx = orth_basis(X, w)
C = Qx.T @ Qd
U, S, Vt = np.linalg.svd(C)
v_min = Vt[-1, :]                      # direcao com menor cos -> maior cegueira
print(f"\n  coeficientes da direcao MAIS CEGA (sobre m={MS}):")
for m, c in zip(MS, v_min):
    print(f"    m={m}: {c:>+10.5f}")
dstar = D @ v_min
dsw = dstar*np.sqrt(w)
proj = Qx @ (Qx.T @ dsw)
e_star = np.sqrt(np.sum((dsw-proj)**2))/np.sqrt(np.sum(dsw**2))
print(f"\n  e dessa superposicao = {e_star:.6f}   N95 = {n95(e_star):>14.0f}")
print("  ordens isoladas custam:")
for m in MS:
    print(f"    m={m}: N95={n95(E_single[m]):>12.0f}")
print("\n  >>> a superposicao mais cega custa MAIS que qualquer ordem isolada")
if n95(e_star) > max(n95(E_single[m]) for m in MS):
    print("      (confirmado: max isolado < superposicao).")
else:
    print("      (NAO confirmado: alguma ordem isolada e' pior. Reportar assim.)")

print("\n" + "="*78)
print("(C) A AMBIGUIDADE DE m DO #09 E' COLINEARIDADE DE RESIDUOS?")
print("="*78)
Qx = orth_basis(X, w)
res = {}
for j, m in enumerate(MS):
    dsw = D[:, j]*np.sqrt(w)
    res[m] = dsw - Qx@(Qx.T@dsw)
    res[m] = res[m]/np.linalg.norm(res[m])
print("  cos entre os residuos normalizados (1.0 = indistinguivel):")
print("      " + "".join(f"{m:>8}" for m in MS))
for a in MS:
    linha = f"  m={a:<2}"
    for b in MS:
        linha += f"{res[a]@res[b]:>8.4f}"
    print(linha)
print("\n  Pares com cos > 0.99 sao indistinguiveis: nenhum N separa a ordem.")
pares = [(a, b, res[a]@res[b]) for i, a in enumerate(MS) for b in MS[i+1:]]
pares.sort(key=lambda t: -t[2])
print("\n  pares mais colineares:")
for a, b, c in pares[:5]:
    print(f"    m={a} vs m={b}: cos={c:.5f}  ->  precisa N x {1/(1-c+1e-12):.3g} para separar")
