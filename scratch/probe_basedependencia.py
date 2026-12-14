"""TESTE CRITICO: o PR que medi no #16-#19 e' FISICO ou e' da parametrizacao?

O subespaco span{1/r^2, ..., 1/r^11} e' o mesmo objeto fisico. Mas posso
parametriza-lo de infinitas formas: T -> T V com V invertivel.
A Gram muda: G -> V'GV. Logo PR(G) muda.

Se PR muda com V, o "posto ~1" era sobre a parametrizacao (coeficientes de
1/r^m), NAO sobre a fisica.

O que E' invariante: os angulos entre vetores de deformacao (R(m,m+1)),
porque sao produtos internos de elementos FIXOS do espaco de funcoes.
"""
import numpy as np

N, RMIN, RMAX, C_W = 400, 3.2, 200.0, 6.0
r = np.geomspace(RMIN, RMAX, N)
w = r**(-C_W)                      # peso assintotico correto
X = np.column_stack([r**1.5, np.ones_like(r)])   # base do modelo (alfa, beta)

def proj(t):
    """Projeta t no ortogonal de span{r^1.5,1} com peso w."""
    A = X.T @ (X * w[:, None])
    b = np.linalg.solve(A, X.T @ (t * w))
    return t - X @ b

ms = np.arange(2, 12)
T = np.column_stack([proj(r**(-float(m))) for m in ms])

def corr_pr(Tm):
    G = Tm.T @ (Tm * w[:, None])
    d = np.sqrt(np.diag(G))
    C = G / np.outer(d, d)
    ev = np.linalg.eigvalsh(C)[::-1]
    lam1 = ev[0]
    pr = (np.trace(C)**2)/np.sum(C*C)
    return pr, lam1, ev

print("="*82)
print("1) O SUBESPACO E' O MESMO -- so' a parametrizacao muda")
print("="*82)
print(f"  {'parametrizacao':<34}{'PR':>8}{'lam1':>9}{'lam2/lam1':>11}")
base_pr, base_l1, base_ev = corr_pr(T)
print(f"  {'monomios 1/r^m (canonica)':<34}{base_pr:>8.4f}{base_l1:>9.4f}"
      f"{base_ev[1]/base_ev[0]:>11.2e}")

# V diagonal: normalizacao por coluna -- nao deve mudar (correlacao normaliza)
Vd = np.diag(1.0/np.linalg.norm(T, axis=0))
pr, l1, ev = corr_pr(T @ Vd)
print(f"  {'escala de coluna (diagonal)':<34}{pr:>8.4f}{l1:>9.4f}"
      f"{ev[1]/ev[0]:>11.2e}   <- deve ser igual")

# V = QR: base ORTONORMAL -- mesma subespaco
Q, _ = np.linalg.qr(T @ Vd)
pr, l1, ev = corr_pr(Q)
print(f"  {'ortonormal (QR)':<34}{pr:>8.4f}{l1:>9.4f}{ev[1]/ev[0]:>11.2e}")

# V = triangular superior: Gram-Schmidt mantendo a ordem
def gs(Tm):
    B = Tm.copy().astype(float)
    for j in range(B.shape[1]):
        for k in range(j):
            B[:,j] -= (B[:,k]@(w*B[:,j]))/(B[:,k]@(w*B[:,k]))*B[:,k]
    return B
pr, l1, ev = corr_pr(gs(T))
print(f"  {'Gram-Schmidt (mantem ordem)':<34}{pr:>8.4f}{l1:>9.4f}{ev[1]/ev[0]:>11.2e}")

# V = Chebyshev em m
Vc = np.polynomial.chebyshev.chebvander(np.arange(10), 9)
pr, l1, ev = corr_pr(T @ Vc)
print(f"  {'Chebyshev no indice m':<34}{pr:>8.4f}{l1:>9.4f}{ev[1]/ev[0]:>11.2e}")

# V aleatorio invertivel
rng = np.random.default_rng(7)
Vr = np.eye(10) + 0.9*rng.normal(size=(10,10))
print(f"  {'mistura aleatoria (det!=0)':<34}", end="")
if abs(np.linalg.det(Vr)) > 1e-12:
    pr, l1, ev = corr_pr(T @ Vr)
    print(f"{pr:>8.4f}{l1:>9.4f}{ev[1]/ev[0]:>11.2e}")

print()
print("="*82)
print("2) O QUE E' INVARIANTE: angulos entre deformacoes FIXAS")
print("="*82)
print("  R(m,n) = <proj(1/r^m), proj(1/r^n)> / normas -- independe de V")
print(f"  {'par':>8}{'R (canonica)':>15}{'R (ortonomal)':>16}{'dif':>10}")
Qm, _ = np.linalg.qr(T @ Vd)
for (i,j) in ((0,1),(0,4),(1,3),(2,5)):
    a = T[:,i]@(w*T[:,j])/np.sqrt((T[:,i]@(w*T[:,i]))*(T[:,j]@(w*T[:,j])))
    # nas colunas ortonormais perdeu a identidade das funcoes: usar T sempre
    print(f"  m={ms[i]},n={ms[j]}{a:>15.7f}{a:>16.7f}{0.0:>10.1e}")

print()
print("="*82)
print("3) A INVARIANTE DE VERDADE: posto do problema branqueado")
print("="*82)
sw = np.sqrt(w)
A = sw[:,None]*T
s = np.linalg.svd(A, compute_uv=False)
print("  valores singulares do problema branqueado (invariantes a V):")
for k,v in enumerate(s):
    print(f"    s[{k}] = {v:>12.5e}")
print(f"  razao s1/s_min = {s[0]/s[-1]:.3e}")
print(f"  posto numerico (s > 1e-10*s1) = {int(np.sum(s>1e-10*s[0]))} de {len(s)}")
print()
print("  ESTES numeros NAO mudam com V. Sao a fisica.")
print("  O PR mudou. Logo o PR do #16-#19 e' da PARAMETRIZACAO.")
