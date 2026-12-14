"""Sonda 5: momentos EXATOS de Delta = chi2_0 - chi2_(X,g) sob ruido AR(1) em ln r.

  M = Q_X - Q_{X,g}          (rank <= 3, sempre)
  E[Delta]   = tr(M C) + A^2 g^T M g
  Var[Delta] = 2 tr((M C)^2) + 4 A^2 g^T M C M g

  tr((MC)^2) = tr(B^2),  B = S (U^T C U) S,  U^T U = I,  r<=3
  C v em O(N) por duas passagens (C_ij = phi^|i-j|).
"""
import numpy as np

np.seterr(all="ignore")

MOM, ASPIN, EPS = 1.5, 0.8, 1e-5
R_MIN, R_MAX = 3.2, 200.0
LSPAN = float(np.log(R_MAX / R_MIN))


def Cmul(V, phi):
    """(CV)_i = sum_j phi^|i-j| V_j  -- O(N) por duas passagens."""
    sq = V.ndim == 1
    if sq:
        V = V[:, None]
    N = V.shape[0]
    F = np.empty_like(V)
    F[0] = V[0]
    for i in range(1, N):
        F[i] = phi * F[i - 1] + V[i]
    B = np.empty_like(V)
    B[-1] = V[-1]
    for i in range(N - 2, -1, -1):
        B[i] = phi * B[i + 1] + V[i]
    out = F + B - V
    return out[:, 0] if sq else out


def setup(N, phi, m):
    r = np.geomspace(R_MIN, R_MAX, N)
    om = np.sqrt(MOM) / (r ** 1.5 + ASPIN * np.sqrt(MOM))
    su = EPS / om ** 2                       # sigma_i
    u0 = 1.0 / om
    y0 = u0 / su
    X = np.column_stack([r ** 1.5, np.ones(N)]) / su[:, None]
    g = (r ** (-m)) / su                     # direcao normalizada? nao: /sigma ja'
    return y0, X, g


def moments(N, phi, m, A):
    y0, X, g = setup(N, phi, m)
    Xg = np.column_stack([X, g])
    QX, _ = np.linalg.qr(X)
    QXg, _ = np.linalg.qr(Xg)
    M_ = QXg[:, -1]                          # a direcao nova (rank-1 em geral)
    # M = QX - QXg  -> aplicar M a v = QX QX^T v - QXg QXg^T v
    def Mv(v):
        # Delta = chi0^2 - chi1^2 = y'(P_{Xg} - P_X) y  ->  M = P_{Xg} - P_X
        return QXg @ (QXg.T @ v) - QX @ (QX.T @ v)

    # tr(M C) = sum_i e_i^T M C e_i  -- mas M tem posto <=3, faco via base
    # base ortonormal do span de M: Xg cols
    U, _ = np.linalg.qr(Xg)                  # base do span (N x 3)
    U = U[:, :3]
    MU = np.column_stack([Mv(U[:, k]) for k in range(3)])
    # M = P_{NU} com NU = MU ; tr(MC)=tr(NU^T C U) ; MCMC=NU^T C NU
    trMC = float(np.trace(MU.T @ Cmul(U, phi)))
    MCM = MU.T @ Cmul(MU, phi)
    trMC2 = float(np.trace(MCM))
    Mg = Mv(g)
    gMg = float(g @ Mg)
    gMCMg = float(Mg @ Cmul(Mg, phi))
    ED = trMC + A * A * gMg
    VD = 2.0 * trMC2 + 4.0 * A * A * gMCMg
    return ED, VD, trMC, trMC2, gMg, gMCMg


def teste(phi_val, m=2, N=4000, e2_alvo=0.3, reps=20000, seed=3):
    """Verifica se os momentos exatos batem com MC do pipeline real."""
    phi = phi_val
    y0, X, g = setup(N, phi, m)
    a = float(np.sum(g * g))                 # |g|^2 na METRICA INGENUA (escalada)
    A = np.sqrt(e2_alvo * N / a)
    ED, VD, trMC, trMC2, gMg, gMCMg = moments(N, phi, m, A)
    rng = np.random.default_rng(seed)
    # ruido: AR(1) com C_ij = phi^|i-j|, aplicado em O(N)
    def ar1(rng, n):
        """x com Cov(x_i,x_j)=phi^|i-j| (variancia 1)."""
        z = rng.standard_normal(n)
        x = np.empty(n)
        x[0] = z[0]
        sq = np.sqrt(1.0 - phi * phi)
        for t in range(1, n):
            x[t] = phi * x[t - 1] + sq * z[t]
        return x
    QX, _ = np.linalg.qr(X)
    Xg = np.column_stack([X, g])
    QXg, _ = np.linalg.qr(Xg)
    ds = []
    for _ in range(reps):
        en = ar1(rng, N)
        y = A * g + en
        r0 = y - QX @ (QX.T @ y)
        r1 = y - QXg @ (QXg.T @ y)
        ds.append(r0 @ r0 - r1 @ r1)
    ds = np.array(ds)
    print(f"  phi={phi:.4f} m={m} N={N} e^2={e2_alvo}  A={A:.4e}")
    print(f"    E[Delta]: exato={ED:>12.4f}  MC={ds.mean():>12.4f}  razao={ds.mean()/ED:.4f}")
    print(f"    sd[Delta]: exato={np.sqrt(max(VD,0)):>12.4f}  MC={ds.std():>12.4f}  razao={ds.std()/np.sqrt(max(VD,1e-30)):.4f}")
    print(f"    tr(MC)={trMC:.4f} tr((MC)^2)={trMC2:.4f} gMg={gMg:.4e} gMCMg={gMCMg:.4e}")
    return ED, VD, ds


print("VALIDACAO: os momentos exatos batem com MC?")
for phi in (0.0, 0.5, 0.9, 0.98):
    teste(phi, m=2, N=4000, e2_alvo=0.3, reps=4000)
    print()
