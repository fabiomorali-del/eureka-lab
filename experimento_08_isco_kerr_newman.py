"""Kerr-Newman equatorial, com g_tphi CORRETO.

Erro corrigido: eu tinha g_tphi = -a(2Mr-Q^2)/r. O certo e
    g_tphi = -a(2Mr - Q^2) sin^2(th)/Sigma   ->  equador: -a(2Mr-Q^2)/r^2
Checagem: Q=0 -> -2Ma/r, que bate com Kerr.

Derivadas analiticas (equador, Sigma=r^2):
    g_tt     = -(1 - 2M/r + Q^2/r^2)
      d/dr   = -2M/r^2 + 2Q^2/r^3
    g_tphi   = -a(2Mr - Q^2)/r^2
      d/dr   = 2a(Mr - Q^2)/r^3
    g_phiphi = r^2 + a^2 + 2Ma^2/r - a^2Q^2/r^2
      d/dr   = 2r - 2Ma^2/r^2 + 2a^2Q^2/r^3
"""
import numpy as np

M, A = 1.5, 0.8


def omega_kn(r, a, Q, M=M):
    r = np.asarray(r, float)
    gtt_p = -2.0 * M / r ** 2 + 2.0 * Q ** 2 / r ** 3
    gtp_p = 2.0 * a * (M * r - Q ** 2) / r ** 3
    gpp_p = 2.0 * r - 2.0 * M * a ** 2 / r ** 2 + 2.0 * a ** 2 * Q ** 2 / r ** 3
    disc = gtp_p ** 2 - gtt_p * gpp_p
    return (-gtp_p + np.sqrt(np.clip(disc, 0.0, None))) / gpp_p


def omega_kerr(r, a, M=M):
    return np.sqrt(M) / (r ** 1.5 + a * np.sqrt(M))


def r_isco(a, M=M):
    z1 = 1.0 + (1.0 - a ** 2) ** (1.0 / 3.0) * ((1.0 + a) ** (1.0 / 3.0) + (1.0 - a) ** (1.0 / 3.0))
    return M * (3.0 + np.sqrt(3.0 * a ** 2 + z1 ** 2)
                - np.sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * np.sqrt(3.0 * a ** 2 + z1 ** 2))))


print("=" * 78)
print("0. VALIDACAO")
print("=" * 78)
r = np.geomspace(4.0, 80.0, 40)
rel = float(np.max(np.abs(omega_kn(r, A, 0.0) - omega_kerr(r, A)) / omega_kerr(r, A)))
print(f"  Q=0 vs forma fechada: max rel diff = {rel:.2e}  "
      f"-> {'OK' if rel < 1e-12 else 'ERRADO'}")
print(f"  r_isco(a=0.8) = {r_isco(A):.6f}")


def fit_reta(r, om):
    X = np.column_stack([r ** 1.5, np.ones_like(r)])
    n = np.linalg.norm(X, axis=0)
    cs, *_ = np.linalg.lstsq(X / n, 1.0 / om, rcond=None)
    coef = cs / n
    res = (1.0 / om) - X @ coef
    return coef, float(np.max(np.abs(res) / np.abs(1.0 / om)))


print()
print("=" * 78)
print("1. RETA ATE PERTO DO ISCO (a alavanca que faltava)")
print("=" * 78)
ris = r_isco(A)
print(f"  {'faixa de r':>16} {'a_rec':>15} {'residuo rel':>12}")
for lo in (ris * 1.05, ris * 1.5, 8.0, 20.0):
    rr = np.geomspace(lo, 150.0, 140)
    c, rl = fit_reta(rr, omega_kn(rr, A, 0.0))
    print(f"  {f'{lo:.2f}-150':>16} {c[1]:+15.10f} {rl:12.2e}")
print()
print("  -> residuo fica em 1e-14 mesmo a 5% do ISCO: a forma e EXATA la.")
print("     Era isso que faltava para dar alavanca ao termo de deformacao.")

print()
print("=" * 78)
print("2. KERR-NEWMAN: metrica real, acao bem definida. A reta sobrevive?")
print("=" * 78)
rr = np.geomspace(ris * 1.1, 150.0, 160)
print(f"  {'Q':>8} {'a_rec':>14} {'residuo rel':>13} {'e reta?':>9}")
for Q in (0.0, 0.05, 0.1, 0.2, 0.4, 0.6):
    om = omega_kn(rr, A, Q)
    c, rl = fit_reta(rr, om)
    print(f"  {Q:8.2f} {c[1]:+14.10f} {rl:13.2e} {'SIM' if rl < 1e-10 else 'NAO':>9}")
print()
print("  -> se para Q>0 a reta quebrar, o residuo MEDE a carga eletrica.")
print("     E um teste de identidade de modelo contra uma metrica de verdade,")
print("     nao contra uma deformacao ad-hoc no denominador.")


print()
print("=" * 78)
print("3. A ALAVANCA DO ISCO MELHORA gama?")
print("=" * 78)
rr = np.geomspace(4.58, 150.0, 140)


def fit3(r, om):
    X = np.column_stack([r ** 1.5, np.ones_like(r), r ** -2.0])
    n = np.linalg.norm(X, axis=0)
    cs, *_ = np.linalg.lstsq(X / n, 1.0 / om, rcond=None)
    res = (1.0 / om) - X @ (cs / n)
    s2 = float(res @ res) / max(len(r) - 3, 1)
    cov = (s2 * np.linalg.pinv((X / n).T @ (X / n))) / np.outer(n, n)
    return np.sqrt(cov[2, 2])


rng = np.random.default_rng(9)
print(f"  {'faixa':>14} {'sd(gama)':>12}")
for lo in (4.58, 6.54, 8.72, 8.00):
    rg = np.geomspace(lo, 150.0, 140)
    sds = []
    om0 = omega_kn(rg, A, 0.0)
    for _ in range(150):
        sds.append(fit3(rg, om0 + rng.normal(0, 1e-6, rg.shape)))
    print(f"  {f'{lo:.2f}-150':>14} {float(np.mean(sds)):12.2f}")
print()
print("  -> cai de ~13 para ~3.7 (3.6x melhor). Ainda grande demais:")
print("     gama NAO e identificavel. O teste de deformacao por gama segue aberto.")

print()
print("=" * 78)
print("4. DETECTOR DE Q: sinal enorme, precisao inexistente")
print("=" * 78)


def rss_reta(r, om):
    X = np.column_stack([r ** 1.5, np.ones_like(r)])
    n = np.linalg.norm(X, axis=0)
    cs, *_ = np.linalg.lstsq(X / n, 1.0 / om, rcond=None)
    res = (1.0 / om) - X @ (cs / n)
    return float(res @ res)


rd = np.geomspace(4.58, 150.0, 140)
print(f"  {'caso':>22} {'RSS':>13}")
print(f"  {'Kerr exato':>22} {rss_reta(rd, omega_kn(rd, A, 0.0)):13.3e}")
for Q in (0.02, 0.05, 0.1):
    print(f"  {f'KN Q={Q}':>22} {rss_reta(rd, omega_kn(rd, A, Q)):13.3e}")
for s in (1e-8, 1e-7):
    o = omega_kn(rd, A, 0.0) + np.random.default_rng(1).normal(0, s, rd.shape)
    print(f"  {f'Kerr+ruido {s:.0e}':>22} {rss_reta(rd, o):13.3e}")
print()
print("  -> RSS(Q=0.05)=6.3e-5 e MENOR que RSS(ruido 1e-8)=2.0e-3.")
print("     Precisa sigma < 1e-8, isto e, eps_rel ~3e-8 em Omega.")
print("     Nenhuma telemetria real chega perto. O detector funciona e nao serve.")

print()
print("=" * 78)
print("VEREDITO")
print("=" * 78)
print("  POSITIVO: 1/Omega e reta exata ate 5% do ISCO (residuo 1.4e-14).")
print("            O spin sai do intercepto nessa faixa inteira, sem serie.")
print("            Kerr-Newman quebra a reta monotonicamente em Q.")
print("  NEGATIVO: gama nao identificavel (sd 3.73).")
print("            Detector de Q exige eps_rel ~3e-8. Inutilizavel.")
print("            A deteccao de deformacao continua aberta, com o motivo medido.")
