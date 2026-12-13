"""Sonda 4: a coordenada exata u = 1/Omega tem DOIS defeitos estatisticos.

1. HETEROSCEDASTICIDADE: ruido absoluto eps em Omega vira
       sigma_u = eps / Omega^2 = eps * u^2
   e como u ~ r^1.5/sqrt(M),  sigma_u ~ r^3.  Varia ~1e5 na faixa. -> WLS.

2. VIES DE JENSEN: 1/(Omega+eps) e' NAO-LINEAR.
       E[u] = u + sigma^2 u^3 + O(sigma^4)
   O vies cresce com u^3 ~ r^4.5 -> IMITA deformacao. Falso positivo.

O #07 usou OLS nao-ponderado. Estes dois efeitos estavam la, nao medidos.
"""
import numpy as np

M = 1.5
A_SPIN = 0.8
R_MIN, R_MAX, N = 3.2, 200.0, 60


def om_kerr(r, a=A_SPIN, M=M):
    return np.sqrt(M) / (r**1.5 + a * np.sqrt(M))


r = np.geomspace(R_MIN, R_MAX, N)
om = om_kerr(r)
u = 1.0 / om

print("=" * 78)
print("1) HETEROSCEDASTICIDADE: sigma_u = eps/Omega^2 cresce como r^3")
print("=" * 78)
EPS = 1e-5
print(f"  {'r':>8}{'Omega':>12}{'u=1/Omega':>14}{'sigma_u':>12}{'rel. a min':>12}")
su = EPS / om**2
for i in (0, 10, 20, 30, 40, 50, N - 1):
    print(f"  {r[i]:>8.2f}{om[i]:>12.6f}{u[i]:>14.4f}{su[i]:>12.3e}{su[i]/su.min():>12.1f}")
print(f"\n  sigma_u varia por fator {su.max()/su.min():.3e} na faixa.")
print("  OLS nao-ponderado trata todos como iguais -> dominado pelos")
print("  pontos de r grande, que sao os MAIS ruidosos em u.")

print()
print("=" * 78)
print("2) VIES DE JENSEN: E[1/(Omega+eps)] - 1/Omega = +eps^2/Omega^3")
print("=" * 78)
rng = np.random.default_rng(7)
nsim = 400000
for eps in (1e-6, 1e-5, 1e-4):
    bias_teo = eps**2 * u**3
    # Monte Carlo em alguns r
    print(f"\n  eps = {eps:.0e}")
    print(f"  {'r':>8}{'vies teor':>13}{'vies MC':>13}{'razao':>9}")
    for i in (0, 15, 30, 45, N - 1):
        uu = 1.0 / (om[i] + rng.normal(0.0, eps, nsim))
        mc = float(np.mean(uu) - u[i])
        print(f"  {r[i]:>8.2f}{bias_teo[i]:>13.3e}{mc:>13.3e}"
              f"{mc/bias_teo[i] if bias_teo[i] > 0 else np.nan:>9.3f}")
print("\n  O vies tem sinal POSITIVO e cresce como u^3 ~ r^4.5.")
print("  Uma deformacao real entra como A/r^2 em u, que tambem cresce com r.")
print("  => ruido puro pode ser lido como deformacao. AMEACA DE FP.")
