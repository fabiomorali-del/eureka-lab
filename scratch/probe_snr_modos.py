"""O QUE IMPORTA DE VERDADE: modos com SNR acima do limiar.

PR mede quantos modos o kernel SEPARA. Mas um modo resolvivel com sinal
minusculo nao serve. O objetivo real:

    M_efetivo = numero de modos com |c_k|/sigma_k > z

Onde c_k e' o coeficiente do modo k e sigma_k o ruido nele.

Para uma base ORTONORMAL (triangular estreito ~ delta), todos os modos
tem o mesmo peso, mas o SINAL total e' fixo. Entao:
  - base correlacionada (lei de potencia): poucos modos, cada um com
    muito sinal
  - base quase-ortogonal: muitos modos, cada um com pouco sinal

A pergunta: existe otimo INTERIOR?
"""
import numpy as np

def PR_traco(R):
    t1=np.trace(R); t2=np.sum(R*R); return float(t1*t1/t2)

def R_kernel(u, rho):
    return rho(u[:,None]-u[None,:])

def modos_snr(u, rho, e_total=0.3):
    """Autovalores de R = variancia de cada modo (normalizado).
    Sinal total fixo e_total^2 distribuido conforme os autovalores.
    SNR do modo k = sqrt(lambda_k) * e_total / sqrt(1)  (ruido unitario
    no espaco branqueado).
    """
    R=R_kernel(u,rho)
    ev=np.linalg.eigvalsh(R)[::-1]
    return ev

print("="*80)
print("O CONFLITO: PR (modos separados) vs SNR (sinal por modo)")
print("="*80)
span=40.0; N=400
u=np.linspace(0,span,N)
cands={
 "potencias sech(t/2)": lambda t: 1/np.cosh(t/2),
 "triangular a=2":      lambda t: np.maximum(0,1-np.abs(t)/2),
 "triangular a=1":      lambda t: np.maximum(0,1-np.abs(t)),
 "triangular a=0.5":    lambda t: np.maximum(0,1-2*np.abs(t)),
}
print(f"  {'familia':<22}{'PR':>8}{'lam1':>10}{'lam2':>10}{'lam5':>10}{'lam1/lam2':>11}")
for k,f in cands.items():
    ev=modos_snr(u,f)
    l1=ev[0]; l2=ev[1] if len(ev)>1 else 0; l5=ev[4] if len(ev)>4 else 0
    print(f"  {k:<22}{PR_traco(R_kernel(u,f)):>8.2f}{l1:>10.3f}{l2:>10.3e}"
          f"{l5:>10.3e}{(l1/l2 if l2>0 else np.inf):>11.2f}")

print()
print("  O total tr(R) = N em todos (kernel correlacionado tem traco N).")
print("  A DIFERENCA e' como o traco se espalha: potencia concentra,")
print("  triangular espalha. Concentrar da SNR alta em POUCOS modos.")
print()
print("="*80)
print("O NUMERO QUE DECIDE: quantos modos com SNR>z, dado e_total")
print("="*80)
print("  Modelo: y = sum_k c_k phi_k + ruido(1). SNR_k = |c_k| sqrt(lam_k).")
print("  Energia fixa sum c_k^2 = E. Otimo: c_k ~ sqrt(E/M) => SNR_k ~ sqrt(E lam_k/M).")
print(f"  {'familia':<22}{'PR':>7}{'modos SNR>1':>13}{'modos SNR>2':>13}{'modos SNR>3':>13}")
for k,f in cands.items():
    ev=modos_snr(u,f); ev=ev[ev>1e-12]
    PR=PR_traco(R_kernel(u,f))
    E=0.3
    linha=[]
    for z in (1,2,3):
        # c_k distribui energia igualmente pelos PR modos efetivos
        M=max(PR,1.0)
        snr=np.sqrt(E*ev/M)
        linha.append(int(np.sum(snr>z)))
    print(f"  {k:<22}{PR:>7.2f}{linha[0]:>13}{linha[1]:>13}{linha[2]:>13}")
print()
print("  Se 'modos SNR>z' for MAIOR para triangular estreito, o desenho")
print("  ortogonal ganha de verdade -- nao so em PR, mas em informacao.")
