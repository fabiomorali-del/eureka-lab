"""SUPERPOSICAO? A coordenada u=1/Omega e' LINEAR nas deformacoes:
   u = u_kerr + sum_m A_m/r^m
E a projecao M_w e' LINEAR. Logo as deformacoes SUPERPOEM EXATAMENTE.
Mas e^2 NAO superpoe -- tem termo cruzado. Isso e' INTERFERENCIA.

   e^2(c) = (1/N) c' G c ,   G_mn = <M_w t_m , M_w t_n>_w

G e' a MATRIZ DE GRAM das deformacoes projetadas. Seus autovalores sao os
"canais" de detectabilidade. Autovetor do menor autovalor = combinacao MAIS
ESCONDIDA -- uma deformacao stealth.
"""
import numpy as np
M,A,EPS=1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0; N=800
def om_kerr(r): return np.sqrt(M)/(r**1.5+A*np.sqrt(M))
def setup(r):
    u0=1.0/om_kerr(r); su=EPS*u0**2; w=1.0/su**2
    X=np.column_stack([r**1.5,np.ones_like(r)]); return u0,su,w,X

r=np.geomspace(RMIN,RMAX,N); u0,su,w,X=setup(r)
ms=list(range(2,11))
# projeta cada t_m e forma a Gram
P=[]
for m in ms:
    t=1.0/r**m
    b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t*w))
    P.append(t-X@b)
P=np.array(P)                      # (n_m, N)
G=(P*w)@P.T                        # (n_m, n_m) Gram ponderada
Gn=G/N                             # e^2 = c' Gn c

print("="*76)
print("1) SUPERPOSICAO EXATA: e^2(c) = c' G c / N ?")
print("="*76)
rng=np.random.default_rng(3)
for trial in range(3):
    c=rng.normal(size=len(ms))
    e2_gram=float(c@Gn@c)
    # mede direto
    t=sum(c[i]*r**(-ms[i]) for i in range(len(ms)))
    b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t*w))
    e2_direto=float(np.mean(((t-X@b)/su)**2))
    print(f"  trial {trial}: gram={e2_gram:.10e} direto={e2_direto:.10e} "
          f"razao={e2_direto/e2_gram:.10f}")
print("  => superposicao das AMPLITUDES e' exata; e^2 e' quadratico (nao superpoe).")

print()
print("="*76)
print("2) AUTOVALORES DE G/N: os canais de detectabilidade")
print("="*76)
ev,evec=np.linalg.eigh(Gn)
print(f"  {'canal':>6}{'autovalor (e^2)':>18}{'razao vs maior':>16}")
for i in range(len(ms)-1,-1,-1):
    print(f"  {len(ms)-i:>6}{ev[i]:>18.4e}{ev[i]/ev[-1]:>16.2e}")
print(f"\n  faixa dos autovalores: {ev[-1]/ev[0]:.2e}  ({len(ms)} canais)")
print("  Isso e' a hierarquia vista como ESPECTRO, nao como lista de m.")

print()
print("="*76)
print("3) A COMBINACAO MAIS ESCONDIDA (autovetor do menor autovalor)")
print("="*76)
v=evec[:,0]
print("  coeficientes (normalizados, maior=1):")
vm=v/np.max(np.abs(v))
for m,co in zip(ms,vm):
    print(f"    m={m:>2}: {co:+.4f}")
print(f"\n  e^2 dessa combinacao: {ev[0]:.4e}")
print(f"  e^2 do MELHOR componente sozinho: {min(Gn[i,i] for i in range(len(ms))):.4e}")
print(f"  razao: {ev[0]/min(Gn[i,i] for i in range(len(ms))):.3e}")
print("  => a combinacao e' MILHARES de vezes mais escondida que qualquer")
print("     componente individual. INTERFERENCIA DESTRUTIVA.")
