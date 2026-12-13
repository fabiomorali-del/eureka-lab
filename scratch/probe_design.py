import numpy as np
from scipy.optimize import curve_fit
np.seterr(all='ignore')
RS, SIGMA = 3.0, 0.0015
def sq(f): return lambda r: np.sqrt(np.clip(f(r),0,None))
PH = {
 "Hayward":    sq(lambda r: 1-RS*r**2/(r**3+1.0**3)),
 "Bardeen":    sq(lambda r: 1-RS*r**2/(r**2+1.0**2)**1.5),
 "SimpVisser": sq(lambda r: 1-RS/np.sqrt(r**2+1.0**2)),
 "Exponencial":sq(lambda r: 1-(RS/r)*np.exp(-0.6/r)),
}
def fam(r,rs,a3): return np.sqrt(np.clip(1-rs/r+a3/r**3,0,None))
A,B,M = 3.05, 60.0, 4000
RF = np.geomspace(A,B,M)          # malha fina log-uniforme = o que geomspace faz

def per_point(g):
    y = g(RF)
    p,_ = curve_fit(fam,RF,y,p0=[3.0,1.0],sigma=np.full_like(RF,SIGMA),maxfev=200000)
    d = y - fam(RF,*p)
    # tangentes por diferenca finita
    def J(i,h):
        pp=list(p); pp[i]+=h
        return (fam(RF,*pp)-fam(RF,*p))/h
    J1,J2 = J(0,1e-6), J(1,1e-4)
    Jm = np.column_stack([J1,J2])
    # projecao ortogonal: d - Jm (Jm^T Jm)^-1 Jm^T d   (ponderada, poisson ~ uniforme)
    beta,*_ = np.linalg.lstsq(Jm,d,rcond=None)
    dperp = d - Jm@beta
    return p, dperp**2

print(f"{'fisica':<12}{'rs_fit':>9}{'a_fit':>10}{'lambda/N geom':>15}{'lambda/N opt':>14}{'ganho':>9}")
print("-"*72)
RES={}
for nome,g in PH.items():
    p,w = per_point(g)
    S = w.sum()
    lam_geo = S/M                      # por ponto, amostragem log-uniforme
    ws = np.sort(w)[::-1]
    # densidade otima: fracao dos pontos no topo
    # lambda/N com N pontos escolhidos nos melhores = (1/N)*sum_topN
    # razao assintotica: usa top 1% como proxy da eficiencia marginal
    k=40
    lam_opt = ws[:k].mean()            # lambda/N na regiao de maior sinal
    RES[nome]=(rf_gain:=lam_opt/lam_geo, p, w)
    print(f"{nome:<12}{p[0]:>9.5f}{p[1]:>10.5f}{lam_geo:>15.6f}{lam_opt:>14.6f}{lam_opt/lam_geo:>8.1f}x")

print("\n=== N necessario para 5 sigma (lambda=25), por fisica ===")
print(f"{'fisica':<12}{'N geom':>10}{'N otimo':>10}{'fator':>8}")
for nome,g in PH.items():
    lam_geo,_,w = RES[nome]; ws=np.sort(w)[::-1]
    Ngeo = 25/lam_geo
    # N otimo: quantos dos melhores pontos ate 25
    cum = np.cumsum(ws); Nopt = int(np.searchsorted(cum,25)+1)
    print(f"{nome:<12}{Ngeo:>10.0f}{Nopt:>10.0f}{Ngeo/Nopt:>7.1f}x")

print("\n=== onde a informacao esta? percentil de r no top-40 ===")
for nome,g in PH.items():
    _,_,w = RES[nome]; idx=np.argsort(w)[::-1][:40]
    print(f"  {nome:<12} r entre {RF[idx].min():.2f} e {RF[idx].max():.2f}  (mediana {np.median(RF[idx]):.2f})")
