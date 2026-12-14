"""VALIDACAO FINAL da lei fechada, com simulacao COMPLETA (nao 2x2).

LEI:
  N_id = 4 zb^2 / (e^2 * u),     u = 1-R^2 = 1/(2m+7)^2
  N_det = 2(za+zb)^2 / e^2
  =>  N_id/N_det = [2 zb^2/(za+zb)^2] * e^2 * (2m+7)^2
     coeficiente = 0.2509

Teste: no N previsto, rodar o pipeline REAL (fit de base + 1 termo, BIC) e
medir a fracao de vezes que escolhe m e nao m+1. Deve dar 95%.
"""
import numpy as np
np.seterr(all='ignore')
MOM,ASPIN,EPS=1.5,0.8,1e-5
RMIN,RMAX=3.2,200.0
ZA,ZB=3.0,1.6449
def om(r): return np.sqrt(MOM)/(r**1.5+ASPIN*np.sqrt(MOM))
def desenho(N,q=1.0):
    lo,hi=RMIN**(-q),RMAX**(-q); u=(np.arange(N)+0.5)/N
    return (lo+u*(hi-lo))**(-1.0/q)
def base(r):
    u0=1.0/om(r); su=EPS*u0**2; w=1.0/su**2
    X=np.column_stack([r**1.5,np.ones_like(r)]); return u0,su,w,X
def proj(t,w,X):
    bb=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t*w)); return t-X@bb
def u_med(m,N=40000):
    r=desenho(N); u0,su,w,X=base(r)
    e1=proj(1.0/r**m,w,X); e2=proj(1.0/r**(m+1),w,X)
    a=np.sum(w*e1*e1); b=np.sum(w*e2*e2); c=np.sum(w*e1*e2)
    return 1-(c/np.sqrt(a*b))**2
def e_amp1(m,N=40000):
    r=desenho(N); u0,su,w,X=base(r)
    return np.sqrt(np.mean(w*proj(1.0/r**m,w,X)**2))

def Nid_lei(m,e2):
    return 4*ZB**2/(e2*u_med(m))
def Ndet_lei(e2): return 2*(ZA+ZB)**2/e2**2

def simula(N,m,e2,reps=400,seed=11):
    rng=np.random.default_rng(seed)
    r=desenho(N); u0,su,w,X=base(r)
    A=np.sqrt(e2)/e_amp1(m,N)
    sw=np.sqrt(w)
    Xm=np.column_stack([X,r**(-m)])*sw[:,None]
    Xp=np.column_stack([X,r**(-(m+1))])*sw[:,None]
    Qm,_=np.linalg.qr(Xm); Qp,_=np.linalg.qr(Xp)
    tm=(r**(-m)); t=r**(-m)
    acc=0
    for _ in range(reps):
        yw=(u0+A*t+rng.standard_normal(N)/sw)*sw
        rm=yw-Qm@(Qm.T@yw); rp=yw-Qp@(Qp.T@yw)
        # BIC com MESMO k nas duas -> compara chi2 puro
        if rm@rm<rp@rp: acc+=1
    return acc/reps

print("u medido vs lei 1/(2m+7)^2:")
for m in range(2,7): print(f"  m={m}: u={u_med(m):.5e}  1/(2m+7)^2={1/(2*m+7)**2:.5e}")

print(f"\n{'e^2':>6}{'m':>4}{'N_id lei':>11}{'N_det':>9}{'razao':>8}"
      f"{'coef':>8}{'poder real':>11}")
print("-"*56)
res=[]
for e2 in (0.3,1.0,3.0):
    for m in (2,3,4,5):
        N=int(Nid_lei(m,e2)); Nd=Ndet_lei(e2)
        p=simula(N,m,e2)
        coef=(N/Nd)/(e2*(2*m+7)**2)
        res.append((e2,m,N,Nd,N/Nd,coef,p))
        print(f"{e2:>6.1f}{m:>4}{N:>11.0f}{Nd:>9.0f}{N/Nd:>8.1f}"
              f"{coef:>8.3f}{p:>11.3f}")
cs=np.array([r[5] for r in res]); ps=np.array([r[6] for r in res])
print(f"\ncoeficiente medido: {cs.mean():.4f} +- {cs.std()/cs.mean()*100:.1f}%")
print(f"poder no N previsto: {ps.mean():.3f} (alvo 0.95), min={ps.min():.2f}")
print(f"coeficiente teorico 2*zb^2/(za+zb)^2 = {2*ZB**2/(ZA+ZB)**2:.4f}")
