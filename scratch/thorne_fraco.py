"""CONSEQUENCIA OUSADA: N_id/N_det ~ e^2. Para sinal FRACO, identificar
fica relativamente MAIS BARATO que detectar. Testar no regime e^2 << 1."""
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
    b=np.linalg.solve(X.T@(X*w[:,None]),X.T@(t*w)); return t-X@b
def u_e(m,N=40000):
    r=desenho(N); u0,su,w,X=base(r)
    e1=proj(1/r**m,w,X); e2=proj(1/r**(m+1),w,X)
    a=np.sum(w*e1*e1); b=np.sum(w*e2*e2); c=np.sum(w*e1*e2)
    return 1-(c/np.sqrt(a*b))**2, np.sqrt(np.mean(w*e1**2))
def Nid_lei(m,e2):
    u,_=u_e(m); return 4*ZB**2/(e2*u)
def Ndet_lei(e2): return 2*(ZA+ZB)**2/e2**2
def simula(N,m,e2,n_rep=600,seed=5,modo="id"):
    rng=np.random.default_rng(seed)
    r=desenho(N); u0,su,w,X=base(r)
    _,e1=u_e(m)
    A=np.sqrt(e2)/e1
    t=r**(-m); sw=np.sqrt(w)
    if modo=="id":
        Xm=np.column_stack([X,r**(-m)])*sw[:,None]
        Xp=np.column_stack([X,r**(-(m+1))])*sw[:,None]
        Qm,_=np.linalg.qr(Xm); Qp,_=np.linalg.qr(Xp); acc=0
        for _ in range(n_rep):
            yw=(u0+A*t+rng.standard_normal(N)/sw)*sw
            rm=yw-Qm@(Qm.T@yw); rp=yw-Qp@(Qp.T@yw)
            if rm@rm<rp@rp: acc+=1
        return acc/n_rep
    else:
        Q0,_=np.linalg.qr(X*sw[:,None]); acc=0
        for _ in range(n_rep):
            yw=(u0+A*t+rng.standard_normal(N)/sw)*sw
            r0=yw-Q0@(Q0.T@yw)
            z=(r0@r0-N)/np.sqrt(2*N)
            if z>ZA: acc+=1
        return acc/n_rep

print("Regime de sinal FRACO: a lei preve N_id/N_det = 0.25 e2/u(m)")
print(f"{'e^2':>7}{'m':>3}{'N_det':>10}{'N_id':>10}{'razao lei':>11}"
      f"{'poder det':>10}{'poder id':>10}")
print("-"*62)
for e2 in (0.03,0.1,0.3,1.0):
    for m in (2,4):
        Nd=int(Ndet_lei(e2)); Ni=int(Nid_lei(m,e2))
        razao=0.2508*e2/u_e(m)[0]
        pd_=simula(Nd,m,e2,n_rep=500,modo="det")
        pi_=simula(Ni,m,e2,n_rep=500,modo="id")
        flag=" <-- N_id < N_det" if Ni<Nd else ""
        print(f"{e2:>7.2f}{m:>3}{Nd:>10}{Ni:>10}{razao:>11.2f}"
              f"{pd_:>10.2f}{pi_:>10.2f}{flag}")

print("\n>>> se 'poder id' ~ 0.95 e N_id < N_det, a assimetria e' real:")
print("    identificar e' mais barato que detectar em sinal fraco.")
