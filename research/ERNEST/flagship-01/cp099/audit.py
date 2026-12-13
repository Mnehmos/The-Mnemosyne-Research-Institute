import itertools,json,numpy as np
from scipy.integrate import solve_ivp
RT=np.sqrt(3); F=2/(3*RT)
def potential(phi,g):
    x=np.exp(-2*phi/RT); z=-np.expm1(-2*phi/RT)
    return z*z/(16*g),x*z/(4*RT*g)
def tracking(x,h,kind):
    phi=-RT*np.log(x)/2; P=3*RT*h*(1-x)/(3*x-1) if kind=='tangent' else 0.
    z=3*(1+h*h)-P*P
    if z<=0: return None
    g=(1-x)*(1+3*x)/(8*z)
    N=np.sqrt(x)*(1-x)/(2*g)
    return phi,-h,P,g,N
def solve(c0,tol=3e-10,step=.04,core=True,after_bounce=False):
    phi,H,P,g,N=c0
    V,_=potential(phi,g); assert abs(3*(1+H*H)-P*P-2*V-N*np.exp(-phi/RT))<1e-10
    J0=H-P/RT
    q0=min(np.pi/2,np.arctan2(1,abs(H)),np.arctan2(1,abs(J0)))
    Lf=np.log(2*g*N/F)/3 if N else -np.inf
    def rhs(t,Y):
        L,H,f,P,e=Y
        mu=N*np.exp(-3*L-f/RT); V,d=potential(f,g)
        return [H,np.exp(-2*L)-P*P-mu/2,P,-3*H*P-d+mu/(2*RT),np.exp(-L)]
    def fold(t,y):return y[0]-Lf if N else 1.
    def cap(t,y):return q0-y[4]
    def bounce(t,y):return y[1]
    def a_cut(t,y):return y[0]-np.log(.08)
    def H_cut(t,y):return y[1]+500.
    ev=[fold,cap,bounce,a_cut,H_cut]
    for z in ev:z.direction=-1
    bounce.direction=1
    for z in ev[1:]:z.terminal=True
    cap.terminal=core
    if after_bounce: bounce.terminal=False
    s=solve_ivp(rhs,[0,10],[0,H,phi,P,0],rtol=tol,atol=tol/100,events=ev,max_step=step,method="DOP853",dense_output=True)
    ts=np.unique(np.r_[np.linspace(0,s.t[-1],2401),s.t,*s.t_events])
    L,H,f,P,e=s.sol(ts); A=np.exp(L); V,d=potential(f,g); mu=N*np.exp(-3*L-f/RT)
    err=3*(H*H+A**-2)-P**2-2*V-mu
    den=3*(H*H+A**-2)
    assert s.success and np.max(abs(err)/den)<5e-7
    M=A*A*mu; J=A*(H-P/RT)
    H1=A**-2-P*P-mu/2; P1=-3*H*P-d+mu/(2*RT)
    j1=A*A*(H*(H-P/RT)+H1-P1/RT)
    rhs1=1+J**2+4*A*P*J/RT+A*A*(d/RT-2*mu/3)
    jd=np.max(abs(j1-rhs1)/(1+abs(j1)+abs(rhs1)))
    tf=s.t_events[0][0] if len(s.t_events[0]) else None
    te=s.t_events[1][0] if len(s.t_events[1]) else None
    keep=ts>=tf if tf is not None else np.zeros(ts.shape,dtype=bool)
    qc=np.maximum(0,q0-e); inbound=np.maximum(-1,J*np.sin(qc)-np.cos(qc))
    Mbad=max(0,3-np.min(M[np.argmax(M>=3):])) if np.any(M>=3) else None
    term=next((name for name,v in zip(('cap','EF_bounce','a_cut','H_cut'),s.t_events[1:]) if len(v) and (name!='cap' or core) and (name!='EF_bounce' or not after_bounce)),'time')
    return dict(term=term,bounce_t=float(s.t_events[2][0]) if len(s.t_events[2]) else None,t_end=float(ts[-1]),a_end=float(A[-1]),fold_t=tf,cap_t=te,
        min_P_post=float(min(P[keep])) if np.any(keep) else None,fold_M=float(M[keep][0]) if np.any(keep) else None,
        max_J_post=float(max(J[keep])) if np.any(keep) else None,
        M0=float(M[0]),M_end=float(M[-1]),Mbad=Mbad,max_J=float(max(J)),
        causal_inward_max=float(max(inbound[ts<=te+1e-13])) if te is not None else float(max(inbound)),
        constraint=float(np.max(abs(err)/den)),cross_identity=float(jd))
def getcases():
    return [q for q in itertools.product([.9999,.998,.99,.97,.94,.9,.82,.75,.68,.6,.5,.42,.36,.338],
               [.001,.005,.015,.03,.08,.17,.35,.7],['tangent','rest']) if tracking(*q) is not None]
if __name__=='__main__':
    cases=getcases()
    rows=[dict(case=q,**solve(tracking(*q))) for q in cases]
    beyond=[dict(case=q,**solve(tracking(*q),core=False)) for q in cases]
    near=[r for r in rows if r['fold_t'] is not None]
    selected=list(dict.fromkeys([tuple(r['case']) for r in sorted(near,key=lambda x:x['causal_inward_max'],reverse=True)[:4]+
        sorted(near,key=lambda x:x['fold_M'])[:4]]+[(.94,.03,'tangent'),(.338,.001,'rest')]))
    tight=[dict(case=q,**solve(tracking(*q),tol=2e-12,step=.008)) for q in selected]
    # Deliberately prepared scalar; same normalization as CP095 e=.012.
    f=.012; H=-.30; g=(-np.expm1(-2*f/RT))**2/(24*(1+H*H))
    control=solve((f,H,0.,g,0.),tol=2e-12,step=.001)
    print(json.dumps(dict(core=rows,unbounded_homogeneous_only=beyond,refined=tight,displaced_control=control,post_bounce=[dict(case=q,**solve(tracking(*q),tol=2e-12,step=.004,after_bounce=True)) for q in [(.338,.001,'tangent'),(.36,.005,'tangent')]]),indent=2))
