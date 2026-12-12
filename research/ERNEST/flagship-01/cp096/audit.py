import itertools,json,numpy as np
from scipy.integrate import solve_ivp
RT=np.sqrt(3.)
FM=2/(3*RT)
def potential(phi,g):
    x=np.exp(-2*phi/RT);z=-np.expm1(-2*phi/RT)
    return z*z/(16*g),x*z/(4*RT*g)
def setup(x,h,ph):
    phi=-RT*np.log(x)/2
    dp=-3*RT*(1-x)/(3*x-1)
    P=(-h*dp) if ph=='tangent' else 0.
    H=-h
    G=(1-x)*(1+3*x)/(8*(3*(1+h*h)-P*P))
    if G<=0:raise ValueError('bad initial constraint')
    mu=x*(1-x)/(2*G)
    N=mu/np.sqrt(x)
    return phi,H,P,G,N
def solve(x,h,phase,tol,max_step=np.inf):
    phi,H,P,g,N=setup(x,h,phase)
    mu0=N*np.exp(-phi/RT)
    Af=(2*g*N/FM)**(1/3)
    J0=H-P/RT
    maxcap=min(np.pi/2,np.arctan2(1,abs(H)),np.arctan2(1,abs(J0)))
    def fn(t,Y):
        L,H,phi,P,e,CHE=Y
        A=np.exp(L);mu=N*np.exp(-3*L-phi/RT)
        _,d=potential(phi,g)
        return [H,A**-2-P*P-mu/2,P,-3*H*P-d+mu/(2*RT),A**-1,
                -3*H-P/RT]
    def fold(t,y):return y[0]-np.log(Af)
    def cap(t,y):return maxcap-y[4]
    def bounce(t,y):return y[1]
    for e in [fold,cap,bounce]:e.terminal=True
    fold.direction=-1;cap.direction=-1;bounce.direction=1
    y0=[0,H,phi,P,0,np.log(mu0)]
    S=solve_ivp(fn,[0,10],y0,rtol=tol,atol=tol/60,method='DOP853',dense_output=True,
                events=[fold,cap,bounce],max_step=max_step)
    assert S.success
    tt=np.linspace(0,S.t[-1],2201);L,H,f,P,e,ch=S.sol(tt);A=np.exp(L)
    V,d=potential(f,g);mu=N*np.exp(-3*L-f/RT)
    H1=A**-2-P**2-mu/2
    P1=-3*H*P-d+mu/(2*RT)
    Je=A*(H-P/RT)
    Jo=H-P/RT
    Jprime=A*A*(H*Jo+H1-P1/RT)
    cross=Jprime-(1+Je*Je)
    # Generalizes CP095 to conformal dust.
    cross2=4*A*P*Je/RT+A*A*(d/RT-2*mu/3)
    RJ=6*np.exp(2*f/RT)*(H1-P1/RT+P*Jo/RT+2*Jo**2+A**-2)
    err=3*(H*H+A**-2)-P**2-2*V-mu
    capq=np.clip(maxcap-e,0,maxcap)
    worst=np.maximum(-1,Je*np.sin(capq)-np.cos(capq))
    M=A*A*mu
    mins=M[np.argmax(M>=3):] if np.any(M>=3) else np.array([])
    below=float(max(0,3-min(mins))) if len(mins) else 0.
    term=next((name for name,v in zip(('fold','no_core','bounce'),S.t_events) if len(v)),'time')
    assert np.max(abs(err))<3e-6 and np.max(abs(np.exp(ch)/mu-1))<1e-9
    assert np.max(abs(2*g*RJ-np.expm1(2*f/RT)))<1e-6
    return dict(x=x,h=h,init_phase=phase,tol=tol,steps=len(S.t),
          gamma=g,M0=mu0,M_end=float(M[-1]),M_min=float(min(M)),M_barrier_violation=below,
          H_end=float(H[-1]),stop=term,t_end=float(S.t[-1]),eta_end=float(e[-1]),a_end=float(A[-1]),
          Pi_min=float(min(P)),max_Q_positive_use=float(max(Je)),max_ingoing_upper=float(max(worst)),max_time_worst=float(tt[np.argmax(worst)]),
          max_small_adiabatic_optical=float(max(Je[(A*abs(H))<.2])) if np.any((A*abs(H))<.2) else None,
          init_mass_ratio=float(abs(h)/np.sqrt(x*(3*x-1)/(12*g))),max_constraint=float(max(abs(err))),
          max_dust_residual=float(max(abs(np.exp(ch)/mu-1))),max_J_identity=float(max(abs(cross-cross2))),
          max_Jordan_R_identity=float(max(abs(2*g*RJ-np.expm1(2*f/RT)))))
if __name__=='__main__':
    cases=list(itertools.product([.9999,.998,.99,.97,.94,.9,.82,.75,.68],[.005,.03,.08,.17,.35],['tangent','rest']))
    cases += list(itertools.product([.6,.5,.42,.36],[.005,.015],['tangent','rest']))
    rows=[solve(*q,6e-10) for q in cases]
    neg=sorted(rows,key=lambda q:q['max_ingoing_upper'],reverse=True)
    upper=sorted(rows,key=lambda q:q['max_Q_positive_use'],reverse=True)
    cs=dict.fromkeys([(q['x'],q['h'],q['init_phase']) for q in neg[:3]+upper[:3]]+
                    [(.9999,.08,'tangent'),(.94,.03,'tangent'),(.82,.03,'tangent')])
    tight=[solve(*q,3e-12,max_step=.007) for q in cs]
    # Kinematic identities for ordinary pressure, presuming minimal Jordan matter.
    rng=np.random.default_rng(96);H=-rng.uniform(.01,3,1000);aa=rng.uniform(.1,3,1000)
    frac=rng.uniform(-1,1,1000);P=RT*abs(H)*frac;w=rng.uniform(0,1,1000)
    room=3*aa*aa*(H*H-P*P/3)
    M=3+room*rng.random(1000);V=(room+3-M)/(2*aa**2)
    M_logdot=-(1+3*w)*H-(1-3*w)*P/RT
    assert np.min(M_logdot)>=0 and max(aa*(H-P/RT))<=0 and min(V)>=0
    print(json.dumps(dict(rows=rows,tight=tight,pressure_controls=dict(cases=1000,min_log_derivative=float(min(M_logdot)),max_J=float(max(aa*(H-P/RT))))),indent=2))
