import itertools,json
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
from scipy.special import expit
rt=np.sqrt(3.)
def V(p,g):
    K=np.exp(-2*p/rt);z=-np.expm1(-2*p/rt)
    return z*z/(16*g),K*z/(4*rt*g)
def config(f,h,pi=0.):
    return np.expm1(-2*f/rt)**2/(8*(3*(1+h*h)-pi*pi))
def taper(z):
    x=np.clip(z,1e-15,1-1e-15)
    y=expit(1/x-1/(1-x))
    return y,-y*(1-y)*(1/x**2+1/(1-x)**2)
def initial(f,h,b,w,tol):
    g=config(f,h);Rb=np.sin(b);Re=Rb+w
    # Pi=0 on the entire initial slice; J=0 and K_R=K_T+R K_T'.
    K=lambda z:-h*taper(z)[0]
    def rhs(x,Y):
        r=Rb+w*x;s,ds=taper(x);phi=f*s;phir=f*ds/w;Kt=K(x)
        H=1-Y[0]/r+(r*Kt)**2
        return w*r*r*(H*phir**2+2*V(phi,g)[0]),
    muc=(1+h*h)*Rb**3
    sol=solve_ivp(rhs,[0,1],[muc],method='DOP853',rtol=tol,atol=tol/30,dense_output=True)
    Z=np.linspace(0,1,1501);r=Rb+w*Z;mu=sol.sol(Z)[0];KT=K(Z);H=1-mu/r+(r*KT)**2
    ds=taper(Z)[1];pR=f*ds/w;n=-KT*r
    yE=n-np.sqrt(H);xE=n+np.sqrt(H)
    yJ=n-np.sqrt(H)*(1-r*pR/rt);xJ=n+np.sqrt(H)*(1-r*pR/rt)
    deriv_bound=4.5 # global derivative sup, hence bound on integral of derivative squared
    z=2*f/rt; ratio=(z/(-np.expm1(-z)))**2
    cap=(muc+Re**2*((1+(Re*h)**2)*f*f/w*deriv_bound+V(f,g)[0]*ratio*w))/Rb
    assert cap<1 and max(yE)<0 and max(yJ)<0 and min(xE)>0 and min(xJ)>0, (f,cap,min(xE),min(xJ))
    # Independently verify the Hamiltonian equation by differentiating the metric.
    grid=np.linspace(.07,.93,197);delta=2e-4
    def hh(x):
        r=Rb+w*x
        return 1-sol.sol(x)[0]/r+(r*K(x))**2
    dh=(-hh(grid+2*delta)+8*hh(grid+delta)-8*hh(grid-delta)+hh(grid-2*delta))/(12*delta*w)
    rr=Rb+w*grid;Kt=K(grid);kprime=-h*taper(grid)[1]/w;Kr=Kt+rr*kprime
    ss,dd=taper(grid);pr=f*dd/w
    res=2*(1-hh(grid)-rr*dh)/rr**2+4*Kr*Kt+2*Kt*Kt-2*hh(grid)*pr**2-4*V(f*ss,g)[0]
    return dict(Rb=Rb,Re=Re,wall=w,tol=tol,analytic_compactness_upper=float(cap),
                max_sampled_compactness=float(max(mu/r)),adm_GM=float(mu[-1]/2),
                yE_max=float(max(yE)),yJ_max=float(max(yJ)),xE_min=float(min(xE)),xJ_min=float(min(xJ)),
                constraint_residual=float(max(abs(res))))
def evolution(f,h,b,q,T,tol,p0=0.):
    g=config(f,h,p0)
    def rhs(x,y):
        L,H,p,P,e,tj=y;a=np.exp(L)
        v,dv=V(f*p,g)
        return f*H,f*(a**-2-P*P),P,f*(-3*H*P-dv),f/a,f*np.exp(-f*p/rt)
    sol=solve_ivp(rhs,[0,T],[0,h,1,p0,0,0],method='DOP853',rtol=tol,atol=tol/40,dense_output=True)
    def obs(X):
        L,H,p,P,e,tj=sol.sol(X);a=np.exp(L);p=f*p;F=np.exp(2*p/rt)
        vv,dv=V(p,g)
        H1=a**-2-P*P;P1=-3*H*P-dv
        E=a*H;J=a*(H-P/rt);JJ=H-P/rt
        xE=E*np.sin(q)+np.cos(q);yE=E*np.sin(q)-np.cos(q)
        xJ=J*np.sin(q)+np.cos(q);yJ=J*np.sin(q)-np.cos(q)
        C=3*(H*H+a**-2)-P*P-2*vv
        # Ricci directly from Jordan FLRW H_J=sqrt(F)*(H-P/sqrt(3)).
        RJ=6*F*(H1-P1/rt+P*JJ/rt+2*JJ*JJ+a**-2)
        CR=2*g*RJ-np.expm1(2*p/rt)
        jprime=a*a*(H*JJ+H1-P1/rt)
        gate=jprime-(1+J*J)
        gate2=4*(a*P/rt)*J+a*a*dv/rt
        return dict(X=X,t=X*f,tj=tj,F=F,a=a,H=H,q=q,e=e,phi=p,P=P,Rj=a*np.sin(q)/np.sqrt(F),
          xE=xE,yE=yE,xJ=xJ,yJ=yJ,constraint=C,legendre_error=CR,gate=gate,gate_error=gate-gate2)
    times=np.linspace(0,T,3001)
    O=obs(times)
    assert max(O['H'])<0 and min(b-q-O['e'])>0, (f,h,q,max(O['H']),min(b-q-O['e']))
    assert max(abs(O['constraint']))<(3e-7 if tol>1e-10 else 1e-9) and max(abs(O['legendre_error']))<2e-9, (f,q,tol,max(abs(O['constraint'])),max(abs(O['legendre_error'])))
    u=np.flatnonzero((O['xJ']>0)&(O['yJ']>0))
    assert len(u)>0 and O['yJ'][0]<0 and O['yJ'][-1]<0
    a=brentq(lambda x:obs(x)['yJ'],times[u[0]-1],times[u[0]],xtol=1e-14)
    z=brentq(lambda x:obs(x)['yJ'],times[u[-1]],times[u[-1]+1],xtol=1e-14)
    J=obs(times[np.argmax(O['yJ'])])
    return dict(phi0=f,h0=h,b=b,q=q,gamma=g,tol=tol,root_times=[a*f,z*f],
       proper_duration=float(obs(z)['tj']-obs(a)['tj']),peak=J,initial=obs(0.),final=obs(T),
       area_gain=float((obs(z)['Rj']/obs(a)['Rj'])**2-1),max_E_ingoing=float(max(O['yE'])),
       min_E_outgoing=float(min(O['xE'])),maximum_H=float(max(O['H'])),max_gate=float(max(O['gate'])),
       min_causal_slack=float(min(b-q-O['e'])),max_constraint=float(max(abs(O['constraint']))),
       max_legendre_error=float(max(abs(O['legendre_error']))),max_gate_residual=float(max(abs(O['gate_error']))))
def control():
    t=np.linspace(0,.35,300);J=1/np.cos(2*t)-np.tan(2*t)
    # Exact zero potential comparator: incoming signal front at chi_b=t_init+pi/4.
    c=np.pi/4-t-1e-8
    y=J*np.sin(c)-np.cos(c)
    assert max(y)<0
    return float(max(y))
if __name__=='__main__':
    rows=[evolution(f,-.30,1.145,q,3.8,t) for f,q,t in itertools.product([.002,.006,.012],[.99,1.03,1.08],[2e-9,3e-12])]
    ini=[initial(f,-.30,1.145,.028,tol) for f,tol in itertools.product([.002,.006,.012],[2e-9,3e-12])]
    asym=[]
    h=-.30;w=np.sqrt(3*(1+h*h))
    for q in [.99,1.03,1.08]:
        theta=np.arcsin((1/np.tan(q)-h)/np.sqrt(1+h*h))
        a,b=theta/w,(np.pi-theta)/w
        ga=2*(h*(b-a)+2*np.cos(theta)/np.sqrt(3.))
        ref=next(r for r in rows if r['q']==q and r['phi0']==.002 and r['tol']==3e-12)
        assert max(abs(np.array(ref['root_times'])/.002-[a,b]))<.004
        assert abs(ref['area_gain']/.002-ga)<.004
        asym.append(dict(q=q,root_times_per_epsilon=[a,b],area_gain_per_epsilon=ga))
    print(json.dumps(dict(core=rows,initial=ini,zero_potential_front_control=control(),asymptotic=asym),indent=2,default=lambda x: float(x)))
