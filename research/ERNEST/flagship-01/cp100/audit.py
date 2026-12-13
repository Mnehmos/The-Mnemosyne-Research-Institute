import json,itertools
from fractions import Fraction as Q
from math import factorial
import numpy as np
from scipy.integrate import solve_ivp

def exbound(x,n=20):
    assert x>=0 and x<Q(n+2)
    total=sum((x**k/Q(factorial(k)) for k in range(n+1)),Q(0))
    return total,total+(x**(n+1)/Q(factorial(n+1)))/(1-x/Q(n+2))

def certify():
    rho,beta=Q(2,25),Q(9,5)
    ee=exbound(2*rho)[1]; xhi=ee/3; xlo=1/(3*ee)
    hpos=Q(9,4)*ee*(1-xlo)**2+Q(9,8)*ee
    vmax=max(xhi*(3*xhi-1),Q(1,12))
    vpos=ee+Q(3,2)*ee*vmax
    Lh=hpos/beta+4*beta*rho; Lv=vpos/beta+6*beta*rho
    L=Q(207,100); assert max(Lh,Lv,beta)<L
    # π/2 < 11/7. Bootstrap radius is strictly closed.
    R=Q(3,1000)*exbound(L*Q(11,7))[1]
    assert R<rho
    Wmax=Q(9,4)*ee*(1-xlo)**2
    Mmin=3-3*(beta*rho)**2-Wmax
    Ymax=Q(3,2)*ee
    assert Ymax<2 and Mmin>0
    return {k:float(z) for k,z in locals().items() if isinstance(z,Q)}

def ivp(init,rtol=4e-11,step=.035,vacuum=False):
    u,b,h,v=init
    J0=h-v;assert J0<=1e-12 and h<=1e-12
    q0=min(np.pi/2,np.arctan2(1.,abs(h)),np.arctan2(1.,abs(J0)))
    def fields(u,b,h,v):
        x=np.exp(-2*b)/3.; A=np.exp(2*u)
        W=2.25*A*(1-x)**2
        P=1.5*A*x*(1-x)
        M=3*(1+h*h-v*v)-W
        Y=1.5*A*(1-x)
        return x,W,P,M,Y
    def f(t,z):
        u,b,h,v=z;_,W,P,M,Y=fields(*z)
        if vacuum: M=0.
        return [h,v,h*h+1-3*v*v-M/2,-2*h*v-P+M/6]
    def bound(t,z):return .90-np.max(np.abs(z))
    bound.terminal=True;bound.direction=-1
    def jcross(t,z):
        u,b,h,v=z
        return (h-v)*np.sin(q0-t)-np.cos(q0-t)
    jcross.direction=1
    sol=solve_ivp(f,[0,q0],init,rtol=rtol,atol=rtol/100,method='DOP853',max_step=step,events=[bound,jcross],dense_output=True)
    assert sol.success
    ts=np.unique(np.r_[np.linspace(0,sol.t[-1],1221),*sol.t_events])
    u,b,h,v=sol.sol(ts);x,W,P,M,Y=fields(u,b,h,v)
    nu=M*np.exp(u+b)/2
    J=h-v
    r1=h*h+1-3*v*v-M/2-(-2*h*v-P+M/6)
    r2=Y-1-J**2
    md=h+v
    # Dust conservation check not defined by integrating N.
    dW=2*W*h+9*np.exp(2*u)*x*(1-x)*v
    df=f(0.,(u,b,h,v))
    dM=6*h*df[2]-6*v*df[3]-dW
    mu_res=dM+M*md
    slope=J*np.sin(q0-ts)-np.cos(q0-ts)
    gate=Y*np.sin(q0-ts)**2/2
    def maxi(x):return float(np.max(x))
    return dict(init=[float(z) for z in init],time=float(ts[-1]),initial_nu=float(nu[0]),
                Mmin=float(np.min(M)),max_Y=maxi(Y),max_gate=maxi(gate),
                max_ingoing=maxi(slope),max_J=maxi(J),
                max_box=maxi(abs(np.vstack((u,b,h/1.8,v/1.8)))),
                relative_dust_number_drift=maxi(abs(nu-nu[0]))/max(1.,abs(nu[0])),
                independent_dust_derivative=maxi(abs(mu_res)),
                riccati_residual=maxi(abs(r1-r2)),
                crossing_eta=[float(t) for t in sol.t_events[1]],
                gate_at_crossing=[float(1.5*np.exp(2*sol.sol(t)[0])*(1-np.exp(-2*sol.sol(t)[1])/3)*np.sin(q0-t)**2/2) for t in sol.t_events[1]])

def from_cp099(x,h,kind):
    root=np.sqrt(3.)
    phi=-root*np.log(x)/2; P=3*root*h*(1-x)/(3*x-1) if kind=='tangent' else 0.
    z=3*(1+h*h)-P*P
    g=(1-x)*(1+3*x)/(8*z)
    return (-.5*np.log(18*g),phi/root-.5*np.log(3),-h,P/root)
def prepared():
    f=.012; H=-.3; g=(-np.expm1(-2*f/np.sqrt(3)))**2/(24*(1+H*H))
    # Operational stop checks deviations from static; the CP095 control starts
    # far outside the box, so the event never cuts it at the initial point.
    return (-.5*np.log(18*g),f/np.sqrt(3)-.5*np.log(3),H,0.)
if __name__=='__main__':
    c=certify()
    rng=np.random.default_rng(100)
    inits=[]
    for v in itertools.product([-.003,.003],[-.003,.003],[-.003,0.],[-.003,.003]):
        u,b,h,p=v
        if h<=p:inits.append((u,b,1.8*h,1.8*p))
    for _ in range(200):
        u,b,h,p=rng.uniform(-.003,.003,4);h=-abs(h);p=max(p,h)
        inits.append((u,b,1.8*h,1.8*p))
    rows=[ivp(z) for z in inits]
    assert all(z['max_gate']<1 and z['max_box']<c['rho'] for z in rows)
    cases=[(.338,.001,'tangent'),(.36,.005,'tangent'),(.82,.03,'rest'),(.94,.03,'rest')]
    ctr=[dict(case=z,**ivp(from_cp099(*z))) for z in cases]
    pc=ivp(prepared(),step=.001,vacuum=True)
    assert pc['max_ingoing']>0 and min(pc['gate_at_crossing'])>=1
    summ={k:max(r[k] for r in rows) for k in ['max_box','max_gate','max_Y','riccati_residual','relative_dust_number_drift','independent_dust_derivative']}
    print(json.dumps(dict(certificate=c,summary=summ,sampled=rows,cp099_controls=ctr,prepared=pc),indent=2))
