import json,numpy as np
from scipy.integrate import cumulative_simpson,quad
from scipy.optimize import brentq
from scipy.special import expit
RB,RE=.65,.8
def taper(r):
    z=np.clip((r-RB)/(RE-RB),1e-15,1-1e-15)
    K=expit(1/z-1/(1-z))
    return K,-K*(1-K)*(1/z**2+1/(1-z)**2)/(RE-RB)
def init(N):
    x=np.linspace(0.,1.1,N);K,Kp=taper(x);Pi=np.sqrt(3)*K
    mu=cumulative_simpson(x*x*Pi*Pi,x=x,initial=0)
    d=np.divide(mu,x,out=np.zeros_like(x),where=x!=0)
    h=1-d+(K*x)**2
    ints=np.linspace(.01,1.,151)
    from scipy.interpolate import CubicSpline
    H=CubicSpline(x,h)
    Kd,Kdp=taper(ints);kr=Kd+ints*Kdp
    # 3R + K² - KijKij = 16πG rho = 2 Pi²; independent geometry reconstruction.
    ham=2*(1-H(ints)-ints*H(ints,nu=1))/ints**2+4*kr*Kd+2*Kd**2-6*Kd**2
    core=x<RB
    exact=quad(lambda q:3*q*q*taper(q)[0]**2,0.,RE,points=[RB,RE],epsabs=1e-13)[0]
    return dict(n=N,maximum_compactness=float(max(d)),minimum_h=float(min(h)),
      core_h_error=float(max(abs(h[core]-1))),adm_massG=float(mu[-1]/2),independent_integral_error=float(abs(mu[-1]-exact)),
      hamiltonian_residual=float(max(abs(ham))))
def fdesign(phi,delta,t0,W):
    tphi=-np.expm1(-np.sqrt(3)*phi)/3
    x=(tphi-t0)/W
    X=np.clip(x,1e-25,1-1e-15)
    T=X*(1-X)
    z=np.exp(4-1/T)
    zx=z*(1-2*X)/T**2
    b=np.where((x>0)&(x<1),z,0.)
    bp=np.where((x>0)&(x<1),zx,0.)
    ff=-delta*b
    ffphi=-delta*bp*np.exp(-np.sqrt(3)*phi)/(np.sqrt(3)*W)
    return ff,ffphi
def evalcore(t,q,delta=.18,t0=.301,W=.009):
    D=1-3*t;a=D**(1/3);H=-1/D;phi=-np.log(D)/np.sqrt(3);P=np.sqrt(3)/D
    R=a*q
    f,fp=fdesign(phi,delta,t0,W);F=np.exp(f)
    r=R/np.sqrt(F)
    E=H*R
    J=(H-fp*P/2)*R
    return dict(t=t,q=q,R=R,r=r,F=F,H=H,phi=phi,Fphi_ln=fp,
                Xe=1+E,Ye=-1+E,Xj=1+J,Yj=-1+J,
                front=RB-(1-D**(2/3))/2,ZoverF=2-1.5*fp*fp)
def pulse(q,delta=.18,t0=.301,W=.009):
    f=lambda t:evalcore(t,q,delta,t0,W)
    t=np.linspace(t0-.001,t0+W+.002,3001);r=f(t);i=np.argmax(r['Yj']);
    trapped=(r['Xe']<0)&(r['Ye']<0)
    assert np.all(trapped) and min(r['front'])>q
    tt=r['t'][i]
    assert r['Yj'][i]>0 and f(t0-.001)['Xj']<0 and f(t0+W+.001)['Xj']<0
    good=r['Yj']>0
    j,k=np.flatnonzero(good)[[0,-1]]
    a=brentq(lambda t:f(t)['Yj'],t[j-1],t[j],xtol=1e-15)
    b=brentq(lambda t:f(t)['Yj'],t[k],t[k+1],xtol=1e-15)
    dt=quad(lambda t:1/np.sqrt(f(t)['F']),a,b,epsabs=1e-14)[0]
    def derivative(t,h):
        return (-f(t+2*h)['r']+8*f(t+h)['r']-8*f(t-h)['r']+f(t-2*h)['r'])/(12*h)
    te=np.linspace(t0+.00035,t0+W-.00035,71)
    truth=(f(te)['Xj']-1)/np.sqrt(f(te)['F'])
    errs=[float(max(abs(derivative(te,h)-truth))) for h in [2e-5,1e-5,5e-6]]
    bound=float(np.exp(delta));area_ratio=(f(b)['r']/f(a)['r'])**2
    assert area_ratio>1 and area_ratio<bound and errs[-1]<2e-7
    # Evaluate full largest area increase over arbitrary ordered times within the comparator.
    ar=r['r']**2;growth=float(np.max(ar/np.minimum.accumulate(ar)))
    assert growth<=bound+1e-12
    return dict(q=q,initial=evalcore(0.,q,delta,t0,W),DOD_slack_min=float(min(r['front'])-q),
                pre=f(t0-.001),peak=f(tt),post=f(t0+W+.001),anti_interval=[a,b],
                jordan_proper_duration=float(dt),anti_area_growth=float(area_ratio),
                full_area_growth=growth,area_bound=bound,derivative_residual=errs,
                min_wald_area_derivative=float(min(2*r['R']**2*r['H'])),
                min_jordan_Z_over_F=float(min(r['ZoverF'])))
def ray(sign):
    t0=.3038; span=[.3029,.30465]
    D0=(1-3*t0)**(2/3)
    def chi(t):return .22+sign*(D0-(1-3*t)**(2/3))/2
    def values(t):
        a=(1-3*t)**(1/3);s=evalcore(t,chi(t));F=s['F']
        X=s['Xe'] if sign==1 else s['Ye']
        J=s['Xj'] if sign==1 else s['Yj']
        return s,a,float(X/a),float(np.sqrt(F)*J/a)
    b0,a0,k0,j0=values(span[0]);b1,a1,k1,j1=values(span[1])
    def focus(t):
        b,a,_,_=values(t);P=np.sqrt(3)/(1-3*t)
        return -b['R']*P*P/a
    fit=quad(focus,*span,epsabs=1e-13)[0];eps=abs(k1-k0-fit)
    assert eps<2e-13 and j0>0 and j1>0 and min(b0['front']-chi(span[0]),b1['front']-chi(span[1]))>.01
    return dict(sign=sign,interval=span,einstein=[k0,k1],jordan=[j0,j1],
      affine_einstein=quad(lambda t:values(t)[1],*span)[0],
      affine_jordan=quad(lambda t:values(t)[1]/values(t)[0]['F'],*span)[0],
      focus_integral_residual=float(eps))
if __name__=='__main__':
    initial=[init(N) for N in [1001,2001,4001,8001]]
    assert initial[-1]['independent_integral_error']<1e-10
    pulses=[pulse(q) for q in [.219,.22,.224]]
    # f(R) control: positive potential/other density leaves dot(phi)^2 <=3 H^2.
    # At F=exp(2phi/sqrt(3)), H_eff=H-dot(phi)/sqrt(3) <=0 on the contracting branch.
    rg=np.random.default_rng(2094)
    P=rg.uniform(-20,20,1000);V=rg.uniform(0.,30,1000);H=-np.sqrt((P*P+V)/3)
    z=H-P/np.sqrt(3);assert max(z)<0
    print(json.dumps(dict(initial=initial,pulses=pulses,affine_rays=[ray(-1),ray(1)],
      metric_fR_flat_control_max_H_effective=float(max(z))),indent=2))
