"""Self-consistent homogeneous isotropic particle HF. No vacuum or antiparticles."""
import json
from math import pi
import numpy as np
from scipy.optimize import root,minimize
from scipy.integrate import quad
from scipy.special import roots_legendre

class Gas:
    def __init__(self,f,m,g):
        self.f=f;self.m=np.array(m);self.g=g;self.N=len(m)
        self.A=g*(np.eye(self.N)+2*np.ones((self.N,self.N)))
        self.Ainv=np.linalg.inv(self.A)
        x,w=roots_legendre(f.shape[-1])
        self.p=(1+x)/2;self.w=w*self.p**2/(4*pi*pi)
        self.h=np.array([1,-1])[:,None]
    def calc(self,x,scale):
        N=self.N
        p=self.p*scale;w=self.w*scale**3
        s=self.f*w
        r=x[:N,None,None];B=x[N:,None,None]
        off=self.h*p-B
        eps=np.hypot(r,off)
        agg=lambda y:np.sum(y*s,axis=(1,2))
        sigma=agg(r/eps);A0=agg(off/eps);n=np.sum(s,axis=(1,2))
        e=agg(eps);k=agg(p)
        sigM=agg(off**2/eps**3);sigB=agg(r*off/eps**3);AB=agg(-r**2/eps**3)
        a=np.r_[sigma+(x[:N]-self.m)/(2*self.g),-A0+self.Ainv@x[N:]]
        H=np.block([[np.diag(sigM+1/(2*self.g)), np.diag(sigB)],
                    [np.diag(sigB),np.diag(-AB)+self.Ainv]])
        value=e.sum()+sum((x[:N]-self.m)**2)/(4*self.g)+x[N:]@self.Ainv@x[N:]/2
        return value,a,H,(p,off,eps,s,agg,sigma,A0,n,e,k)
    def solve(self,scale=1,start=None):
        if start is None:start=np.r_[self.m,np.zeros(self.N)]
        f=lambda x:self.calc(x,scale)[1]
        jac=lambda x:self.calc(x,scale)[2]
        rt=root(f,start,jac=jac,tol=2e-12)
        x=rt.x
        if np.max(abs(f(x)))>4e-11:
            opt=minimize(lambda x:self.calc(x,scale)[0],start,jac=f,hess=jac,method='trust-exact',options={'gtol':1e-11})
            x=root(f,opt.x,jac=jac,tol=2e-12).x
        assert np.max(abs(f(x)))<6.e-11
        _,res,H,raw=self.calc(x,scale);p,o,eps,w,agg,sig,d,n,e,k=raw
        N=self.N;gg=self.g;B=x[N:]
        C=d.sum()**2+np.sum(sig**2+(n**2+d**2)/2)
        bare=agg((p*self.h*o+self.m[:,None,None]*x[:N,None,None])/eps).sum()
        rho=bare-gg*C
        P=agg(p*self.h*o/eps).sum()/3-gg*C
        E=eps-gg*n[:,None,None]
        ep=agg(E)
        eplusmin=E[self.f>1e-13].min()
        mu1=rho+P;mu3=rho+3*P
        hn=ep.sum()+ (np.sum(agg(o*o/eps))+B@d)/3
        hs=2*ep.sum()-self.m@sig
        eerr=abs(rho-(ep.sum()+gg*C))
        hres=max(abs(mu1-hn),abs(mu3-hs),eerr)
        assert hres<1.e-8
        assert np.min(x[:N])>=0 and np.max(x[:N]-self.m)<1e-10
        assert eplusmin < 0 or mu1>=-1e-12
        return x,dict(rho=float(rho),P=float(P),rho_plus_P=float(mu1),rho_plus_3P=float(mu3),
                       min_full_energy=float(eplusmin),hres=float(hres),C=float(C),
                       gap_res=float(np.max(abs(res))),mu_charged=float(d.sum()),
                       jac_lower=float(np.linalg.eigvalsh(H)[0]))
def random_cases():
    rng=np.random.default_rng(67016)
    lim={}
    pressure=[]
    secs=[]
    maxgap=0;errors=0.
    counts={'checked':0,'all_E_nonnegative':0,'weak_SEC_checked':0,'weak_NEC_checked':0}
    for k in range(260):
        N=int(rng.integers(1,6));f=rng.random((N,2,46))**2
        mm=10**rng.uniform(-1.25,0.6,size=N);zeta=10**rng.uniform(-2,1.5)
        g=1.5*pi*zeta/N
        model=Gas(f,mm,g)
        x,a=model.solve()
        counts['checked']+=1; counts['all_E_nonnegative']+=int(a['min_full_energy']>=0)
        errors=max(errors,a['hres']);maxgap=max(maxgap,a['gap_res'])
        if zeta <=3*pi/(2*(2+3/N)):
            counts['weak_SEC_checked']+=1
            assert a['rho_plus_3P']>=-2e-12
        if zeta<=3*pi/(2*(2+7/(4*N))):
            counts['weak_NEC_checked']+=1
            assert a['rho_plus_P']>=-2e-12
        if k<40:
            d=1.e-5
            u=model.solve(np.exp(d),x)[1]['rho']
            w=model.solve(np.exp(-d),x)[1]['rho']
            pressure.append(abs((u-w)/(6*d)-a['rho']-a['P']))
        if k in (0,49,129,250):secs.append(dict(N=N,zeta=zeta,**a))
        if k<12:
            # fixed helicity-balanced occupations cannot generate an axial root.
            y,b=Gas(np.repeat(f[:,0:1,:],2,axis=1),mm,g).solve()
            assert max(abs(y[N:]))<1e-10
    assert max(pressure)<2e-8
    return dict(**counts,max_stress_identity_error=errors,max_gap_residual=maxgap,
                max_pressure_scale_derivative_error=max(pressure),balanced_checked=12,rows=secs)
def fermi(r,nu):
    # units M=1, positive dressed mass. Fill both helicities below p_F=r.
    n=r**3/(3*pi*pi);g=nu/n
    Q=lambda F:quad(lambda p:p*p*F(p,np.hypot(1,p)),0,r,epsabs=1e-14)[0]/(pi*pi)
    sig=Q(lambda p,E:1/E);e=Q(lambda p,E:E);vir=Q(lambda p,E:p*p/E)
    m=1+2*g*sig
    rho=e+g*(sig**2-n*n/2)
    P=vir/3-g*(sig**2+n*n/2)
    deps=dmu=r*r/(3*n*np.hypot(1,r))-g
    chi=Q(lambda p,E:p*p/E**3)
    dmu-=2*g/(1+r*r)/(1+2*g*chi)
    return dict(pF_over_dressed_mass=r,vector_shift_over_dressed_mass=nu,zeta_at_min_cut=2*pi*nu/r,zeta_with_5pct_cut_slack=2*pi*nu/r*1.05**2,
                bare_mass=m,rho=rho,P=P,NEC=rho+P,SEC=rho+3*P,full_energy_min=1-nu,
                inverse_compressibility_slope_times_n=n*dmu,slope_upper_times_n=n*deps)
def counterexamples():
    sec=fermi(1,.9)
    assert sec['full_energy_min']>0 and sec['NEC']>0 and sec['SEC']<0 and sec['inverse_compressibility_slope_times_n']<0
    # Reduced epsilon-positive massless filling, but complete frequencies negative.
    n=1/(3*pi*pi);nu=1.2
    return dict(positive_frequency_SEC_negative=sec,
        reduced_branch_only_NEC_negative=dict(zeta=2*pi*nu,NEC_per_n=1-nu,rho_per_n=.75-nu/2,
                       full_energy_ceiling=1-nu),activity='exact formula; no inference that every fixed-N state with negative complete frequency is impossible')

if __name__=='__main__':
    print(json.dumps(dict(random=random_cases(),contrasts=counterexamples()),indent=2))
