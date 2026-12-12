"""Independent center, amplitude shooting, exterior taper, and pressure audit."""
import sys,json
import numpy as np
from scipy.optimize import brentq,minimize_scalar
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp
from audit import factory

def cstep(x):
    if x<=0:return 0.
    if x>=1:return 1.
    a=np.exp(-1/x);b=np.exp(-1/(1-x))
    return a/(a+b)
def taper(r,a,b):return 1-cstep((r-a)/(b-a))
def bump(r,m,w):
    x=(r-m)/w
    return np.exp(2*(1-1/(1-x*x))) if abs(x)<1 else 0.
def chk(data,N,m):
    R=data['R'];mode=data['mode']; f,norm=factory(data,N)
    d0,j0,_,_=f(R);gap=1-d0[0]+j0[0]
    r1=20.;eps=1e-5
    cut_a,cut_b=(17.,20.) if R==6 else (10.7,11.8)
    x=np.linspace(0,r1,m+1)
    den,j,_,_=f(x)
    fac=np.array([taper(r,cut_a,cut_b)**2 for r in x])
    dd=CubicSpline(x,den*fac);jj=CubicSpline(x,j*fac)
    a0=f(eps)[0][0]
    def orbit(lam,scalarfactor=1):
      def func(r,u):
        scalar=(gap*bump(r,R,.25)+float(data['A'])*bump(r,R-1.15,.6))*scalarfactor if mode=='mixed' else 0.
        return [lam*(dd(r)-np.sqrt(max(u[0]/r,0))*jj(r))+scalar]
      sol=solve_ivp(func,(eps,r1),[lam*a0*eps/3],method='DOP853',rtol=3e-12,atol=5e-14,max_step=.012,
                   dense_output=True)
      assert sol.success
      rs=np.linspace(eps,r1,10001);us=sol.sol(rs)[0];q=us/rs
      loc=(q[1:-1]>q[:-2])&(q[1:-1]>q[2:])
      bounds=np.where(loc)[0]+1
      ext=[(q[0],eps),(q[-1],r1)]
      for k in bounds:
        z=minimize_scalar(lambda r:-sol.sol(r)[0]/r,bounds=(rs[k-1],rs[k+1]),method='bounded',options={'xatol':1e-12})
        ext.append((-z.fun,z.x))
      peak,rp=max(ext)
      return sol,rs,q,peak,rp,ext
    if mode=='pure':
        H=lambda a:orbit(a)[3]-1
        hlo,hhi=H(.998),H(1.002)
        assert hlo<0<hhi
        lam=brentq(H,.998,1.002,xtol=2e-12)
    else:
        lam=1.;hlo=hhi=np.nan
    sol,rs,q,peak,rp,ext=orbit(lam)
    dn,jn,g,h=[a[0] for a in f(rp)]
    dt=lam*dn+(gap*bump(rp,R,.25)+float(data['A'])*bump(rp,R-1.15,.6) if mode=='mixed' else 0)
    jt=lam*jn
    z=lam*(abs(g)**2-abs(h)**2-2*np.real(np.conj(g)*h)/rp)
    p=dt-2*z
    dp=(dd(rp+.00005)-jj(rp+.00005)-dd(rp-.00005)+jj(rp-.00005))/.0001
    if mode=='mixed':
        scalar=lambda r:gap*bump(r,R,.25)+float(data['A'])*bump(r,R-1.15,.6)
        dp+=(scalar(rp+.00005)-scalar(rp-.00005))/.0001
    v=np.sqrt(max(peak,0))
    mass=sol.sol(r1)[0]/2
    rr=np.linspace(.05,cut_a-.1,2001)
    q2=sol.sol(rr)[0]/rr
    h2=np.sqrt(q2)/rr
    # Verify a spherical Hamiltonian residual from independent centered h derivative.
    dq=(lam*dd(rr)-np.sqrt(q2)*lam*jj(rr)-q2)/rr if mode=='pure' else np.full_like(rr,np.nan)
    dr=.00002
    hp=(np.sqrt(sol.sol(rr+dr)[0]/(rr+dr))/(rr+dr)-np.sqrt(sol.sol(rr-dr)[0]/(rr-dr))/(rr-dr))/(2*dr)
    kp=h2+rr*hp+lam*jj(rr)/(2*rr)
    # 0 = R(kh+h^2/2 - 4 pi G rho) on flat slice.
    residual=rr*(kp*h2+h2**2/2-lam*dd(rr)/(2*rr**2))
    off=(abs(rs-rp)>=.05)
    check=dict(R=R,mode=mode,N=N,mesh=m,amplitude_sq=lam,H=float(norm.real*lam),nominal_H=data['L']*R,
        actual_cap_margin=float(data['L']*rp-norm.real*lam),q_minus_bracket=hlo if mode=='pure' else None,q_plus_bracket=hhi if mode=='pure' else None,peak=peak,
        peak_r=rp,q_other_top=max((Q for Q,r in ext if abs(r-rp)>.05),default=0),q_max_away_005=float(max(q[off])),
        density_untapered_min_norm=float(min(den[1:]/x[1:]**2)),density_tapered_min_norm=float(min((den[1:]*fac[1:])/x[1:]**2)),q_min=float(min(q)),
        d_minus_j=dt-jt,z=z,j=jt,p=p,qpp=lam*dp/rp if mode=='pure' else dp/rp,
        ntheta_plus=2*(z-1)/rp**2,theta_minus=-2*(v+1)/rp,
        null_out_8piGR2=dt+p-2*jt,null_in_8piGR2=dt+p+2*jt,mass_at_taper=mass,q_end=q[-1],
        taper=[cut_a,cut_b],S_sq_min_vacuum_lower=1-2*mass/cut_b,ham_res_sample=float(np.max(abs(residual))) if mode=='pure' else None)
    return check

if __name__=='__main__':
    for p in sys.argv[1:]:
        data=json.load(open(p))
        for N,m in [(220,6000),(380,12000)]:
            print(json.dumps(chk(data,N,m)),flush=True)
