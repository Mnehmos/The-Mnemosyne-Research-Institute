"""Exact one-slice spherical polar constraints, torsion-free Dirac singlet comparator."""
import csv,sys
import numpy as np
from scipy.integrate import solve_ivp,simpson,quad
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre
from numpy import pi
C=1/(2*pi); mf=1.
def bump(x):
    z=np.abs(x)<1;u=x[z];h=1-u*u
    a=np.zeros_like(x);d=a.copy()
    a[z]=np.exp(1-1/h);d[z]=-2*u*a[z]/h**2
    return a,d
def rawspin(name,r,N):
    if name in ('gaussian_scalar','shell_scalar'):
        return np.zeros((4,len(r)),complex)
    if name=='analytic':
        A=.30; b=np.exp(-r*r/2)
        n=1/np.sqrt(np.sqrt(pi)/4+A*A*3*np.sqrt(pi)/8)
        return n*np.array([r*b,A*r*r*b,(1-r*r)*b,A*(2*r-r**3)*b],complex)
    x,w=roots_legendre(N)
    p=[];v=[];c=[]
    for lo,hi in ((.22,.85),(1.03,1.70)):
        pp=(x+1)*(hi-lo)/2+lo
        p.extend(pp);v.extend(w*(hi-lo)/2);c.extend(bump(x)[0])
    p,v,c=map(np.array,(p,v,c))
    E=np.sqrt(1+p*p);up=np.sqrt((E+1)/(2*E));dn=up*p/(E+1)
    if name=='prepared':
        T=(E-.125)*p*up*v*c
        c[N:]*=-np.sum(T[:N])/np.sum(T[N:])
        t=0.
    elif name in ('ordinary','ordinary_noscalar'):
        c[N:]=0.;t=-6.
    else:raise ValueError(name)
    c=c/np.sqrt(np.dot(v,c*c))
    z=r[:,None]*p
    F=np.cos(z)-np.sinc(z/pi)
    D=-np.sin(z)-np.divide(F,z,out=np.zeros_like(F),where=z!=0)
    ii=(np.abs(z)<.004);zz=z[ii];q=zz*zz
    F[ii]=q*(-1/3+q*(1/30-q/840))
    D[ii]=zz*(-2/3+q*(2/15-q/140))
    a=np.sqrt(2/pi)*v*c*np.exp(-1j*E*t)
    return np.array([np.sin(z)@(up*a),F@(dn*a),(np.cos(z)*p)@(up*a),(D*p)@(dn*a)])
def fields(name,r,N):
    z=rawspin(name,r,N)
    # C^2 far taper only; well outside the core and scalar shell.
    x=np.clip((r-48.)/10,0,1)
    w=1-10*x**3+15*x**4-6*x**5
    wp=(-30*x**2+60*x**3-30*x**4)/10
    omitted=simpson((1-w*w)*(abs(z[0])**2+abs(z[1])**2),x=r)
    g,h,gp,hp=z*w
    gp+=wp*z[0];hp+=wp*z[1]
    if name=='gaussian_scalar':
        P=np.exp(-r*r/2);S=np.zeros_like(r)
    elif name in ('ordinary','shell_scalar'):
        u=(r-8.)/2
        a,b=bump(u); P=b/(2*r);S=(b/2-a/r)/r
    else:P=np.zeros_like(r);S=P.copy()
    D=.5*(P*P+S*S)+C*np.real(h.conj()*gp-g.conj()*hp)/r**2
    Q=C*(mf*(abs(g)**2-abs(h)**2)/r**2-2*np.real(g.conj()*h)/r**3)
    J=-P*S+C*np.imag(g.conj()*gp+h.conj()*hp)/r**2
    return [g,h,gp,hp,P,S],np.array([D,Q,J]),omitted
def reconstruct(r,f,alpha,lf,fp,source,coeff):
    """Independent complex canonical equations -> tetrad stress and ADM checks."""
    u=np.sqrt(f);up=fp/(2*u); v=u; vp=lf*u+up  # coordinate coefficients divided by alpha: evaluate frame derivative directly
    g,h,gp,hp,pii,S=source
    gt=-1j*(mf*g-v*hp-(vp*.5+1/r)*h)
    ht=-1j*(v*gp+(vp*.5-1/r)*g-mf*h)
    c=C*u/r**2
    D,Q,J0=coeff
    Rho=-c*np.imag(g.conj()*gt+h.conj()*ht)+.5*f*(pii*pii+S*S)
    Press=c*u*np.real(h.conj()*gp-g.conj()*hp)+.5*f*(pii*pii+S*S)
    Js=.5*c*(np.real(g.conj()*ht-h.conj()*gt)+u*np.imag(g.conj()*gp+h.conj()*hp))-f*pii*S
    return np.max(abs(Rho-f*D-u*Q)),np.max(abs(Press-f*D)),np.max(abs(Js-f*J0))
class Model:
    def __init__(self,name,N,dr):
        self.name=name
        self.r=np.linspace(1e-4,60.,int(np.ceil(60/dr))+1)
        self.fs,cf,self.taper=fields(name,self.r,N)
        self.C=CubicSpline(self.r,cf,axis=1)
    def run(self,G,rtol,step):
        r=self.r; cf=self.C(r); D0,Q0,_=self.C(r[0])
        d0=8*pi*G*(D0+Q0)*r[0]**2/3
        def fun(t,y):
            f=y[0];u=np.sqrt(max(f,0.));D,Q,_=self.C(t)
            return np.array([(1-f)/t-8*pi*G*t*(f*D+u*Q),((1-f)/(2*t))/max(f,1e-19)+4*pi*G*t*D])
        yy=solve_ivp(fun,(r[0],r[-1]),[1-d0,0],rtol=rtol,atol=rtol/40,max_step=step,method='DOP853',t_eval=r)
        assert yy.success and np.min(yy.y[0])>0
        f,L=yy.y
        log_alpha=L-L[-1]+.5*np.log(f[-1]);alpha=np.exp(log_alpha)
        def independent(t,y):
            D,Q,_=self.C(t);u=np.sqrt(max(1-2*y[0]/t,0))
            return [4*pi*G*t*t*(u*u*D+u*Q)]
        zz=solve_ivp(independent,(r[0],r[-1]),[d0*r[0]/2],rtol=rtol,atol=rtol/40,max_step=step,method='DOP853',t_eval=r)
        assert zz.success
        mu=zz.y[0];f2=1-2*mu/r
        D,Q,J=cf;u=np.sqrt(f);rho=f*D+u*Q;j=f*J
        kn=f*(2*D+2*abs(J))+u*Q
        d=np.maximum(0,-D);lo=np.divide(Q,2*(d-abs(J)),out=np.full_like(Q,np.inf),where=d>2*abs(J))
        hi=np.divide(Q,d,out=np.full_like(Q,-np.inf),where=d>0)
        direct=(rho>=0)&(kn<0)
        logic=(d>2*abs(J))&(Q>0)&(u>lo)&(u<=hi)
        assert np.array_equal(direct,logic)
        fp=(1-f)/r-8*pi*G*r*rho
        lp=(1-f)/(2*r*f)+4*pi*G*r*D
        RR=reconstruct(r,f,alpha,lp,fp,self.fs,cf)
        assert max(RR)<1e-10
        m=r*(1-f)/2
        kd=4*pi*G*r*j/u # K^r_r from momentum/flux
        at=-4*pi*G*r*j/f
        mt=-4*pi*G*r*r*u*j
        md=at*r*u**3
        resid=np.max(abs(mt-md))
        speed_prime=np.max(abs((lp*u+fp/(2*u))-((1-f)/(r*u)-4*pi*G*r*Q)))
        # Exterior metric is vacuum from r>=58 except for negligible analytic Gaussian tail.
        v=r>=58
        vac=np.max(abs(m[v]-m[-1]));lapse=np.max(abs(alpha[v]-np.sqrt(f[v])))
        Lbar=8*pi*G*np.max(r*r*np.maximum(D,0))
        Nbar=8*pi*G*np.max(r*r*np.maximum(Q,0))
        fl=(2/(np.sqrt(Nbar*Nbar+4*(1+Lbar))+Nbar))**2
        assert min(f)>=fl-2e-5
        ind=np.argmin(f);ii=(r>=.05)&(r<=2.)
        rn=ii&(rho>=1e-4)
        first_negative_radius=float(r[np.argmax(ii&direct)]) if np.any(ii&direct) else -1.
        return [G,min(f),r[ind],log_alpha[0],mu[-1],np.max(abs(f-f2)),vac,lapse,*RR,resid,speed_prime,min(rho),min(rho[ii]),
                min(kn[ii]),min(kn[rn]) if rn.any() else np.nan, int(np.sum(ii&direct)),first_negative_radius,
                int(np.sum((r<=12)&(rho<-1e-7))),fl,self.taper,float(np.max(abs(kd)))]
def scalar_exact():
    M=Model('gaussian_scalar',80,.02)
    r=M.r
    def ex(rr,eta):
        return quad(lambda s: np.exp(eta*(np.exp(-rr*rr)-np.exp(-s*s))),0,rr,
                      epsabs=4e-13,points=[max(0.,rr-1),max(0.,rr-.1),rr],limit=200)[0]/rr
    ret=[]
    for eta in (0.,.5,2.,20.,100.,1000.):
        G=eta/(2*pi)
        arg=np.r_[.03,.2,.6,.99,1.1,1.4,2.,4.,8.]
        ref=np.array([ex(x,eta) for x in arg])
        fun=lambda t,f:(1-f)/t-4*pi*G*t*np.exp(-t*t)*f
        y=solve_ivp(fun,(1e-4,60),[1-4*pi*G*1e-8/3],dense_output=True,method='DOP853',rtol=1e-10,atol=1e-13,max_step=.04)
        assert y.success
        fd=y.sol(r)[0];floor=1/(1+2*eta/np.e)
        assert np.max(abs(y.sol(arg)[0]-ref))<5e-8 and min(fd)+1e-8>=floor
        ret.append([eta,min(fd),r[fd.argmin()],floor,np.max(abs(y.sol(arg)[0]-ref))])
    return ret
def physical_comparator():
    # Time-symmetric scalar φ=constant, physical Π_n=1 inside r<=1.
    # The first zero is a marginal maximum of areal radius; no f<0 part represents this spatial chart.
    out=[]
    for G in (.05,.15,.25,.5,1.):
        rh=.5;k=8*pi*G*rh/3
        x=1/np.sqrt(k)
        ymin=1-k
        if x<=1:
            s=np.array([.9,.99,.999])*x
            pi_can=1/np.sqrt(1-k*s*s)
            vals=list(pi_can)
        else:vals=[np.nan]*3
        out.append([G,x,int(x<=1),ymin,*vals])
    return out
H='G min_f r_min_f central_log_alpha M_adm_geometrized m_vs_f_error vacuum_mass vacuum_lapse rho_Hilbert P_Hilbert J_Hilbert momentum_residual vprime_over_alpha_residual min_rho min_core_rho min_core_max_null min_positive_core_max_null n_core_admitted first_admitted_r n_inner_rho_negative sampled_barrier taper_norm_sq max_abs_Kr'.split()
if __name__=='__main__':
    mode=sys.argv[1] if len(sys.argv)>1 else 'scan'
    if mode=='controls':
        for f,h,d in [('scalar_exact.csv','eta min_f r_min_f exact_barrier error'.split(),scalar_exact()),('physical_comparator.csv','G first_marginal_radius inside_unit_core diagnostic_f_at_unit_radius Pi_can_90pct Pi_can_99pct Pi_can_999pct'.split(),physical_comparator())]:
            with open(f,'w',newline='') as s: w=csv.writer(s);w.writerow(h);w.writerows(d)
    else:
        N,dr,rtol,step=(100,.025,1e-9,.09) if mode=='scan' else (180,.009,2e-11,.045)
        names=['ordinary','ordinary_noscalar','prepared','analytic','shell_scalar']
        with open(mode+'.csv','w',newline='') as f:
            w=csv.writer(f);w.writerow(['profile','N','dr','tol',*H])
            for n in names:
                M=Model(n,N,dr)
                for G in (0.,.05,.2,1.,3.,10.,30.,100.):
                    if mode!='scan' and G not in (0.,.2,3.,30.,100.):continue
                    a=[n,N,dr,rtol,*M.run(G,rtol,step)];w.writerow(a);f.flush();print(a,flush=True)
