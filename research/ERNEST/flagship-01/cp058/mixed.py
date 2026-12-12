"""Exact spherical flat-interior initial constraints with both scalar and Dirac singlet."""
import csv,sys
import numpy as np
from numpy import pi
from scipy.integrate import solve_ivp,simpson
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq,minimize_scalar
from scipy.signal import find_peaks
from scipy.special import roots_legendre
from cp056_seed import fields as seed_fields
from cp057_slice import bump,Data as Vac
C=1/(2*pi);G=1.
class Matter:
    def __init__(self,name,N,grid):
        self.name=name
        if name.startswith('analytic'):
            self.eta=float(name[-3:])/100.
            self.end=.5
            x,w=roots_legendre(N)
            r=.25*(x+1)
            self.norm=(.25*(w@(r*r*bump(2*r)**2*(1+self.eta**2*r*r))))**(-.5)
            self.taper=0.
        else:
            self.end=58.
            r=np.unique(np.r_[np.linspace(1e-5,1,max(200,int(1/grid))),np.linspace(1,60,int(60/grid))])
            _,c,self.taper=seed_fields(name,r,N)
            self.S=CubicSpline(r,c,axis=1)
    def stress(self,r):
        r=np.asarray(r)
        if self.name.startswith('analytic'):
            r2=r*r
            base=C*(self.norm*bump(2*r))**2
            return base*(1-3*self.eta-self.eta**2*r2),-self.eta*base,0.*base
        dd,qq,jj=self.S(np.clip(r,1e-5,self.end))
        z=(r<self.end)
        return (dd+qq)*z,dd*z,jj*z
def scalar(r,strength,W,xi=.8):
    u=r/W;p=strength/W*bump(u);f=xi*u*p
    return .5*(p*p+f*f),-p*f,p,f
class Slice:
    def __init__(self,sp,lam,W,A,tol,step):
        self.sp,self.lam,self.W,self.A=sp,lam,W,A
        self.r0=1e-5;self.end=max(sp.end,W)
        self.tol=tol;self.step=step
        den,j,_=self.diagnostics(self.r0)
        self.y=solve_ivp(self.rhs,(self.r0,self.end),[8*pi*den*self.r0**2/3],method='DOP853',rtol=tol,atol=tol/70,max_step=step,dense_output=True)
        assert self.y.success
        self.M=self.end*self.y.y[0,-1]/2
        self.w0=max(self.end+.1,2*self.M+.15);self.w1=self.w0+1.
    def diagnostics(self,r):
        D,P,J=self.sp.stress(r);s,j,_,_=scalar(r,self.A,self.W)
        return self.lam*D+s,self.lam*J+j,self.lam*P+s
    def rhs(self,r,y):
        rho,J,P=self.diagnostics(r)
        return [(8*pi*r*r*(rho-np.sqrt(max(y[0],0))*J)-y[0])/r]
    def peak(self):
        r=np.unique(np.r_[np.linspace(self.r0,min(self.end,1.),401),np.linspace(min(self.end,1.),min(self.end,8.),240),np.linspace(min(self.end,8.),self.end,230)])
        z=self.y.sol(r)[0]
        ix=np.unique(np.r_[find_peaks(z)[0],0,len(r)-1])
        best=(-1,0.)
        for i in ix:
            if i in (0,len(r)-1):q=float(z[i]);rad=r[i]
            else:
                p=minimize_scalar(lambda s:-self.y.sol(s)[0],bounds=(r[i-1],r[i+1]),method='bounded',options={'xatol':1e-12})
                q=-p.fun;rad=p.x
            if q>best[0]:best=(float(q),float(rad))
        return best
    def check(self):
        # Independent angular extrinsic h equation.
        rho=self.diagnostics(self.r0)[0]
        def hrhs(r,y):
            rho,J,_=self.diagnostics(r);h=y[0]
            return [(4*pi*rho/h-1.5*h)/r-4*pi*J]
        zz=solve_ivp(hrhs,(self.r0,self.end),[np.sqrt(8*pi*rho/3)],method='DOP853',rtol=self.tol,atol=self.tol/70,max_step=self.step,dense_output=True)
        assert zz.success
        r=np.unique(np.r_[np.linspace(self.r0,min(2.,self.end),900),np.linspace(min(2.,self.end),self.end,1050)])
        q=self.y.sol(r)[0]; den,J,P=self.diagnostics(r)
        # Smooth standard ADM exterior; test both proper constraints after joining.
        ext=np.linspace(self.end,self.w1+.5,550)
        w,wp=Vac.w(ext,self.w0,self.w1)
        v=w*np.sqrt(2*self.M/ext)
        vp=np.sqrt(2*self.M/ext)*(wp-w/(2*ext))
        h=v/ext; hp=vp/ext-v/ext**2
        S=np.sqrt(1-2*self.M/ext+v*v); k=h+ext*hp
        Sp=(self.M/ext**2+v*vp)/S
        ex=np.max(abs(S*Sp-(1-S*S)/(2*ext)-ext*(k*h+h*h/2)))
        adm=np.max(abs(ext*(1-S*S+v*v)/2-self.M))
        return float(np.min(q)),float(np.min(den)),float(np.min(den+P+2*abs(J))),float(np.max(abs(zz.sol(r)[0]*r-np.sqrt(q)))),float(ex),float(adm)
def threshold(name,lam,W,N,grid,tol,step):
    M=Matter(name,N,grid)
    c=Slice(M,lam,W,0.,tol,step); q,b=c.peak()
    if q>=1.:
        return [name,lam,W,N,grid,'spinor_already_trapped',0.,b,q,c.M,*[np.nan]*14,M.taper]
    m=lambda A:Slice(M,lam,W,A,tol,step)
    high=1.2
    while m(high).peak()[0]<1:high*=1.5
    A=brentq(lambda a:m(a).peak()[0]-1.,0.,high,xtol=2e-11)
    D=m(A);q,r=D.peak();rho,J,P=D.diagnostics(r)
    Kp=rho+P-2*J;Km=rho+P+2*J
    d,p,j=M.stress(r);Z=4*pi*r*r*lam*(d-p);sigma=1/(8*pi*r*r)
    ths=1/r**2-8*pi*(rho-J); dnormal=-1/r**2-8*pi*(P-J)
    low=m(A*(1-1e-4)).peak()[0]; hi=m(A*(1+1e-4)).peak()[0]
    assert low < 1 < hi
    assert abs(4*pi*r*r*Kp-(1-Z)) < 2e-5
    return [name,lam,W,N,grid,'threshold',A,r,q,D.M,rho,J,P,Kp,Km,Z,ths,dnormal,low,hi,*D.check(),M.taper]
if __name__=='__main__':
    mode=sys.argv[1] if len(sys.argv)>1 else 'scan'
    fields='profile lambda scalar_width N grid status scalar_strength Rcritical q_critical ADM rho J Pr Kplus Kminus contrast_ratio spatial_theta_slope n_theta_plus sub_q super_q q_min density_min min_max_null h_mismatch vacuum_residual ADM_match taper_omitted'.split()
    cfg=[]
    if mode=='scan':
        for name in ['ordinary','prepared','analytic030','analytic032']:
            lam=(.1,.5,1.,3.,10.) if not name.startswith('analytic') else (.1,.25,.5,1.,2.,4.)
            for w in [.26,1.]:
                cfg.extend((name,a,w) for a in lam)
        N,grid,tol,step=106,.024,2e-9,.28
    else:
        N,grid,tol,step=180,.010,3e-12,.08
        with open('scan.csv') as f:
            d=list(csv.DictReader(f))
        for name in ['ordinary','prepared','analytic030','analytic032']:
            for W in [.26,1.]:
                k=[x for x in d if x['profile']==name and float(x['scalar_width'])==W and x['status']=='threshold']
                if k:
                    k.sort(key=lambda z:float(z['Kplus'])); s=k[:2]
                    if any(float(z['Kplus'])<0 for z in k):
                        s+= [z for z in k if float(z['Kplus'])<0 and z not in s]
                    cfg.extend((name,float(x['lambda']),W) for x in s)
    with open(mode+'.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(fields)
        for name,a,W in cfg:
            row=threshold(name,a,W,N,grid,tol,step)
            if len(row)!=len(fields):
                # No tangent threshold to report where the spinor-alone initial slice is already trapped.
                row=row[:10]+[np.nan]*(len(fields)-11)+[row[-1]]
            w.writerow(row);f.flush();print(row,flush=True)
