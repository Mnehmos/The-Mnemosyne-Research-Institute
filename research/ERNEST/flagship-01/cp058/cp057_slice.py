"""Horizon-permitting spherical scalar initial slices; no time evolution."""
import csv,sys
import numpy as np
from numpy import pi
from scipy.integrate import solve_ivp,simpson,cumulative_simpson
from scipy.optimize import brentq,minimize_scalar
from scipy.interpolate import CubicSpline
G=1.
def bump(r):
    r=np.asarray(r); out=np.zeros_like(r,dtype=float)
    m=abs(r)<1; x=r[m]
    out[m]=np.exp(1-1/(1-x*x))
    return out
def fields(r,A,xi):
    p=A*bump(r)
    s=xi*r*p
    return .5*(p*p+s*s),-p*s,p,s
def geometry(theta1,theta2,R):
    # product helper, used to check the mass identity independently
    return 1+theta1*theta2*R*R/4
class Data:
    def __init__(self,A,xi,tol=2e-11,step=.018,r0=1e-5):
        self.A,self.xi,self.r0=A,xi,r0
        c=4*pi*G*A*A/3
        # q=v^2=h²r². A^2/2 is the physical central density.
        self.y=solve_ivp(self.rhs,(r0,1),[c*r0*r0],method='DOP853',rtol=tol,atol=tol/50,max_step=step,dense_output=True)
        assert self.y.success
        self.M=.5*self.y.y[0,-1]
        self.taper0=max(1.15,2*self.M+.25)
        self.taper1=self.taper0+1.1
        self.tol=tol;self.step=step
    def rhs(self,r,y):
        den,j,*_=fields(r,self.A,self.xi)
        vel=np.sqrt(max(y[0],0.))
        return [8*pi*G*r*(den-vel*j)-y[0]/r]
    def h_independent(self):
        A,xi,r0=self.A,self.xi,self.r0
        def rhs(r,y):
            rho,J,*_=fields(r,A,xi)
            h=y[0]
            return [(4*pi*G*rho/h-1.5*h)/r-4*pi*G*J]
        y=solve_ivp(rhs,(r0,1),[np.sqrt(4*pi*G*A*A/3)],method='DOP853',rtol=self.tol,atol=self.tol/50,max_step=self.step,dense_output=True)
        assert y.success
        return y.sol
    @staticmethod
    def w(r,a,b):
        x=(r-a)/(b-a)
        w=np.ones_like(x);w[x>=1]=0.;d=np.zeros_like(x);j=(x>0)&(x<1);z=x[j]
        p=np.exp(-1/(1-z));q=np.exp(-1/z); w[j]=p/(p+q)
        d[j]=-w[j]*(1-w[j])*(1/z**2+1/(1-z)**2)/(b-a)
        return w,d
    def qinside(self,r):
        return self.y.sol(np.asarray(r))[0]
    def interior_peak(self):
        rr=np.linspace(self.r0,1,321); q=self.qinside(rr); j=int(np.argmax(q));assert 0<j<len(rr)-1
        t=minimize_scalar(lambda s:-self.qinside(s),bounds=(rr[j-1],rr[j+1]),method="bounded",options={'xatol':2e-13})
        return float(t.x),float(-t.fun)
    def eval(self,r):
        r=np.asarray(r); cut=(r<=1)
        den,J,p,g=fields(r,self.A,self.xi)
        # Vacuum retains the same Misner-Sharp mass while S and h are changed.
        w,wp=self.w(r,self.taper0,self.taper1)
        v=w*np.sqrt(2*self.M/r)
        vp=np.sqrt(2*self.M/r)*(wp-w/(2*r))
        S=np.sqrt(np.where(cut,1.,1-2*self.M/r+v*v))
        # In the interior numerical exterior extrapolation could imply negative radicand;
        # overwrite it in all interior entries before evaluating (piecewise geometry).
        if np.any(cut):
            q=self.qinside(r[cut]); v[cut]=np.sqrt(q)
            vp[cut]=(8*pi*G*r[cut]*(den[cut]-v[cut]*J[cut])-q/r[cut])/(2*v[cut])
        S[cut]=1.
        Sp=(self.M/r**2+v*vp)/S;Sp[cut]=0.
        h=v/r;hp=vp/r-v/r**2
        k=h+r*hp+4*pi*G*r*J/S
        thp=2*(S-v)/r;thm=2*(-S-v)/r
        mu=r*(1-S*S+v*v)/2
        return np.array([v,vp,S,Sp,h,hp,k,den,J,p,g,thp,thm,mu])
    def horizons(self,rmax):
        rr=np.unique(np.r_[np.linspace(.001,1.,1000),self.interior_peak()[0],np.linspace(1,rmax,400)])
        z=self.eval(rr)[11]
        return [brentq(lambda r: self.eval(np.array([r]))[11,0],a,b,xtol=2e-14)
                for a,b,x,y in zip(rr[:-1],rr[1:],z[:-1],z[1:]) if x*y<0]
def critical(xi,tol,step,r0):
    fun=lambda A:Data(A,xi,tol,step,r0).interior_peak()[1]-1.
    A=brentq(fun,.15,5.,xtol=9e-13)
    d=Data(A,xi,tol,step,r0)
    r,c=d.interior_peak()
    return A,r,c
def check_geometry(D,n=5201):
    r=np.unique(np.r_[np.linspace(.002,D.taper1+.7,n),.15,1,D.taper0,D.taper1])
    v,vp,S,Sp,h,hp,k,den,J,p,g,plus,minus,m=D.eval(r)
    A=D.h_independent()
    q=r<=1
    d0=np.max(abs(A(r[q])[0]-h[q]))
    # Independent derivative stencil; excludes the very first/last radial samples.
    hpD=CubicSpline(r,h)(r,1)*S
    SpD=CubicSpline(r,S)(r,1)*S
    mpD=CubicSpline(r,m)(r,1)*S
    I=(r>.025)&(r<r[-1]-.03)
    ham=(1-S*S)/(2*r)+r*(k*h+h*h/2-4*pi*G*den)
    mom=S*(k-h)/r-4*pi*G*J
    msrc=4*pi*G*r*r*(S*den-v*J)
    assert np.min(den-abs(J))>-1e-12
    assert np.max(abs((p+g)**2-(2*den-2*J)))<1e-12
    a=r>=D.taper1
    ev=np.max(abs(m[a]-D.M))
    ev2=np.max(abs(k[a])+abs(h[a]))
    return [d0,np.max(abs(SpD[I]-ham[I])),np.max(abs(hpD[I]-mom[I])),np.max(abs(mpD[I]-msrc[I])),
            np.max(abs(geometry(plus,minus,r)-2*m/r)),ev,ev2,float(np.min(S)),float(np.min((p+g)**2)),
            float(np.min((p-g)**2))]
def checks_known():
    res=[]
    l=np.linspace(.002,2.2,2501)
    for n in ['Minkowski','contracting FLRW','expanding FLRW','ingoing PG vacuum']:
        if n=='Minkowski':
            R=l;S=np.ones_like(l);S_p=np.zeros_like(l);h=0*l;k=h;hp=h;rho=h;J=h
        elif 'FLRW' in n:
            kap=.85;R=np.sin(np.sqrt(kap)*l)/np.sqrt(kap);S=np.cos(np.sqrt(kap)*l);S_p=-kap*R
            h=np.ones_like(l)*(.38 if n=='contracting FLRW' else -.38);k=h;hp=0*l
            rho=3*(kap+h*h)/(8*pi*G);J=0*l
        else:
            R=l+.1;S=np.ones_like(l);S_p=0*l;M=.34;h=np.sqrt(2*M/R**3);k=-h/2;hp=-1.5*h/R;rho=0*l;J=0*l
        mu=R*(1-S*S+(h*R)**2)/2
        ph=2*(-h+S/R);m=2*(-h-S/R)
        Hr=S_p-((1-S*S)/(2*R)+R*(k*h+h*h/2-4*pi*G*rho))
        Mr=hp-((S/R)*(k-h)-4*pi*G*J)
        er=max(np.max(abs(Hr)),np.max(abs(Mr)))
        ex=np.max(abs(geometry(ph,m,R)-2*mu/R))
        res.append([n,er,ex,float(np.max(2*mu/R)),int(np.sum((ph<0)&(m<0))),int(np.sum((ph>0)&(m>0)))])
    return res
def run():
    pf=['xi','tol','step','r0','Acritical','Rcritical','v2critical','ADMmass','rho','J','Kplus','thetaPlus_l','nThetaPlus_at_critical','kminusThetaPlus_at_critical']
    with open('critical.csv','w',newline='') as c,open('family.csv','w',newline='') as f:
        w=csv.writer(c);w.writerow(pf); z=csv.writer(f)
        z.writerow('xi ratio A max_v2 r_at_max ADMmass first_zero second_zero inner_slope outer_slope proper_h_error ham_fd mom_fd mass_fd theta_identity vac_ADM outside_K S_min min_NEC_plus min_NEC_minus'.split())
        for xi in (0.,.4,.8):
            for tol,step,r0 in [(2e-9,.04,2e-5),(2e-11,.018,1e-5),(3e-13,.008,5e-6)]:
                A,r,q=critical(xi,tol,step,r0);D=Data(A,xi,tol,step,r0)
                den,J,p,g=fields(r,A,xi);KP=(p+g)**2
                a=1/r**2-8*pi*G*(den-J)
                w.writerow([xi,tol,step,r0,A,r,q,D.M,den,J,KP,a,-4*pi*G*KP-1/r**2,-2/r**2]);c.flush()
            for factor in (.8,.98,.9999,1.0001,1.02,1.3):
                D=Data(A*factor,xi);x,y=D.interior_peak(); roots=D.horizons(D.taper1+1)
                ex=lambda s:1/s**2-8*pi*G*(fields(s,D.A,xi)[0]-fields(s,D.A,xi)[1])
                a,b=(roots+[np.nan,np.nan])[:2]
                xrow=[xi,factor,D.A,y,x,D.M,a,b,ex(a),ex(b),*check_geometry(D)]
                assert bool(roots)==(factor>1.)
                z.writerow(xrow);f.flush();print(xrow,flush=True)
    with open('known.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('profile constraint_error theta_identity max_2m_over_R sampled_future_trapped sampled_past_trapped'.split());w.writerows(checks_known())
if __name__=='__main__':run()
