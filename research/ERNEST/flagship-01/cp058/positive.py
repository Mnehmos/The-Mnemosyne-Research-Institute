"""Reconstruct the two compact controls after discarding their free negative-energy branch."""
import csv,numpy as np
from numpy import pi
from scipy.special import roots_legendre
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
from mixed import Matter,bump,C
def grid(pmax,d):
    x,w=roots_legendre(7)
    n=int(np.ceil(pmax/d));h=pmax/n
    p=((np.arange(n)[:,None]+.5)+x[None,:]/2)*h
    return p.ravel(),np.tile(w*h/2,n)
def solve(name,pmax,dp,R,dr):
    a=Matter(name,260,.006);eta=a.eta
    x,w=roots_legendre(440);r0=(x+1)/4;w=w/4
    g=a.norm*r0*bump(2*r0);h=eta*r0*g
    p,wp=grid(pmax,dp)
    zz=p[:,None]*r0; pref=np.sqrt(2/pi)
    ag=pref*np.sin(zz)@(w*g)
    ah=pref*(np.cos(zz)-np.sinc(zz/pi))@(w*h)
    E=np.hypot(1,p);u=np.sqrt((E+1)/(2*E));d=p*u/(E+1)
    c=u*ag+d*ah;n=wp@(c*c);c=c/np.sqrt(n)
    rr=np.linspace(1e-5,R,int(np.ceil(R/dr))+1)
    allg=[];allh=[];Dg=[];Dh=[]
    for r in np.array_split(rr,24):
        z=r[:,None]*p; sn=np.sin(z);co=np.cos(z);hf=co-np.sinc(z/pi)
        hd=-sn-hf/z
        ii=abs(z)<.004; zz=z[ii]
        hf[ii]=-zz**2/3+zz**4/30
        hd[ii]=-2*zz/3+2*zz**3/15
        allg.append(pref*sn@(u*c*wp));allh.append(pref*hf@(d*c*wp))
        Dg.append(pref*co@(p*u*c*wp));Dh.append(pref*hd@(p*d*c*wp))
    g,h,gp,hp=map(np.concatenate,[allg,allh,Dg,Dh])
    x=np.clip((rr-(R-2))/1.6,0,1)
    w=1-10*x**3+15*x**4-6*x**5
    wp=(-30*x**2+60*x**3-30*x**4)/1.6
    before=np.trapezoid(g*g+h*h,rr)
    G,H=g*w,h*w;Gp=gp*w+g*wp;Hp=hp*w+h*wp
    weight=np.trapezoid(G*G+H*H,rr)
    P=C*(H*Gp-G*Hp)/rr**2
    rho=P+C*((G*G-H*H)/rr**2-2*G*H/rr**3)
    # Positive branch and compact outer taper are separate qualifications.
    mu=cumulative_simpson(4*pi*rr**2*rho,x=rr,initial=0.)
    q=2*mu/rr
    m=np.argmax(q);assert 0<m<len(q)-1
    qq=CubicSpline(rr,q)
    z=minimize_scalar(lambda r:-qq(r),bounds=(rr[m-1],rr[m+1]),method='bounded',options={'xatol':1e-12})
    wcrit=1/(-z.fun); r=z.x
    den=float(CubicSpline(rr,rho)(r)*wcrit);pr=float(CubicSpline(rr,P)(r)*wcrit)
    return [name,pmax,dp,R,dr,n,before,weight,mu[-1],rho.min(),q.min(),r,wcrit,den,pr,den+pr,4*pi*r*r*(den-pr),-1/r**2-8*pi*pr]
if __name__=='__main__':
 with open('positive.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow('profile pmax panel R grid norm_positive_before_rescale captured_norm taper_norm total_flat_mass density_min q_min Rcritical lambda_critical density_at_critical pressure_at_critical Kplus ratio normal_theta'.split())
    for n in ('analytic030','analytic032'):
        for cfg in [(80,.36,10,.015),(140,.22,14,.009),(200,.16,18,.006)]:
            d=solve(n,*cfg);w.writerow(d);f.flush();print(d,flush=True)
