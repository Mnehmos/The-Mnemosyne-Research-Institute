"""Infinitesimal centred constraint propagation and algebraic signs."""
import csv,numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from constraints import Model,C,mf
from numpy import pi
def coefficients(r,g,h,gp,hp,P,S):
   D=.5*(P*P+S*S)+C*np.real(h.conj()*gp-g.conj()*hp)/r**2
   Q=C*(mf*(abs(g)**2-abs(h)**2)/r**2-2*np.real(g.conj()*h)/r**3)
   J=-P*S+C*np.imag(g.conj()*gp+h.conj()*hp)/r**2
   return D,Q,J
def run(name,G,dr,delta):
    M=Model(name,160,dr);r=M.r
    g,h,gp,hp,P,S=M.fs
    D,Q,J=coefficients(r,g,h,gp,hp,P,S)
    def mass(d,q,lapse=False):
        Dp=CubicSpline(r,d);Qp=CubicSpline(r,q)
        def ode(x,y):
            f=1-2*y[0]/x
            if f<0: raise ValueError(f)
            a=4*pi*G*x*x*(f*Dp(x)+np.sqrt(f)*Qp(x))
            return [a,y[0]/(x*x*f)+4*pi*G*x*Dp(x)] if lapse else [a]
        y=solve_ivp(ode,(r[0],r[-1]),[4*pi*G*(d[0]+q[0])*r[0]**3/3,0.] if lapse else [4*pi*G*(d[0]+q[0])*r[0]**3/3],
                    method='DOP853',t_eval=r,max_step=.07,rtol=3e-12,atol=3e-14)
        assert y.success
        return y.y
    mu,l=mass(D,Q,True)
    f=1-2*mu/r;u=np.sqrt(f);al=np.exp(l-l[-1]+.5*np.log(f[-1]));v=al*u
    vp=al*((1-f)/(r*u)-4*pi*G*r*Q)
    gt=-1j*(al*mf*g-v*hp-(vp/2+al/r)*h)
    ht=-1j*(v*gp+(vp/2-al/r)*g-al*mf*h)
    gpt=CubicSpline(r,gt)(r,1);hpt=CubicSpline(r,ht)(r,1)
    # Compute the spatial derivatives independently with cubic spline differentiation.
    St=CubicSpline(r,v*P)(r,1)
    Pt=CubicSpline(r,r*r*v*S)(r,1)/r**2
    def pert(dt):
        d,q,j=coefficients(r,g+dt*gt,h+dt*ht,gp+dt*gpt,hp+dt*hpt,P+dt*Pt,S+dt*St)
        return mass(d,q)[0]
    md=(pert(delta)-pert(-delta))/(2*delta)
    Dt=P*Pt+S*St+C*np.real(ht.conj()*gp+h.conj()*gpt-gt.conj()*hp-g.conj()*hpt)/r**2
    Qt=C*(2*mf*np.real(g.conj()*gt-h.conj()*ht)/r**2-2*np.real(gt.conj()*h+g.conj()*ht)/r**3)
    F,Ds,Qs,DtS,QtS=[CubicSpline(r,d) for d in (f,D,Q,Dt,Qt)]
    def tangent(x,z):
        ff=F(x);u0=np.sqrt(ff)
        return [4*pi*G*x*x*(ff*DtS(x)+u0*QtS(x)-(2*Ds(x)+Qs(x)/u0)*z[0]/x)]
    j=solve_ivp(tangent,(r[0],r[-1]),[4*pi*G*r[0]**3/3*(Dt[0]+Qt[0])],method='DOP853',
        rtol=1e-10,atol=3e-13,max_step=.055,t_eval=r)
    assert j.success
    ref=-4*pi*G*r*r*v*f*J
    good=(r>.15)&(r<18)
    er=np.max(abs(md[good]-ref[good])); mx=np.max(abs(ref[good]))
    et=np.max(abs(j.y[0,good]-ref[good]))
    return [name,G,dr,delta,er,mx,er/(1e-14+mx),et,et/(1e-14+mx)]
def logic():
    rng=np.random.default_rng(56)
    D,Q,J=(rng.normal(size=(3,100000)))
    u=np.exp(rng.uniform(-8,1,100000));d=-D;j=abs(J)
    direct=(u*u*D+u*Q>=0)&(u*u*(2*D+2*j)+u*Q<0)
    expected=(d>2*j)&(Q>0)&(2*u*(d-j)>Q)&(u*d<=Q)
    assert np.array_equal(direct,expected)
    # Even when initially negative, sufficiently lower u defeats it at fixed profiles.
    ul=np.minimum(u,.25*Q/np.where(d>0,d,1))
    assert np.all(((ul*ul*(2*D+2*j)+ul*Q)>=0)[direct])
    print('100,000 local controls; gate passes',int(np.sum(direct)))
if __name__=='__main__':
    logic()
    with open('flux_control.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('profile G dr trial_dt abs_flux_residual max_flux scale_relative tangent_abs tangent_relative'.split())
        for name,G in [('ordinary',.05),('ordinary',1.),('ordinary',3.),('prepared',.2),('shell_scalar',3.)]:
            for h,dt in [(.025,2e-4),(.011,1e-4)]:
                row=run(name,G,h,dt);w.writerow(row);f.flush();print(row,flush=True)
