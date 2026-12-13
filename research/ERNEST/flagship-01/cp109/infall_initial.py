"""Nonzero-infall screened and equilibrium-tracking scalar constraint solve."""
import numpy as np
from scipy.integrate import solve_bvp
from screened_initial import calc,edge
rt=np.sqrt(3.)
def solve(l,m,w,P,hubble):
    assert hubble>0
    sol,o=calc(m,w,P,None,tol=8e-10,eps=1e-6,outer=34)
    eps=o['eps'];Lvac=4+34/m
    eq=rt/2*np.log1p(1/m**2)
    vel_width=.65
    def state(y,d,v,vl):
        r,p,z,h=y; f=z*eq;q=h*eq
        ef=np.exp(-2*f/rt);D=d*ef**2
        V=3*m*m/8*np.expm1(-2*f/rt)**2
        Vp=1.5*m*m/rt*ef**2*np.expm1(2*f/rt)
        K=rt/2*(2*d/(3*m*m))/(1+2*d/(3*m*m))
        W0=v+r*vl/p
        denom=1-rt*K+K*r*q/p
        Pi=-K*(W0+2*v)/denom
        W=W0+r*Pi*q/p
        U=r*v
        H=(1+U*U-p*p)/r**2
        return V,Vp,D,Pi,W,U,H
    def ode(y,d,v,vl):
        r,p,z,h=y; f=z*eq;q=h*eq
        V,Vp,D,Pi,W,U,H=state(y,d,v,vl)
        return np.array([p,W*U+r*(H/2-D-(q*q+Pi*Pi)/2-V),h,
            (Vp-D/rt+(W+2*v)*Pi-2*p*q/r)/eq])
    def rhs(x,y,pa,H0):
        L=pa[0];Lcore=L-eps-w
        b,g=edge((Lvac*x)/vel_width);d=1.5*edge(1-x)[0]
        return np.vstack((Lcore*ode(y[:4],1.5,-H0,0.),w*ode(y[4:8],d,-H0,0.),
            Lvac*ode(y[8:],0.,-H0*(1-b),H0*g/vel_width)))
    def bc(a,b,pa,H0):
        V,Vp,D,Pi,W,U,H=state(a[:4],1.5,-H0,0)
        # At regular center p=1-O(l²); H = 2*(D+Pi²/2+V)/3 + O(l²).
        C=D+Pi**2/2+V;F=Vp-D/rt-3*H0*Pi
        Fp=H0**2*1.5-C # p'=(H0² - p_curvature contribution ...) => series below.
        return np.r_[a[0]-eps-(H0*H0/6-C/9)*eps**3,
          a[1]-1-(H0*H0/2-C/3)*eps**2,a[3]-F*eps/(3*eq),
          b[:4]-a[4:8],b[4:8]-a[8:],b[5]-P,b[10]]
    for H0 in np.linspace(0,hubble,5)[1:]:
        x=sol.x
        sol=solve_bvp(lambda x,y,p:rhs(x,y,p,H0),lambda a,b,p:bc(a,b,p,H0),
            x,sol.sol(x),p=sol.p,tol=9e-10,max_nodes=20000)
        if not sol.success:raise RuntimeError((H0,sol.message))
    L=sol.p[0];Lcore=L-w
    y=np.zeros((4,len(l)));i=l<Lcore;j=(l>=Lcore)&(l<L);k=l>=L
    y[:,i]=sol.sol((l[i]-eps)/(Lcore-eps))[:4]
    y[:,j]=sol.sol((l[j]-Lcore)/w)[4:8]
    y[:,k]=sol.sol((l[k]-L)/Lvac)[8:]
    r,p,z,h=y;f=z*eq;q=h*eq;d=1.5*edge((L-l)/w)[0]
    b,g=edge((l-L)/vel_width)
    V,Vp,D,Pi,W,U,H=state(y,d,-hubble*(1-b),hubble*g/vel_width)
    # Precondition the cancellation-sensitive regular even mass aspect at the center.
    sel=(l>.008)&(l<min(Lcore*.30,.08))
    H[l<.008]=np.polynomial.polynomial.polyval(l[l<.008]**2,np.polynomial.polynomial.polyfit(l[sel]**2,H[sel],4))
    assert min(p)>0 and min(p-r*q/rt)>0
    return np.array([r,U,p,1+0*l,W-Pi/rt,f,Pi,q,H]),D,L
