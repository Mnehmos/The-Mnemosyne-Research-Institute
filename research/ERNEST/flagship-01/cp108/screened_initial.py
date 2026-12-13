"""CP106, Python 3, SciPy NumPy. OPENBLAS_NUM_THREADS=1 python reproduce.py."""
import json,warnings
import numpy as np
from scipy.integrate import solve_bvp,solve_ivp,quad
from scipy.optimize import brentq,minimize_scalar
from scipy.special import expit
U=np.sqrt(3.)
def edge(z):
    c=np.clip(z,1e-14,1-1e-14)
    u=expit((1/(1-c))-(1/c))
    return u,np.where((z>0)&(z<1),u*(1-u)*(1/(1-c)**2+1/c**2),0.)
def calc(m,width,P,prev=None,tol=4e-8,eps=1e-5,outer=22):
    eq=U/2*np.log1p(1/(m*m)); Lvac=4+outer/m
    def dens(l,L):
        d,g=edge((L-l)/width)
        return 1.5*d,-1.5*g/width
    def pot(z,d):
        ph=eq*z
        e2=np.exp(-2*ph/U)
        V=3*m*m/8*np.expm1(-2*ph/U)**2
        Vp=(1.5*m*m/U)*e2**2*np.expm1(2*ph/U)
        D=d*e2**2; F=Vp-D/U
        return V,Vp,F,D
    def ode(y,d):
        r,p,z,h=y
        V,Vp,F,D=pot(z,d);q=eq*h
        return np.array([p,(1-p*p)/(2*r)-r*(q*q/2+V+D),h,F/eq-2*p*h/r])
    def fun(x,y,par):
        L=par[0]; Lcore=L-eps-width
        return np.vstack((Lcore*ode(y[:4],1.5),width*ode(y[4:8],1.5*edge(1-x)[0]),
            Lvac*ode(y[8:],0.)))
    def bc(a,b,par):
        V,Vp,F,D=pot(a[2],1.5); C=V+D
        return np.r_[a[0]-eps+C*eps**3/9,a[1]-1+C*eps**2/3,a[3]-F*eps/(3*eq),
            b[:4]-a[4:8],b[4:8]-a[8:],b[5]-P,b[10]]
    x=np.linspace(0,1,300)
    if prev is not None:
        x=np.unique(np.r_[x,prev.x]); guess=prev.sol(x); par=prev.p
    else:
        L=np.arccos(P)+width*.42; lc=eps+(L-eps-width)*x;lt=L-width+width*x
        R=np.sin(np.arccos(P))
        def gr(l,y):
            r,p=y
            return [p,(1-p*p)/(2*r)]
        g=solve_ivp(gr,[0,Lvac],[R,P],rtol=1e-10,atol=1e-12,dense_output=True).sol(Lvac*x)
        def inner(ell):
            return np.array([np.sin(ell),np.cos(ell),1-.45*np.cosh(m*ell)/np.cosh(m*L),
                             -.45*m*np.sinh(m*ell)/np.cosh(m*L)])
        guess=np.vstack([inner(lc),inner(lt),g,.55*np.exp(-m*Lvac*x),-.55*m*np.exp(-m*Lvac*x)])
        par=[L]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        sol=solve_bvp(fun,bc,x,guess,p=par,max_nodes=22000,tol=tol)
    if not sol.success:raise RuntimeError((m,width,P,sol.message,len(sol.x)))
    Y=sol.sol; L=sol.p[0]; Lcore=L-eps-width
    def J(y):return y[1]-y[0]*y[3]*eq/U
    xs=minimize_scalar(lambda x:J(Y(x)[4:8]),bounds=(0,1),
        method='bounded',options={'xatol':2e-12}).x
    def row(y,d,d0prime):
        r,p,z,h=y;q=eq*h
        V,Vp,F,D=pot(z,d); H=(1-p*p)/r**2
        ql=F-2*p*q/r
        Dl=d0prime*np.exp(-4*eq*z/U)-4*q*D/U
        Hl=2*p/r*(q*q/2+V+D-1.5*H)
        W=H+q*q-D
        # Dust velocity is initially v=0 with derivative q/sqrt(3).
        D2=-D*(2*V-D+2*q*q/3)-(Dl*q+D*F)/U
        F4=-2*W*F+(-2*Hl-4*q*ql+2*Vp*q+Dl)*q+D2/U
        grad=2*np.exp(-4*eq*z/U)*d0prime*q/3
        required=-Vp/2-(q*q+D)/U
        # q_l at t=0, gives affine null Hessian with frame factor e^(phi/sqrt(3)).
        null_e=-r*(4*q*q/3+D+ql/U)
        return dict(D=D,D0=d,D0_prime=d0prime,r=r,p=p,q=q,phi=eq*z,J=J(y),
            A4=F4,edge_term=grad,A4_without_edge=F4-grad,
            base_gate=required,affine_null_initial=null_e,
            formal_gate_time=(np.sqrt(2*required/F4) if F4<0 and required<0 else None))
    ell=L-width+width*xs
    center=row(Y(xs)[4:8],*dens(ell,L))
    vacuum=row(Y(0)[8:],0.,0.)
    check_x=np.linspace(0,1,2001)
    ys=Y(check_x)
    assert all(np.min(J(ys[i:i+4]))>= center['J']-3e-8 for i in (0,4,8))
    dp=ode(Y(xs)[4:8],dens(ell,L)[0])
    Jp=dp[1]-(dp[0]*Y(xs)[7]+Y(xs)[4]*dp[3])*eq/U
    # Global integral of scalar flux and spherical mass constraint (signed radius derivative).
    def lk(i):
        def F(x,what):
            v=Y(x)[i*4:i*4+4];r,p,z,h=v
            d=(1.5,1.5*edge(1-x)[0],0.)[i]
            V,Vp,k,D=pot(z,d)
            return r*r*(p*(D+V+(eq*h)**2/2) if what else k)*(Lcore,width,Lvac)[i]
        return np.array([quad(lambda x:F(x,k),0,1,epsabs=1e-9,limit=240)[0] for k in [0,1]])
    L1=lk(0)+lk(1)+lk(2)
    def budget(y):return np.array([y[0]**2*y[3]*eq,y[0]*(1-y[1]**2)/2])
    err=max(abs(budget(Y(1)[8:])-budget(Y(0)[:4])-L1))
    assert err<9e-7 and min(ys[0])>0 and min(ys[4])>0 and min(ys[8])>0
    o=dict(m=m,width=width,P=P,proper_boundary=L,minimum_l=ell,position_in_taper=(L-ell)/width,
          J_prime_at_min=Jp,minimum=center,vacuum_edge=vacuum,ledger_error=err,
          nodes=len(sol.x),max_residual=float(max(sol.rms_residuals)),tol=tol,eps=eps,outer=outer)
    return sol,o
def main():
    rows=[];fine=[]; ws=(.002,.006,.02,.06,.15,.35,.6)
    for m in (1.,2.,5.,12.):
        prev=None;P=0.
        for w in ws:
            if prev is None:
                for P in (.4,.18,.05,0.):prev,r=calc(m,w,P,prev)
            else:prev,r=calc(m,w,P,prev)
            def root(P):
                nonlocal prev
                prev,d=calc(m,w,P,prev)
                return d['minimum']['J']
            near=P; fnear=r['minimum']['J']; direction=-1 if fnear>0 else 1
            if abs(fnear)>1e-11:
                far=near
                for _ in range(35):
                    far+=direction*.018
                    if fnear*root(far)<=0:break
                else:raise RuntimeError('no sign change in the allowed track')
                P=brentq(root,min(near,far),max(near,far),xtol=1e-10)
            prev,r=calc(m,w,P,prev)
            rows.append(r)
            if w in (.002,.06,.6):
                _,h=calc(m,w,P,prev,tol=3e-9,outer=34,eps=7e-6)
                assert abs(h['minimum']['A4']-r['minimum']['A4'])<2e-3
                assert abs(h['minimum']['J']-r['minimum']['J'])<1e-7
                fine.append(h)
            print(m,w,*(r['minimum'][k] for k in ('A4','edge_term','base_gate','formal_gate_time')),
                  r['vacuum_edge']['A4'],r['position_in_taper'],r['minimum']['J'],flush=True)
    with open('results.json','w') as fp:json.dump(dict(rows=rows,refined=fine),fp,indent=2)
if __name__=='__main__':main()
