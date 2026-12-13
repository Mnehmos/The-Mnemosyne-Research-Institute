"""CP105. Python 3 with numpy/scipy. No external data. OPENBLAS_NUM_THREADS=1 python reproduce.py."""
import json, warnings
import numpy as np
from scipy.integrate import solve_bvp, solve_ivp, quad
from scipy.optimize import brentq
rt=np.sqrt(3.)
def calc(m,P,prev=None,tol=2e-8,eps=2e-5,outer=21):
    Eq=rt/2*np.log1p(1/m**2)
    S=3/2
    Lout=4+outer/m
    def pot(z,d):
        phi=Eq*z
        E=np.exp(-2*phi/rt)
        V=3*m*m/8*np.expm1(-2*phi/rt)**2
        F=E**2/rt*(1.5*m*m*np.expm1(2*phi/rt)-d)
        return V,F
    def ode(y,d):
        r,p,z,h=y
        V,F=pot(z,d)
        q=Eq*h
        E=d*np.exp(-4*Eq*z/rt)+V+q*q/2
        return np.array([p,(1-p*p)/(2*r)-r*E,h,F/Eq-2*p*h/r])
    def fun(t,y,h):
        L=h[0]
        return np.vstack(((L-eps)*ode(y[:4],S), Lout*ode(y[4:],0)))
    def bc(a,b,h):
        z=a[2]
        V,F=pot(z,S)
        E=V+S*np.exp(-4*Eq*z/rt)
        return np.r_[a[0]-eps+E*eps**3/9,a[1]-1+E*eps**2/3,a[3]-F*eps/(3*Eq), b[:4]-a[4:],b[1]-P,b[6]]
    x=np.linspace(0,1,300)
    if prev is not None:
        ini=prev.sol(x)
        h=prev.p
    else:
        L=np.arccos(P)
        s=eps+(L-eps)*x
        R=np.sin(L)
        def grav(l,g):
            r,p=g
            return [p,(1-p*p)/(2*r)]
        e=solve_ivp(grav,[0,Lout],[R,P],rtol=1e-10,atol=1e-12,dense_output=True).sol(Lout*x)
        z=1-.45*(np.cosh(m*s)/np.cosh(m*L))
        v=-.45*m*np.sinh(m*s)/np.cosh(m*L)
        zz=.55*np.exp(-m*x*Lout)
        ini=np.vstack([np.sin(s),np.cos(s),z,v,e,zz,-m*zz])
        h=[L]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        sol=solve_bvp(fun,bc,x,ini,p=h,tol=tol,max_nodes=12000)
    if not sol.success: raise RuntimeError((m,P,sol.message,len(sol.x)))
    Y=sol.sol
    L=sol.p[0]
    r,p,z,h=Y(1)[:4]
    q=Eq*h
    # Jordan optical slope in each matter/vacuum piece.
    jj=lambda y:y[1]-y[0]*y[3]*Eq/rt
    vv=Y(np.linspace(0,1,2201))
    j=np.concatenate((jj(vv[:4]),jj(vv[4:])))
    je=Y(1)[4:]
    M=lambda y:y[0]*(1-y[1]**2)/2
    A=lambda y: y[0]**2*y[3]*Eq
    def integ(i,kind):
        d=(S,0)[i]
        l=((L-eps),Lout)[i]
        def f(x):
            v=Y(x)[4*i:4*i+4]; r,p,z,h=v
            V,F=pot(z,d)
            return r*r*(p*(d*np.exp(-4*Eq*z/rt)+V+(Eq*h)**2/2) if kind=='mass' else F)*l
        return quad(f,0,1,epsabs=1e-10,epsrel=1e-9,limit=200)[0]
    mismatch=max(abs(M(Y(1)[4:])-M(Y(0)[:4])-sum(integ(i,'mass') for i in (0,1))),
                 abs(A(Y(1)[4:])-A(Y(0)[:4])-sum(integ(i,'flux') for i in (0,1))))
    assert mismatch<4e-7 and np.min(vv[0])>0 and np.min(vv[4])>0
    Vout,F=pot(z,0)
    metric_acc=(p*p-1)/(2*r)-r*(q*q/2-Vout)
    focus=[]
    for d in (S,0):
        dy=ode(Y(1)[:4],d)
        jp=dy[1]-(p*q+r*dy[3]*Eq)/rt
        focus.append(np.exp(Eq*z/rt)*(metric_acc+jp))
        D=d*np.exp(-4*Eq*z/rt)
        if abs(jj(Y(1)[:4]))<1e-7:
            check=-np.exp(Eq*z/rt)*r*(2*q*q/3+F/rt+2*D/3)
            assert abs(focus[-1]-check)<1e-7 and focus[-1]<0
    curvature_j=3*m*m*np.expm1(2*Eq*z/rt)
    Rtt=np.exp(Eq*z/rt)*((p*p-1)/(2*r)-r*(q*q/2-Vout))
    inner_max=outer_min=None
    if P < -1e-10:
        ia=brentq(lambda u:Y(u)[1],0,1)
        ea=brentq(lambda u:Y(u)[5],0,1)
        inner_max=Y(ia)[0]; outer_min=Y(ea)[4]
        assert inner_max>=r>=outer_min
        assert inner_max<=1+1/m**2+1e-8
    if abs(P)<1e-10: assert jj(Y(1)[:4])>0
    if abs(jj(Y(1)[:4]))<1e-7: assert Rtt<0

    item=dict(m=m,P=P,L=L,r_b=r,phi_b=z*Eq,q_b=q,j_b=jj(Y(1)[:4]),
              min_j_sampled=np.min(j),max_q_sampled=Eq*max(vv[3].max(),vv[7].max()),
              ADM_proxy=M(je),r_far=je[0],phi_far=z*0+je[2]*Eq,
              inner_pprime=ode(Y(1)[:4],S)[1],outer_pprime=ode(Y(0)[4:],0)[1],
              R_J_b=curvature_j,Jordan_proper_time_acceleration=Rtt,Jordan_null_Hessian_in=focus[0],Jordan_null_Hessian_out=focus[1],EF_first_rmax=inner_max,EF_first_rmin=outer_min,ledger_error=mismatch,tol=tol,center_eps=eps,outer=outer,
              nodes=int(len(sol.x)),max_collocation_residual=max(sol.rms_residuals))
    return sol,item

def run():
    out=[]; comp=[]
    init={}
    for m in (12,5,2,1,.75,.5,.3):
        prev=init.get(.75) if m==.5 else None
        for P in (.4,.2,.08,.02,0):
            prev,d=calc(m,P,prev)
            if P==.4: init[m]=prev
            out.append(d)
        for pp in (-.5,-1.25):
            P=pp*out[-1 if pp==-.5 else -2]['j_b']
            prev,d=calc(m,P,prev)
            out.append(d)
        prior=prev
        def fn(P):
            nonlocal prior
            prior,d=calc(m,P,prior)
            return d['j_b']
        pcrit=brentq(fn,out[-1]['P'],out[-2]['P'],xtol=1e-11)
        prior,d=calc(m,pcrit,prior)
        out.append(d)
        print('base and formal Jordan marginal',m,out[-4],d,flush=True)
        for P in (0,pcrit):
            _,e=calc(m,P,prior,tol=4e-10,eps=5e-6,outer=31)
            comp.append(e)
            d0=next(q for q in out if q['m']==m and q['P']==P)
            assert abs(e['j_b']-d0['j_b'])<2e-7 and abs(e['ADM_proxy']-d0['ADM_proxy'])<2e-7
    with open('results.json','w') as f: json.dump(dict(branches=out,refinement=comp),f,indent=2)
if __name__=='__main__': run()
