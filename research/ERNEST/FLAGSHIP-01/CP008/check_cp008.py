"""Solve equilibrium and first condensate threshold; NumPy and SciPy."""
import csv, math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar

def tov(w,pc,fine=True):
    # Dimensionless p = physical p/rho_s, length unit (4*pi*rho_s)^(-1/2).
    rho=1+pc/w
    eps=1e-6
    def rhs(r,X):
        m,p,nu=X
        d=1+p/w
        g=(m+r**3*p)/(r*(r-2*m))
        return r*r*d,-(d+p)*g,g
    def surface(r,X): return X[1]
    surface.terminal=True
    surface.direction=-1
    dnu=(rho/3+pc)*eps**2/2
    s=solve_ivp(rhs,(eps,10),(rho*eps**3/3,pc-(rho+pc)*dnu,dnu),
                events=surface,dense_output=True,method='DOP853',
                rtol=2e-11 if fine else 2e-8,atol=1e-13 if fine else 1e-10,
                max_step=.015 if fine else .06)
    assert len(s.t_events[0])==1
    a=s.t[-1]; M,_,nua=s.y[:,-1]
    assert 2*M<a
    return a,M,s,nua

def mode(w,pc,fine):
    a,M,s,nua=tov(w,pc,fine)
    C=2*M/a
    def geometry(x):
        r=a*x; m,p,nu=s.sol(max(r,1e-6))
        D=1+p/w
        if r<1e-6: m=D*r**3/3
        f=1-2*m/r if r else 1.
        N=math.sqrt(1-C)*math.exp(nu-nua)
        # R*a^2 and positive conformal contribution*a^2.
        R=2*a*a*(D-3*p)
        W=2*a*a*(m/r**3-D/3) if r else 0.
        return f,N,R,W
    h0=geometry(0)[1]
    q=(1-C)+C/math.log1p(-C)
    def shoot(B):
        def rhs(x,Y):
            f,N,R,W=geometry(x)
            z=math.sqrt(f)
            return Y[1]/(N*z), N/z*(W-B*R*R)*Y[0]
        S=solve_ivp(rhs,(0,1),(0,h0),dense_output=True,method='DOP853',
                    rtol=3e-10 if fine else 1e-7,atol=3e-12 if fine else 1e-9,
                    max_step=.025 if fine else .06)
        return S.y[1,-1]-q*S.y[0,-1], S
    lo,hi=0.,.0001
    assert shoot(lo)[0]>0
    # monotone quadratic-form comparison + nodeless check selects first threshold
    while shoot(hi)[0]>0:
        lo,hi=hi,hi*1.18
        assert hi<1e6
    B=brentq(lambda B:shoot(B)[0],lo,hi,xtol=1e-11)
    res,S=shoot(B)
    assert min(S.sol(np.linspace(.0001,1,601))[0])>0 and abs(res)<1e-8
    Rmax=max(abs(geometry(x)[2]) for x in (0,1))
    return a,M,C,B,Rmax,res

rows=[]
for w in [1/3,1.]:
    ps=np.geomspace(.02,8,80)
    ms=[tov(w,p,True)[1] for p in ps]
    i=int(np.argmax(ms))
    opt=minimize_scalar(lambda p:-tov(w,p,True)[1],bounds=(ps[i-1],ps[i+1]),
                        method='bounded',options={'xatol':1e-7})
    pturn=opt.x
    if w==1:
        print("peak",pturn,flush=True)
        assert abs(pturn-2.034)<.007
        a,M,_,_=tov(w,pturn)
        assert abs(2*M/a-.708)<.002
    for frac in [.08,.24,.45,.68,.86,.98]:
        pc=pturn*frac
        a,M,C,B,Rmax,res=mode(w,pc,True)
        a0,M0,C0,B0,_,_=mode(w,pc,False)
        rel=max(abs(B/B0-1),abs(C/C0-1))
        assert rel<1e-5 and tov(w,pc*1.0001)[1]>M
        for y in [.01,1e-4,1e-6]:
            gamma=(y**-2-1)/(24*abs(math.log(y*y)))
            uv=math.sqrt(gamma/B)
            ir=y*uv/2
            rows.append((w,pturn,frac,pc,C,B,y,uv,ir,Rmax/uv**2,Rmax/ir**2,rel,res))
with Path(__file__).with_name('cp008_results.csv').open('w',newline='') as f:
    q=csv.writer(f);q.writerow(['w','central_pressure_turn','fraction_of_turn','central_pressure',
        'C','Bcrit','y','Lambda_a_max','mPsi_a_max','R_over_Lambda2','R_over_mPsi2',
        'coarse_fine_relative_max','fine_shoot_residual']);q.writerows(rows)
for row in rows[::3]:
    print(' '.join(f'{x:.10g}' for x in row))
