#!/usr/bin/env python3
import json
import math
import numpy as np
from scipy.linalg import eigvalsh
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
pi=np.pi
Delta=6.
Vc=2*pi*pi

def basis(lam):
    om=np.hypot(Delta,2*lam)
    th=.5*np.arctan2(2*lam,Delta)
    g=np.array([np.cos(th),np.sin(th)])
    h=np.array([-np.sin(th),np.cos(th)])
    e0=-2*lam**2/(om+Delta)
    P=np.array([[-e0,-lam],[-lam,Delta-e0]])
    return P,g,h,om

def obs(lam,p):
    P,g,h,om=basis(lam)
    u,v=g@p,h@p
    f=abs(v)**2
    E=om*f
    W=4*lam/om*f-2*Delta/om*np.real(u.conjugate()*v)
    return E,W,f,4*E/3+2*lam*W/3,2*(E+lam*W)

def exact_thresholds(lam):
    z=lam/Delta
    a=z/(1+6*z*z); b=2*z/(1+8*z*z)
    def p(x):return x*x/(1+x*x)
    # Analytic maxima for sign-gated population, with constructive phase.
    w=[p(a),p(b)]
    _,gg,hh,om=basis(lam)
    zeros=[obs(lam,math.sqrt(1-k)*gg+math.sqrt(k)*hh)[slot] for slot,k in zip((3,4),w)]
    assert np.max(np.abs(zeros))<1e-13
    Dmax=4*lam*lam/Delta
    T=om+8*lam*lam/om; B=2*lam*Delta/om
    credit=2*B*B/(np.hypot(T,2*B)+T)
    zeta=lam*3*pi/8
    turn=27*pi/(16*zeta)
    return dict(lam=lam,zeta=zeta,Omega=om,p_max_nec=w[0],p_max_sec=w[1],closed_turn_density_times_a4V=turn,
                any_support_defocus_credit_upper=Dmax,exact_credit_for_dust=credit,
                fraction_upper=Dmax/turn)

def prescribe(lf,li,duration,tol):
    # conformal time varied by hand; after ramp a stays fixed.
    def l(t):
        u=np.clip(t/duration,0.,1.)
        return li+(lf-li)*u**3*(10.-15.*u+6.*u*u)
    P,g,h,om=basis(li)
    def rhs(t,p):return -1j*(basis(l(t))[0]@p)
    T=duration+2*pi/basis(lf)[-1]
    sol=solve_ivp(rhs,(0.,T),g.astype(complex),rtol=tol,atol=tol/10,dense_output=True,method="DOP853",
                  max_step=min(duration/12,.008))
    nodes=np.linspace(0,T,1501)
    dd=np.array([obs(l(t),u) for t,u in zip(nodes,sol.sol(nodes).T)])
    th=lambda x:.5*np.arctan2(2*x,Delta)
    onset_idx=np.where(dd[:,3]<-1e-12)[0]
    return dict(duration=duration,lam_i=li,lam_f=lf,
                pmax=np.max(dd[:,2]),monotone_p_cap=np.sin(th(lf)-th(li))**2,
                min_nec=np.min(dd[:,3]),sec_min=np.min(dd[:,4]),
                onset=float(nodes[onset_idx[0]]) if len(onset_idx) else None,
                history=np.c_[nodes,dd[:,2:]].tolist())

def dust(zeta,af,tol):
    # Units a_i=1. Positive pressureless support fixes the closed constraint at release.
    Gn=4*zeta/9
    lamf=lambda a:6*Gn/(pi*a*a)
    Pd=3*Vc/(8*pi*Gn)
    P,g,h,om=basis(lamf(1.))
    v0=np.array([1.,0.,*g,0.,0.])
    def rhs(t,y):
        a,v=y[:2]
        p=y[2:4]+1j*y[4:6]
        lam=lamf(a)
        E,W,*_=obs(lam,p)
        dp=-1j*(basis(lam)[0]@p)/a
        acc=-(4*pi*Gn/(3*Vc))*(Pd/a**2+2*(E+lam*W)/a**3)
        return np.array([v,acc,*dp.real,*dp.imag])
    def ev(t,y):return y[0]-af
    ev.terminal=True
    sol=solve_ivp(rhs,(0.,3.),v0,events=ev,rtol=tol,atol=tol/25,dense_output=True,method="DOP853",max_step=.014)
    t0=sol.t_events[0][0]
    ts=np.linspace(0,t0,1001)
    arr=[]
    for t,y in zip(ts,sol.sol(ts).T):
        a,v=y[:2]; p=y[2:4]+1j*y[4:6]
        lam=lamf(a); E,W,f,n,s=obs(lam,p)
        con=v*v+1-(8*pi*Gn/(3*Vc))*(Pd/a+E/a**2)
        arr.append([t,a,v,f,n,s,con,np.vdot(p,p).real])
    ds=np.array(arr)
    return dict(zeta0=zeta,af=af,time=t0,actual_max_p=np.max(ds[:,3]),block_NEC_min=np.min(ds[:,4]),
                block_SEC_min=np.min(ds[:,5]),max_con=np.max(abs(ds[:,6])),max_state_norm_err=np.max(abs(ds[:,7]-1)),
                history=arr)

if __name__=='__main__':
    lf=8/(3*pi)*.01
    q=[prescribe(lf,lf/2,T,2e-12) for T in [.02,.1,.3,1.,3.]]
    for a in q: assert a['pmax']<=a['monotone_p_cap']+1e-12
    d=[dust(z,.5,2e-12) for z in [.001,.003,.01]]
    for a in d:assert a['max_con']<1e-10 and a['max_state_norm_err']<1e-10
    ref=dust(.01,.5,1.1e-13)
    turn=d[-1]["time"]
    assert abs(ref["time"]-turn)<1e-8
    min_z=brentq(lambda z:np.hypot(6,16*z/(3*pi))-27*pi/(16*z),.4,2.)
    print(json.dumps(dict(thresholds=[exact_thresholds(8/(3*pi)*z) for z in [.001,.01,.05,.1]],
                          block_alone_min_zeta=min_z,ramp=q,dust=d,turn_holdout_error=abs(ref["time"]-turn)),indent=2))
