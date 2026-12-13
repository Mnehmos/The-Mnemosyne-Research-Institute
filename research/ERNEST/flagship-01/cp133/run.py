import json
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline, CubicHermiteSpline, BPoly
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import expit
G=.01;R=50.;q=1/(8*np.pi*G*R*R);gamma=8*np.pi*G
f=np.load('slice_input.npz');fullr=f['radius'];table=f['stress']
def smooth(u):
    u=np.asarray(u); x=np.clip(u,1e-5,1-1e-5)
    y=expit(1/(1-x)-1/x)
    x1=1/(1-x)**2+1/x**2
    x2=2/(1-x)**3-2/x**3
    a=y*(1-y)
    return y,a*x1,a*(x2+(1-2*y)*x1*x1)
def train(step):
    rho,pr,j=[CubicSpline(fullr[::step],v) for v in table[::step].T]
    pt=lambda r:(rho(r)-pr(r))/2
    reserve=q-rho(R)-j(R)
    def core(r):
        a=(r/42)**2
        return np.where(a<1,np.exp(1-1/np.maximum(1e-12,1-a)),0.)
    def edge(r):return reserve*np.exp(-((r-R)/.25)**2)*smooth((r-35)/5)[0]
    eps=.005
    def fill(a,start,end,y):
        def rhs(r,y):
            C=max(0.,y[0]/r)
            return [gamma*r*r*(rho(r)+edge(r)+a*q*core(r)+np.sqrt(C)*j(r))]
        z=solve_ivp(rhs,(start,end),[y],rtol=3e-11,atol=2e-12,max_step=.12,dense_output=True,method="DOP853")
        assert z.success
        return z
    init=lambda a: gamma/3*(rho(0)+a*q)*eps**3
    amp=brentq(lambda a:fill(a,eps,R,init(a)).y[0,-1]-R,3,7,xtol=2e-13)
    c1=fill(amp,eps,R,init(amp));c2=fill(amp,R,150,R)
    def jets(r):
        r=np.atleast_1d(r)
        C=np.where(r<=R,c1.sol(np.minimum(r,R))[0],c2.sol(np.maximum(r,R))[0])/r
        U=np.sqrt(C)
        den=lambda rr:rho(rr)+edge(rr)+amp*q*core(rr)
        Uprime=gamma*r*(den(r)+U*j(r))/(2*U)-U/(2*r)
        coreprime=core(r)*(-2*r/42**2)/np.maximum(1e-12,1-(r/42)**2)**2
        x=(r-R)/.25
        edgeprime=-2*x/.25*edge(r)+reserve*np.exp(-x*x)*smooth((r-35)/5)[1]/5
        denprime=rho(r,1)+edgeprime+amp*q*coreprime
        Upp=gamma/2*((den(r)+r*denprime)/U-r*den(r)*Uprime/U**2+j(r)+r*j(r,1))-Uprime/(2*r)+U/(2*r*r)
        Lt=-gamma*r*j(r)/2
        Ltprime=-gamma*(j(r)+r*j(r,1))/2
        Kr=-Lt-Uprime
        a=-C/(2*r)-gamma*r*pr(r)/2 # nU
        aprime=-U*Uprime/r+C/(2*r*r)-gamma*(pr(r)+r*pr(r,1))/2
        nKr=Kr**2-(Kr*U-a)/r+gamma*pt(r)
        Ut=a-U*Uprime
        elltt=-nKr-2*U*Ltprime-aprime+Uprime**2
        return U,Ut,Lt,elltt,Uprime,Upp,aprime-Uprime**2-U*Upp,Ltprime
    rr=np.linspace(35,75,1281 if step==1 else 641)
    a,b,c,d,ar,arr,br,cr=jets(rr)
    us=BPoly.from_derivatives(rr,np.stack([a,ar,arr],axis=1).tolist())
    ut=CubicHermiteSpline(rr,b,br)
    l1=CubicHermiteSpline(rr,c,cr)
    l2=CubicSpline(rr,d)
    if step==1:
        np.savez_compressed('jet_profiles.npz',radius=rr,U=a,Ut=b,Lt=c,logLtt=d,
                            Ur=ar,Urr=arr,Utr=br,Ltr=cr)

    def geom(t,r,T):
        dt=1/(.75*T)
        h,h1,h2=smooth((t+T)*dt);h1*=dt;h2*=dt*dt
        u0,b=us(r),ut(r)
        a,z=l1(r),l2(r)
        U=h*(u0+t*b); Ut=h1*(u0+t*b)+h*b
        U_r=h*(us(r,1)+t*ut(r,1));Urr=h*(us(r,2)+t*ut(r,2))
        Utr=h1*(us(r,1)+t*ut(r,1))+h*ut(r,1)
        el=h*(t*a+.5*t*t*z)
        elt=h1*(t*a+.5*t*t*z)+h*(a+t*z)
        eltt=h2*(t*a+.5*t*t*z)+2*h1*(a+t*z)+h*z
        elr=h*(t*l1(r,1)+.5*t*t*l2(r,1))
        elrr=h*(t*l1(r,2)+.5*t*t*l2(r,2))
        eltr=h1*(t*l1(r,1)+.5*t*t*l2(r,1))+h*(l1(r,1)+t*l2(r,1))
        W=np.exp(-el);C=1+U*U-W*W
        Kr=-elt-U*elr-U_r
        nKr=-eltt-2*U*eltr-U*U*elrr-(Ut+U*U_r)*elr-Utr-U*Urr
        Kh=-nKr+Kr**2
        Hnn=Ut+U*U_r;Hns=-W*(elt+U*elr);Hss=-W**2*elr+Kr*U
        # geometric stress G_{ab}; flux reported with the convention j=-T_ns.
        vals=np.array([C/r**2-2*Hss/r,-C/r**2-2*Hnn/r,(-Hnn+Hss)/r-Kh,2*Hns/r])/gamma
        curv=np.maximum.reduce(np.broadcast_arrays(abs(Kh),abs(Hnn/r),abs(Hns/r),abs(Hss/r),abs(C/r**2)))
        return U,W,C,vals,Kh,curv
    rr0=np.linspace(43,67,121)
    u,W,C,vals,_,_=geom(0.,rr0,1.)
    nw=np.array([rho(rr0)+edge(rr0)+amp*q*core(rr0),pr(rr0),pt(rr0),j(rr0)])
    accuracy=float(np.max(abs(vals-nw))/q)
    assert accuracy<(.011 if step==2 else .0007)
    # Independent base Ricci via finite-derivative Christoffel reconstruction in (t,r).
    def metric(y,T):
        U,W,*_=geom(y[0],y[1],T)
        h=1/W**2
        return np.array([[-1+h*U*U,-h*U],[-h*U,h]])
    def christ(y,T,d):
        gg=metric(y,T); inv=np.linalg.inv(gg)
        dgg=np.array([(metric(y+dx,T)-metric(y-dx,T))/(2*d) for dx in d*np.eye(2)])
        return np.array([[[sum(inv[a,e]*(dgg[b,c,e]+dgg[c,b,e]-dgg[e,b,c])/2
                         for e in range(2)) for c in range(2)] for b in range(2)] for a in range(2)])
    def ric(y,T,d):
        inv=np.linalg.inv(metric(y,T)); ch=christ(y,T,d)
        der=np.array([(christ(y+dx,T,d)-christ(y-dx,T,d))/(2*d) for dx in d*np.eye(2)])
        ar=np.zeros((2,2))
        for j0 in range(2):
            for l in range(2):
                ar[j0,l]=sum(der[i,i,l,j0]-der[l,i,i,j0]+sum(ch[i,i,k]*ch[k,l,j0]-ch[i,l,k]*ch[k,i,j0] for k in range(2)) for i in range(2))
        return float(np.sum(inv*ar)/2)
    ys=[np.array([tt,rr]) for tt,rr in [(0.,50.),(-.65,50.),(-.1,51.)]]
    alt=max(abs(ric(y,1.,.0002)-geom(y[0],y[1],1.)[4]) for y in ys)
    assert alt<1e-5
    _,_,_,target,_,_=geom(0.,R,1.)
    U0,Ut0,Lt0,elltt0=[float(v[0]) for v in jets(np.array([R]))[:4]]
    ny=Ut0+U0*us(R,1)+Lt0
    rows=[]
    rr=np.linspace(43,67,241)[None,:]
    for T in [.25,1.,2.,4.]:
        tt=np.linspace(-T,0,241)[:,None]
        U,W,C,val,Kh,curv=geom(tt,rr,T)
        before=(tt[:,0]<-T/4)
        ctr=np.where(before[:,None],C,-np.inf); idx=np.unravel_index(np.argmax(ctr),ctr.shape)
        rows.append(dict(T=T,early_max_U=float(U[idx]),early_max_t_over_T=float(tt[idx[0],0]/T),
                         early_max_radius=float(rr[0,idx[1]]),max_abs_curvature=float(np.max(curv)),min_L=float(np.min(1/W)),max_L=float(np.max(1/W)),
                         max_abs_shift=float(np.max(abs(U))),max_compactness_before_final_quarter=float(np.max(C[before])),
                         min_external_rho_over_q=float(np.min(val[0]/q)),negative_added_before_finalquarter=bool(np.min(val[0][before])<0)))
    return dict(step=step,shoot_amplitude=amp,target_normal_inward_derivative=ny,match_max_over_q=accuracy,
                alternate_base_curvature_error=alt,target_stress_over_q=(target/q).tolist(),
                time_jet=dict(U=U0,Ut=Ut0,Lt=Lt0,logLtt=elltt0),histories=rows)
rs=[train(2),train(1)]
print(json.dumps(rs,indent=2))
Path('result.json').write_text(json.dumps(rs,indent=2)+'\n')
