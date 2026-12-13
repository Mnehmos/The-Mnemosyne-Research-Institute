"""Conservative polar-areal metric R^2 comparator with Jordan two-variable fluid."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from evolve import primitive
from sphere import minmod,state,EOS
a0=-1/np.sqrt(3)
def pot(f):
    u=np.expm1(2*a0*f)
    return .375*u*u,1.5*a0*u*(1+u)

def sim(N,R,tmax,case,tag,dtfac=.24,gravity='r2', energy='total', rayat=.0, seed=0., raypos=(.30,1.15), heat=1e-3, save=None, cflmode='fixed', align_ray=False):
    b=0. if gravity=='gr' else a0
    dx=R/N;rf=np.linspace(0,R,N+1);r=(rf[1:]+rf[:-1])/2; wt=np.diff(rf**3)/3
    eos=EOS(tag,.05)
    ctx={"t":0.,"h":0.}
    def geom(E):
        mf=np.r_[0,np.cumsum(E*wt)]; mc=mf[:-1]+E*(r**3-rf[:-1]**3)/3
        cf=np.r_[0,2*mf[1:]/rf[1:]]
        if np.max(cf)>.80 or min(E)<=0: raise RuntimeError("compactness/total energy stop: tE={:.9g} C_max={:.9g} at r={:.9g}; min_E={:.9g}".format(ctx["t"],max(cf),rf[np.argmax(cf)],min(E)))
        return mf,mc,(1-2*mc/r)**(-.5),(1-cf)**(-.5)
    def faceF(f):
        return np.r_[0,np.diff(f)/dx,0]
    def der(f):
        z=faceF(f)
        return .5*(z[:-1]+z[1:])

    if case=='flrw':
        n0=eos.n(.018); Yadiab=heat*.018/n0**(4/3)
        def cosm(u):
            l,f,pi=u[:3]; A=np.exp(b*f); n=np.exp(l)/A**3; y=Yadiab*n**(4/3)
            d,p=(eos.rho(n)+3*y)*A**4,(eos.p(eos.rho(n))+y)*A**4
            V,Vp=pot(f); H=-np.sqrt(2*(d+.5*pi*pi+V)/3)
            return n,y,d,p,H,V,Vp
        def hs(t,u):
            _,_,d,p,H,_,Vp=cosm(u); l,f,pi,jt=u
            return [-3*H,pi,-3*H*pi-Vp-b*(d-3*p),np.exp(b*f)]
        cs=solve_ivp(hs,(0.,tmax+.65),[np.log(n0),seed,0.,0.],rtol=5e-13,atol=5e-15,dense_output=True)
        if not cs.success: raise RuntimeError('FLRW exact reference outside valid window')
        def tilt(x,tt):
            H=cosm(cs.sol(tt[0]))[4]
            return [-H*x/(1-H*H*x*x)]
        tilt0=solve_ivp(tilt,(0,R),[0.],rtol=1e-12,atol=1e-14,dense_output=True)
        if not tilt0.success: raise RuntimeError('tilt outside valid window')
        _,f,pi,_=cs.sol(tilt0.sol(r)[0]); n,y,_,_,H,_,_=cosm(cs.sol(tilt0.sol(r)[0]))
        v=H*r
        pi=pi/np.sqrt(1-v*v)
    else:
        D0,at,L,v0,power={'broad':(.18,1e-4,1.5,.14,2),'strong':(.078,1e-4,1.35,.53,4),
          'warm':(.078,.014,1.35,.53,4),'deep':(.29,.001,1.8,.23,2),'near':(.34,.004,1.7,.23,2),
          'dense':(.40,.001,1.7,.30,2),'medium':(.078,1e-4,.8,.14,2)}[case]
        den=at+D0*np.exp(-(r/L)**power)
        # Keep the same radial density, velocity and initial entropy in actual matched runs.
        nlo=.8*den.min();nhi=1.1*den.max()
        ls=np.log([nlo,nhi])
        table=solve_ivp(lambda q,z:[np.exp(q)/(np.exp(q)+eos.p(np.exp(q)))],
             ls,[np.log(eos.n(nlo))],dense_output=True,rtol=2e-13,atol=1e-14)
        n=np.exp(table.sol(np.log(den))[0])
        y=heat*(max(den)*(n/max(n))**(4/3) if case in ('strong','warm') else den)
        v=-v0*r*np.exp(-(r/(2*L))**2)
        f=seed*np.exp(-(r/(.7*L))**2)
        pi=0.*r
    A=np.exp(b*f); V,_=pot(f); G=der(f)
    D,S,E,p,C=state(eos,n,y,v)
    Em=E*A**4; Et=Em+.5*pi*pi+V
    for _ in range(12):
        mf,mc,X,Xf=geom(Et)
        Et=Em+.5*(pi*pi+(G/X)**2)+V
    mf,mc,X,Xf=geom(Et)
    U=np.array([X*A**3*D,X**2*A**4*S,Et if energy=='total' else Em,X*pi,f])
    def fields(U):
        f=U[4];G=der(f);V,Vp=pot(f);A=np.exp(b*f)
        if energy=='total':
            Et=U[2]
        else:
            Et=U[2]+V
            for _ in range(8):
                mf,mc,X,Xf=geom(Et)
                Et=U[2]+V+.5*((U[3]/X)**2+(G/X)**2)
        mf,mc,X,Xf=geom(Et)
        P=U[3]/X; g=G/X; es=.5*(P*P+g*g)+V; ps=es-2*V; ss=-P*g
        Em=Et-es;Sm=U[1]/X**2
        if min(Em)<=0:raise RuntimeError('negative matter energy')
        p,v,C,n,d,y=primitive(eos,np.array([U[0]/(X*A**3),Sm/A**4,Em/A**4]))
        pm=p*A**4; Fm=Sm*v+pm; F=Fm+ps; S=Sm+ss
        tau=(d-3*p)*A**4
        alog=X**2*(mc/r**2+r*F)
        af=np.exp(np.r_[0,np.cumsum(alog)*dx]); a=np.sqrt(af[:-1]*af[1:])
        return (f,A,V,Vp,mf,mc,X,Xf,P,g,es,ss,Em,Sm,pm,Fm,Et,S,F,n,d,p,C,v,y,tau,a,af,alog)
    qmin=[1.,1.]; stage_max=[0.,0.,0.]
    def rhs(U,t_diag,h_step):
        f,A,V,Vp,mf,mc,X,Xf,P,g,es,ss,Em,Sm,pm,Fm,Et,S,F,n,d,p,C,v,y,tau,a,af,alog=fields(U)
        sp=af/Xf
        kcx=int(np.argmax(sp)); co=h_step*sp[kcx]/dx
        if co>stage_max[0]: stage_max[:]=[float(co),t_diag,float(rf[kcx])]
        qmin[0]=min(qmin[0],float(min(y/d))); qmin[1]=min(qmin[1],float(min(Em/Et)))
        if min(y/d)<-1e-6:
            k=int(np.argmin(y/d))
            raise RuntimeError(f'thermal sector outside EOS tE~{t_diag:.9g} r={r[k]:.9g} heat_ratio={y[k]/d[k]:.8g} rhoJ={d[k]:.8g} phi={f[k]:.8g} scalar_fraction={es[k]/Et[k]:.8g} Courant={co:.8g} age_peak={stage_max[0]:.8g}')
        z=np.array([n,y,v]);B=np.column_stack((z[:,0]*[1,1,-1],z,z[:,-1]))
        G=np.diff(B,axis=1);L=minmod(2*G[:,:-1],.5*(G[:,:-1]+G[:,1:]),2*G[:,1:])
        L=np.column_stack((L[:,0]*[-1,-1,1],L,np.zeros(3)))
        Al=np.exp(b*np.r_[f[0],.5*(f[:-1]+f[1:]),f[-1]])
        def side(Z):
            D,S,E,p,C=state(eos,*Z)
            D=D*Al**3;S=S*Al**4;E=E*Al**4;p=p*Al**4;v=Z[2]
            return np.array([D,S,E]), np.array([D*v,S*v+p,S]),(v-C)/(1-v*C),(v+C)/(1+v*C)
        Ll,Ul,ll,rl=side(B[:,:-1]+.5*L[:,:-1])
        Lr,Ur,lr,rr=side(B[:,1:]-.5*L[:,1:])
        lm=np.minimum(np.minimum(ll,lr),0);rp=np.maximum(np.maximum(rl,rr),0)
        flux=(rp*Ul-lm*Ur+rp*lm*(Lr-Ll))/(rp-lm)
        # Compatible centered scalar energy flux from face gradient & face Pi.
        gf=faceF(f)/Xf; pf=np.r_[P[0],.5*(P[:-1]+P[1:]),P[-1]]
        Js=-pf*gf*af/Xf
        fmflux=rf**2*flux*np.array([af,af*Xf,af/Xf])
        J=fmflux.copy()
        if energy=='total':J[2]+=rf**2*Js
        h=-np.diff(J,axis=1)/wt
        fr=-b*tau*X*g;ft=-b*tau*a*P
        h[1]+=a*X*(pm*np.diff(rf**2)/wt-X**2*(Em+Fm)*mc/r**2+
                    X**2*r*(Fm*Et-Em*F)+fr)
        if energy=='split':
            h[2]+=a*X*r*(S*(Em+Fm)-Sm*(Et+F))-ft
        kp=np.diff(rf**2*af*gf)/wt-a*X*(Vp+b*tau)
        out=np.vstack((h,kp,a*P))
        entropy_up=np.sqrt(max(y[-1]/n[-1]**(4/3),0))
        return out,np.array([-fmflux[0,-1],-fmflux[2,-1]-R**2*Js[-1],-fmflux[0,-1]*entropy_up])

    def raydata(U,ry,le):
        f,A,V,Vp,mf,mc,X,Xf,P,g,es,ss,Em,Sm,pm,Fm,Et,S,F,n,d,p,C,v,y,tau,a,af,alog=fields(U)
        s=np.array([1.,-1.]); J=lambda q:np.interp(ry,r,q)
        xtox=-a*X*r*S
        ar=a*alog
        vp=J(a/X); dl=-J(xtox)-s*J(ar/X)
        gm=J(P)+s*J(g)
        Gdot=2*s*J(a/X)*(J(np.gradient(P,dx))+s*J(np.gradient(g,dx))) + J(2*a*g/(r*X)) + J(ar/X)*(J(g)+s*J(P))-J(xtox)*gm-J(a*(Vp+b*tau))
        focus=J((d+p)*A**4/(1-v*v))*(1-s*J(v))**2
        dYe=-J(a)*np.exp(le)*ry*(focus+gm**2)
        dYj=np.exp(le)*ry/J(A)*(-J(a)*(focus+(1+b*b)*gm**2)+b*(Gdot+gm*dl))
        Ye=s*np.exp(le)/J(X)
        Yj=np.exp(le)/J(A)*(s/J(X)+b*ry*gm)
        return s*vp,dl,np.array([dYe,dYj]),np.array([Ye,Yj])
    def diagnostic(t,tj,U):
        f,A,V,Vp,mf,mc,X,Xf,P,g,es,ss,Em,Sm,pm,Fm,Et,S,F,n,d,p,C,v,y,tau,a,af,alog=fields(U)
        R0=lambda a:float(np.polyfit(r[:7]**2,a[:7],2)[-1])
        H=R0((v/r+b*P)/A)
        sharp=np.abs(np.diff(np.log(d)));i=np.argmax(sharp)
        Yp=(1/X+b*r*(P+g))/A
        Ym=(-1/X+b*r*(P-g))/A
        z=dict(t=t,tJ=tj,H=H,dc=R0(d),phi0=R0(f),Pi0=R0(P),trace0=R0(d-3*p),
             F_min=float(min(np.exp(-2*b*f))),F_max=float(max(np.exp(-2*b*f))),
             Xi_in=float(max(b*r*X*(P-g))),Xi_out=float(max(-b*r*X*(P+g))),
             m_outer=float(mf[-1]),maxcompact=float(max(2*mf[1:]/rf[1:])),
             entropy=float(wt@(U[0]*np.sqrt(np.maximum(y/n**(4/3),0)))),
             peakheat=float(max(3*y/d)),front=float(rf[i+1]),steep=float(sharp[i]),min_out=float(min(Yp)),max_in=float(max(Ym)))
        if case=='flrw':
            u=cs.sol(t);n1,y1,d1,p1,H1,*_=cosm(u)
            z.update(phi_exact=float(u[1]),dc_exact=float(d1/np.exp(4*b*u[1])),
                      tJ_exact=float(u[-1]),H_exact=float((H1+b*u[2])/np.exp(b*u[1])))
        return z
    steps=int(np.ceil(tmax/(dtfac*dx))); hbase=tmax/steps; h=hbase
    leap=0.; Q=np.zeros(3); D0=diagnostic(0,0,U); hist=[D0]; massB=float(wt@U[0]); 
    ray=np.array(raypos); le=np.zeros(2); cum=np.zeros((2,2)); iRay=None; err=None; raystop=False
    fd_metric=[]
    i=0;t=0.;next_out=tmax/175;next_metric=0.;stop_reason=None
    while t<tmax-1.e-14:
        if cflmode=='adaptive':
            ff=fields(U)
            h=min(tmax-t,dtfac*dx/np.max(ff[27]/ff[7]))
        else:h=min(hbase,tmax-t)
        if align_ray and t<rayat-1.e-14 and t+h>rayat:
            h=rayat-t
        ctx["t"]=t
        try:
            k1,B1=rhs(U,t,h); U1=U+h*k1
            k2,B2=rhs(U1,t+h,h); U2=.75*U+.25*(U1+h*k2)
            k3,B3=rhs(U2,t+h/2,h); UU=(U+2*(U2+h*k3))/3
        except RuntimeError as ex:
            stop_reason=str(ex)
            print("Guard:",stop_reason,flush=True)
            break
        Q+=h*(B1+B2+4*B3)/6
        cc=lambda U: np.exp(b*(9*U[4,0]-U[4,1])/8)
        tjnew=leap+h*(cc(U)+cc(U1)+4*cc(U2))/6
        if t>=rayat-1.e-14 and not raystop:
            w1,l1,f1,Y0=raydata(U,ray,le)
            if iRay is None:iRay=Y0
            rr1=ray+h*w1;ll1=le+h*l1
            w2,l2,f2,_=raydata(U1,rr1,ll1)
            rr2=.75*ray+.25*(rr1+h*w2)
            ll2=.75*le+.25*(ll1+h*l2)
            w3,l3,f3,_=raydata(U2,rr2,ll2)
            ray+=(h/6)*(w1+w2+4*w3)
            le+=(h/6)*(l1+l2+4*l3)
            cum+=(h/6)*(f1+f2+4*f3)
            Ynow=raydata(UU,ray,le)[3]
            err=(Ynow-iRay-cum).tolist()
            if min(ray)<.12 or max(ray)>R-2*dx:raystop=True
        if t>=next_metric:
            next_metric=t+tmax/18
            f=fields(U);ff=fields(UU)
            xx=f[6];sl=slice(10,-10)
            fd_metric.append(float(max(abs((ff[6][sl]-xx[sl])/h+f[26][sl]*xx[sl]**2*r[sl]*f[17][sl]))))
        U=UU; leap=tjnew
        if t+h>=next_out or t+h>=tmax-1.e-14:
            next_out+=tmax/175
            row=diagnostic(t+h,leap,U)
            if iRay is not None and not raystop:
                row.update(ray=ray.tolist(),ray_int=cum.tolist(),ray_err=err)
            hist.append(row)
        i+=1;t+=h
    if t-hist[-1]['t']>1e-13:hist.append(diagnostic(t,leap,U))
    end=hist[-1]
    turns=[]
    for a,h2 in zip(hist[:-1],hist[1:]):
        if a['H']<0<h2['H']:
            w=-a['H']/(h2['H']-a['H'])
            turns.append([a[q]+w*(h2[q]-a[q]) for q in ('t','tJ')])
    if save:
        f,A,V,Vp,mf,mc,X,Xf,P,g,es,ss,Em,Sm,pm,Fm,Et,S,F,n,d,p,C,v,y,tau,a,af,alog=fields(U)
        np.savez_compressed(save,f=f,P=P,g=g,d=d,p=p,v=v,y=y,n=n,tau=tau,r=r,rf=rf,a=a,X=X)
    return dict(N=N,R=R,cflmode=cflmode,steps=i,stop_reason=stop_reason,stage_max=stage_max,cfl_target=dtfac,case=case,tag=tag,gravity=gravity,energy=energy,seed=seed,heat=heat,ray_at=rayat,end=end,
                turn_times=turns,peakheat=max(h['peakheat'] for h in hist),qmin=qmin,
                ledger=[float(wt@U[0]-massB-Q[0]),float(end['m_outer']-D0['m_outer']-Q[1])],
                entropy_gain=float(end['entropy']-D0['entropy']-Q[2]),metric_xt=max(fd_metric),
                ray_int=cum.tolist(),ray_error=err,ray_stop=raystop,ray_end=ray.tolist(),r0=raypos,hist=hist)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument("name");p.add_argument("case");p.add_argument("--n",type=int,default=512);p.add_argument("--R",type=float,default=5.6)
    p.add_argument("--t",type=float,default=1.12);p.add_argument("--tag",default='switch');p.add_argument("--gravity",default='r2')
    p.add_argument("--save",action="store_true");p.add_argument("--energy",default='total');p.add_argument("--ra",type=float,default=0.);p.add_argument("--seed",type=float,default=0.)
    p.add_argument("--align-ray",action="store_true");p.add_argument("--cflmode",choices=("fixed","adaptive"),default="fixed");p.add_argument("--cfl",type=float,default=.24);p.add_argument("--heat",type=float,default=1e-3);p.add_argument("--rayL",type=float,default=.30);p.add_argument("--rayR",type=float,default=1.15)
    z=p.parse_args();q=sim(z.n,z.R,z.t,z.case,z.tag,z.cfl,z.gravity,z.energy,z.ra,z.seed,(z.rayL,z.rayR),z.heat,("profile_"+z.name+".npz") if z.save else None,z.cflmode,z.align_ray)
    print({k:v for k,v in q.items() if k!='hist'},flush=True)
    Path('result_'+z.name+'.json').write_text(json.dumps(q,default=float,indent=1))
