"""Horizon-penetrating spherical GR/R² comparison with warm conservative matter."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from pg import build,profile
from evolve import primitive
from sphere import EOS,state,minmod
b0=-1/np.sqrt(3)

def potential(f):
    z=np.expm1(2*b0*f)
    return .375*z*z,1.5*b0*z*(1+z)

def run(N,R,T,case,tag,A0,L,mode='r2',energy='total',cfl=.20,rlaunch=.56,lr=.62,warm=.002):
    b=0. if mode=='gr' else b0
    rf=np.linspace(0,R,N+1);r=.5*(rf[1:]+rf[:-1]);dx=R/N
    wt=np.diff(rf**3)/3; wc=(r**3-rf[:-1]**3)/3
    eos=EOS(tag,.05); f0=np.zeros(N); pp0=f0.copy()
    lib=build()
    def theta(f):return np.r_[0.,np.diff(f)/dx,0.]
    def geom(E,S):
        m=np.zeros(N+1);z=np.zeros(N);zf=m.copy();af=m.copy();ac=z.copy()
        f=lib(N,rf,r,wt,wc,E,S,m,z,zf,af,ac)
        if f: raise RuntimeError('nonpositive PG mass branch cell '+str(f-1))
        if not np.isfinite(af[-1]) or np.max(zf)>5.:raise RuntimeError("late coordinate/compactness guard")
        return m,z,zf,af,ac

    if case=='flrw':
        nc=eos.n(.018);wth=.00018/nc**(4/3)
        def cosm(U):
            nn,phi,Pi,tj=U;A=np.exp(b*phi)
            n=np.exp(nn)/A**3; y=wth*n**(4/3);cold=eos.rho(n)
            d=cold+3*y;p=eos.p(cold)+y
            V,Vp=potential(phi);H=-np.sqrt(2/3*(A**4*d+.5*Pi*Pi+V))
            return n,y,d,p,Vp,H,A
        def bg_ode(t,U):
            n,y,d,p,Vp,H,A=cosm(U);nn,f,P,tj=U
            return [-3*H,P,-3*H*P-Vp-b*A**4*(d-3*p),A]
        exact=solve_ivp(bg_ode,(0,T),[np.log(nc),0.,0.,0.],rtol=2e-13,atol=1e-15,dense_output=True)
        if not exact.success:raise RuntimeError("homogeneous control failed")
        def hp(t):return cosm(exact.sol(min(t,T)))
        n0=np.full(N,nc);y0=wth*n0**(4/3);E0=hp(0.)[2]
        ep=np.full(N,E0)
    else:
        M0,*_=profile(A0,L)
        ep=np.diff(M0(rf))/wt; y0=warm*ep
        rc=ep-3*y0
        iv=solve_ivp(lambda s,y:[np.exp(s)/(np.exp(s)+eos.p(np.exp(s)))],
            np.log([.97*rc.min(),1.03*rc.max()]),[np.log(eos.n(.97*rc.min()))],rtol=3e-13,atol=3e-15,dense_output=True)
        n0=np.exp(iv.sol(np.log(rc))[0])
    U=np.vstack((n0,0*r,ep,pp0,f0))
    def fields(U):
        D,Sm,E,P,f=U; A=np.exp(b*f)
        dface=theta(f);G=.5*(dface[:-1]+dface[1:])
        V,Vp=potential(f); Es=.5*(P*P+G*G)+V
        Ss=-P*G; Ps=Es-2*V; pts=Ps-G*G
        Et=E if energy=='total' else E+Es
        Em=Et-Es
        if min(Em)<=0:raise RuntimeError("negative matter energy")
        S=Sm+Ss
        m,z,zf,af,acf=geom(Et,S)
        pj,v,C,n,d,y=primitive(eos,np.array([D/A**3,Sm/A**4,Em/A**4]))
        pm=pj*A**4; Fm=Sm*v+pm; F=Fm+Ps;pt=pm+pts;tau=A**4*(d-3*pj)
        return f,A,P,G,Es,Ss,Ps,Et,Em,S,Sm,F,Fm,pm,pt,tau,Vp,m,z,zf,af,acf,pj,v,C,n,d,y,dface
    lowest=[1.,1.]; stageN=[0.]
    def rhs(U,t,dt):
        f,A,P,G,Es,Ss,Ps,Et,Em,S,Sm,F,Fm,pm,pt,tau,Vp,m,z,zf,af,aa,pj,v,C,n,d,y,df=fields(U)
        stageN[0]=max(stageN[0],float(max(af*(1+zf))*dt/dx))
        lowest[0]=min(lowest[0],float(min(y/d)))
        lowest[1]=min(lowest[1],float(min(Em/Et)))
        if min(y/d)<-1.e-7:
            k=int(np.argmin(y/d))
            raise RuntimeError(f'thermal recovery at t={t:.10g} r={r[k]:.9g} heat={y[k]/d[k]:.5g} maxC={max(zf*zf):.8g}')
        ell=r*S/z; Kr=r*Et/z-z/(2*r)
        Z=np.array([n,y,v]);ext=Z[:,-1]
        if case=='flrw':ext=np.array([*hp(t)[:2],0.])
        Cb=np.column_stack((Z[:,0]*[1,1,-1],Z,ext));dB=np.diff(Cb,axis=1)
        slope=minmod(2*dB[:,:-1],.5*(dB[:,:-1]+dB[:,1:]),2*dB[:,1:])
        sl=np.column_stack((slope[:,0]*[-1,-1,1],slope,np.zeros(3)))
        ff=np.r_[f[0],.5*(f[:-1]+f[1:]),f[-1]]
        Pv=np.r_[P[0],.5*(P[:-1]+P[1:]),P[-1]]
        if case=='flrw':
            ff[-1]=exact.sol(min(t,T))[1];Pv[-1]=exact.sol(min(t,T))[2]
        Af=np.exp(b*ff)
        def side(q):
            D,S,E,p,c=state(eos,*q); v=q[2]
            U=np.array([D*Af**3,S*Af**4,E*Af**4])
            F=np.array([D*v*Af**3,(S*v+p)*Af**4,S*Af**4])-zf*U
            return U,F,(v-c)/(1-v*c)-zf,(v+c)/(1+v*c)-zf
        UL,FL,l1,r1=side(Cb[:,:-1]+.5*sl[:,:-1])
        UR,FR,l2,r2=side(Cb[:,1:]-.5*sl[:,1:])
        l=np.minimum(np.minimum(l1,l2),0);h=np.maximum(np.maximum(r1,r2),1e-30)
        face=(h*FL-l*FR+h*l*(UR-UL))/(h-l)
        mflux=rf**2*af*face
        Vf=potential(ff)[0]; Ef=.5*(Pv*Pv+df*df)+Vf;Sf=-Pv*df;Pf=Ef-2*Vf
        Esf=af*rf*rf*(Sf-zf*Ef);Ssf=af*rf*rf*(Pf-zf*Sf)
        jf=mflux.copy()
        if energy=='total':jf[2]+=Esf
        z0=-np.diff(jf,axis=1)/wt
        z0[1]+=aa*(Sm*Kr-Em*ell+pm*np.diff(rf**2)/wt-b*tau*G)
        if energy=='total':
            z0[2]+=aa*(F*Kr-S*ell+2*pt*z/r)
        else:z0[2]+=aa*(Fm*Kr-Sm*ell+2*pm*z/r+b*tau*P)
        gp=np.diff(rf**2*af*(df+zf*Pv))/wt-aa*(Vp+b*tau)
        ph=aa*(P+z*G)
        return np.vstack((z0,gp,ph)),np.array([-mflux[0,-1],
          -mflux[2,-1]-Esf[-1]+zf[-1]*(mflux[1,-1]+Ssf[-1]),
          -mflux[0,-1]*np.sqrt(max(0,y[-1]/n[-1]**(4/3)))])
    def light(U,rr,le,ss):
        f,A,P,G,Es,Ss,Ps,Et,Em,S,Sm,F,Fm,pm,pt,tau,Vp,m,z,zf,af,aa,pj,v,C,n,d,y,df=fields(U)
        it=lambda a:np.interp(rr,r,a)
        al=np.interp(rr,rf,af);zz=np.interp(rr,rf,zf); Ar=it(A)
        Kr=r*Et/z-z/(2*r); el=r*S/z
        e=np.exp(le)
        vel=al*(ss-zz); dl=al*(it(Kr)-ss*it(el))
        g=it(P)+ss*it(G)
        gd=2*ss*al*(it(np.gradient(P,dx))+ss*it(np.gradient(G,dx)))+al*(it(Kr)+ss*it(el))*g+\
           it(2*aa*(G+z*P)/r-aa*(Vp+b*tau))
        fm=it((d+pj)*A**4/(1-v*v))*(1-ss*it(v))**2
        dE=-al*e*rr*(fm+g*g)
        dJ=(dE+b*e*rr*(gd+g*dl-al*b*g*g))/Ar
        return vel,dl,np.stack((dE,dJ)),np.stack((e*(ss-zz),e*(ss-zz+b*rr*g)/Ar))
    qidx=np.arange(4)
    def centre(a):return float(np.polyfit(r[:7]**2,a[:7],2)[-1])
    def signs(U):
        f,A,P,G,Es,Ss,Ps,Et,Em,S,Sm,F,Fm,pm,pt,tau,Vp,m,z,zf,af,aa,pj,v,C,n,d,y,df=fields(U)
        # Centered comparable points, rather than comparing faces to center.
        return 1-z,-1-z,(1-z+b*r*(P+G))/A,(-1-z+b*r*(P-G))/A
    def diag(U,t,tj):
        f,A,P,G,Es,Ss,Ps,Et,Em,S,Sm,F,Fm,pm,pt,tau,Vp,m,z,zf,af,aa,pj,v,C,n,d,y,df=fields(U)
        ep,em,jp,jm=signs(U)
        hc=centre(((v-z)/r+b*P)/A)
        xi=b*r*(P-G)/(1+z)
        iE=np.argmin(ep); iJ=np.argmin(jp)
        o=dict(t=t,tJ=tj,phi0=centre(f),H_J=hc,rhoJ=centre(d),traceJ=centre(d-3*pj),
            r_minE=float(r[iE]),r_minJ=float(r[iJ]),rJ_at_minJ=float(A[iJ]*r[iJ]),
            outE_min=float(ep[iE]),outJ_min=float(jp[iJ]),inJ_max=float(max(jm)),
            anti_score=float(max(np.minimum(jp,jm))),Xi_in=float(max(xi)),Cmax=float(max(zf*zf)),
            Fmin=float(min(np.exp(-2*b*f))),Fmax=float(max(np.exp(-2*b*f))),m=float(m[-1]),
            heatpeak=float(max(3*y/d)),heatmin=float(min(y/d)),
            entropy=float(wt@(U[0]*np.sqrt(np.maximum(y/n**(4/3),0)))))
        if case=='flrw':
            n0,y0,de,pe,_,H0,a0=hp(t)
            st=exact.sol(min(t,T))
            o.update(rhoJ_ex=de,phi_ex=st[1],H_J_ex=(H0+b*st[2])/a0,tJ_ex=st[-1],
                     rho_spatial_error=float(max(abs(d-de))),phi_spatial_error=float(max(abs(f-st[1]))),
                     outE_ex=1+r[-1]*H0,outJ_ex=(1+r[-1]*(H0+b*st[2]))/a0)
        return o
    t=tj=0.; req=np.array([0.,0.,rlaunch,rlaunch]);moi=np.array([1.,-1.,1.,-1.])
    rr=np.array([1.1,1.60,lr,1.20]); le=np.zeros(4); ac=np.zeros((2,4)); yi=np.zeros((2,4)); active0=np.zeros(4,dtype=bool)
    yn=np.zeros((2,4));err=np.zeros((2,4));rt=np.zeros(4)
    halt=np.zeros(4,dtype=bool); zeros=[[None]*4,[None]*4]; rbegin=rr.copy()
    hist=[diag(U,0.,0.)];Q=np.zeros(3); B0=float(wt@U[0]);nxt=0.;k=0;stop=None;Nstep=0;dflux=0.
    while t<T-1.e-14:
        v0=fields(U)
        h=min(T-t,cfl*dx/max(v0[20]*(1+v0[19])))
        if t<rlaunch-1.e-13 and t+h>rlaunch:h=rlaunch-t
        try:
            k1,q1=rhs(U,t,h);U1=U+h*k1
            k2,q2=rhs(U1,t+h,h);U2=.75*U+.25*(U1+h*k2)
            k3,q3=rhs(U2,t+.5*h,h);UU=(U+2*(U2+h*k3))/3
            fnew=fields(UU)
        except RuntimeError as err0:
            stop=str(err0);break
        Q+=(h/6)*(q1+q2+4*q3)
        tj+=h/6*(np.exp(b*centre(U[4]))+np.exp(b*centre(U1[4]))+4*np.exp(b*centre(U2[4])))
        ok=(t>=req-1.e-13)&(~halt)
        if np.any(ok):
            r1,e1,c1,Z1=light(U,rr,le,moi)
            ep=ok&(~active0);yi[:,ep]=Z1[:,ep]; active0|=ok
            rnew=rr+h*r1;enew=le+h*e1
            r2,e2,c2,_=light(U1,rnew,enew,moi)
            rm=.75*rr+.25*(rnew+h*r2); em=.75*le+.25*(enew+h*e2)
            r3,e3,c3,_=light(U2,rm,em,moi)
            rold=rr.copy()
            rr+=ok*h*(r1+r2+4*r3)/6;le+=ok*h*(e1+e2+4*e3)/6
            ac+=ok*h*(c1+c2+4*c3)/6
            ZZ=light(UU,rr,le,moi)[3]
            yn[:,ok]=ZZ[:,ok];err[:,ok]=(ZZ-yi-ac)[:,ok];rt[ok]=t+h
            for j in range(2):
              for i in range(4):
                if ok[i] and zeros[j][i] is None and Z1[j,i]>0>=ZZ[j,i]:
                    fr=Z1[j,i]/(Z1[j,i]-ZZ[j,i]);zeros[j][i]=[t+fr*h,rold[i]+fr*(rr[i]-rold[i])]
            halt|=ok&((rr<.09)|(rr>R-2*dx))
        if t>=nxt:
            m0,z0,af=v0[17],v0[18],v0[21]
            fd=np.diff(np.vstack((m0,fnew[17])),axis=0)[0]/h
            S,F,E=v0[9],v0[11],v0[7]
            exactf=af*r*r*(z0*(E+F)-(1+z0*z0)*S)
            dflux=max(dflux,float(max(abs(.5*(fd[1:]+fd[:-1])-exactf)[6:-12])))
            row=diag(UU,t+h,tj)
            row.update(ray_times=rt.tolist(),ray_Y=yn.tolist(),
                       ray_int=[line.tolist() for line in ac],ray_position=rr.tolist())
            hist.append(row);nxt=t+T/180
        t+=h;U=UU;Nstep+=1
    if t>hist[-1]['t']+1e-14:hist.append(diag(U,t,tj))
    end=hist[-1]
    def find(a):
      for x,y in zip(hist[:-1],hist[1:]):
        if x[a]>0>=y[a]:
          fr=x[a]/(x[a]-y[a])
          return [x['t']+fr*(y['t']-x['t']),x['tJ']+fr*(y['tJ']-x['tJ'])]
      return None
    clean=lambda a:[[float(x) if active0[i] else None for i,x in enumerate(row)] for row in a]
    return dict(N=N,R=R,T=T,case=case,tag=tag,gravity=mode,energy=energy,A0=A0,L=L,warm=warm,
          nstep=Nstep,stop=stop,cfl_peak=stageN[0],minima=lowest,end=end,
          mass_error=end['m']-hist[0]['m']-Q[1],
          B_error=float(wt@U[0])-B0-Q[0],entropy_gain=end['entropy']-hist[0]['entropy']-Q[2],
          mass_local=dflux,firstE=find('outE_min'),firstJ=find('outJ_min'),
          exactFirstE=find('outE_ex') if case=='flrw' else None,exactFirstJ=find('outJ_ex') if case=='flrw' else None,
          ri=rbegin.tolist(),launch=req.tolist(),ray_time=rt.tolist(),ray_Yi=clean(yi),ray_Yf=clean(yn),
          ray_int=clean(ac),ray_err=clean(err),ray_zeros=zeros,hist=hist)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('name');p.add_argument('--case',default='inhom');p.add_argument('--tag',default='switch')
    p.add_argument('--n',type=int,default=512);p.add_argument('--R',type=float,default=5.6);p.add_argument('--t',type=float,default=.65)
    p.add_argument('--A',type=float,default=.2);p.add_argument('--L',type=float,default=1.45)
    p.add_argument('--mode',default='r2');p.add_argument('--energy',default='total')
    p.add_argument('--warm',type=float,default=.002);p.add_argument('--cfl',type=float,default=.20);p.add_argument('--launch',type=float,default=.56);p.add_argument('--lr',type=float,default=.62)
    a=p.parse_args();d=run(a.n,a.R,a.t,a.case,a.tag,a.A,a.L,a.mode,a.energy,a.cfl,a.launch,a.lr,a.warm)
    print({k:v for k,v in d.items() if k!='hist'},flush=True)
    Path('result_'+a.name+'.json').write_text(json.dumps(d,indent=1,default=float))
