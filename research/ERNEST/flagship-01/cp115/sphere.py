"""Spherical GR in polar-areal gauge. 4 pi G = c = 1; center clock."""
import argparse,json
from pathlib import Path
import numpy as np
from shock import Cold
from evolve import primitive,conserved
from scipy.integrate import solve_ivp

def minmod(a,b,c):
    return np.where((a*b>0)&(a*c>0),np.sign(a)*np.minimum(np.minimum(abs(a),abs(b)),abs(c)),0.)

def state(eos,n,y,v):
    rc=eos.rho(n); pc=eos.p(rc); w=rc+pc
    d,p=rc+3*y,pc+y
    C=(eos.c2(rc)*w+4*y/3)/(w+4*y)
    D,S,E=conserved(n,d,p,v)
    return D,S,E,p,np.sqrt(C)

def fluxes(L,R,eos,alpha,X,num):
    DL,SL,EL,pL,cL=state(eos,*L); DR,SR,ER,pR,cR=state(eos,*R)
    vL,vR=L[2],R[2]
    Fl=np.array([DL*vL,SL*vL+pL,SL]); Fr=np.array([DR*vR,SR*vR+pR,SR])
    Ul=np.array([DL,SL,EL]); Ur=np.array([DR,SR,ER])
    l=np.minimum(np.minimum((vL-cL)/(1-vL*cL),(vR-cR)/(1-vR*cR)),0)
    r=np.maximum(np.maximum((vL+cL)/(1+vL*cL),(vR+cR)/(1+vR*cR)),0)
    F=(r*Fl-l*Fr+r*l*(Ur-Ul))/(r-l)
    return F*np.array([alpha,alpha*X,alpha/X])

class EOS:
    # Scale CP113 density and baryon normalization by ds without rebuilding the table.
    def __init__(self,tag,ds):
        self.ds=ds; self.e=Cold(2/3,1.) if tag=="switch" else Cold(1/3,2.)
    def p(self,r): return self.ds*self.e.p(r/self.ds)
    def rho(self,n):return self.ds*self.e.rho(n/self.ds)
    def c2(self,r):return self.e.c2(r/self.ds)
    def n(self,r): return self.ds*self.e.n(r/self.ds)

def run(N,R,tmax,case,tag,dtfac=.30,order=2,ray_at=0.,isentropic=False,save=None):
    dx=R/N; rf=np.linspace(0,R,N+1); x=(rf[1:]+rf[:-1])/2
    weight=np.diff(rf**3)/3
    ds=.05; eos=EOS(tag,ds)
    def compactness(m,r):
        return 2*np.divide(m,r,out=np.zeros_like(r),where=r>0)
    def mass(E):
        mf=np.r_[0,np.cumsum(E*weight)]; mc=mf[:-1]+E*(x**3-rf[:-1]**3)/3.
        return mf,mc
    def geometry(E):
        mf,mc=mass(E)
        C=compactness(mc,x); Cf=compactness(mf,rf)
        if np.max(Cf)>.86: raise RuntimeError("polar gauge safety threshold")
        return mf,mc,(1-C)**(-.5),(1-Cf)**(-.5)
    if case=='tov':
        # TOV of same warm EOS at constant entropy, y/n^(4/3) const.
        nc=eos.n(.18); Y=.002/(nc**(4/3)); dc=state(eos,nc,.002,0.)[2]
        def rr(r,z):
            n,m=z
            D,S,E,p,C=state(eos,n,Y*n**(4/3),0.)
            a=(m/r**2+r*p)/(1-2*m/r)
            h=(E+p)/n
            return [-(E+p)*a/(C*C*h),r*r*E]
        e=1e-6
        z=solve_ivp(rr,(e,R),[nc,dc*e**3/3],rtol=1e-11,atol=1e-13,dense_output=True)
        n=z.sol(x)[0]; y=Y*n**(4/3); v=x*0
        nb=z.sol(R+dx/2)[0]; yb=Y*nb**(4/3)
    elif case=='FLRW':
        nc=eos.n(.018); Y=.001*.018/nc**(4/3)
        H=lambda n: -np.sqrt(2*(eos.rho(n)+3*Y*n**(4/3))/3)
        def tilted(r,ln):
            h=H(np.exp(ln))
            return 3*h*h*r/(1-h*h*r*r)
        csol=solve_ivp(lambda t,ln:-3*H(np.exp(ln)),(0,tmax),[np.log(nc)],
                       rtol=1e-12,atol=1e-14,dense_output=True)
        is0=solve_ivp(tilted,(0,R),[np.log(nc)],rtol=1e-12,atol=1e-14,dense_output=True)
        n=np.exp(is0.sol(x)[0]);y=Y*n**(4/3);v=x*H(n)
        nb,yb=n[-1],y[-1]
    else:
        (dc,dr,L,va,A)={'already':(.18,1e-4,1.5,.14,'g'),
         'moderate':(.078,1e-4,.8,.14,'g'),'strong':(.078,1e-4,1.35,.53,'p'),
         'warm':(.078,.014,1.35,.53,'p'),'FLRW':(.018,0.,.8,.12,'f'),
         'uniform':(.018,0.,.8,0.,'f')}[case]
        shape=(np.exp(-(x/L)**2) if A=='g' else np.exp(-(x/L)**4) if A=='p' else np.ones(N))
        den=dr+dc*shape
        # Retain a warm, finite physical atmosphere; y is not reset during evolution.
        # Interpolate cold baryon as a function of density by integrating d ln n/d ln rho.
        rmin=den.min()*.80; rmax=den.max()*1.10
        it=solve_ivp(lambda l,Y:[np.exp(l)/(np.exp(l)+eos.p(np.exp(l)))],(np.log(rmin),np.log(rmax)),
                     [np.log(eos.n(rmin))],rtol=2e-13,atol=1e-14,dense_output=True)
        n=np.exp(it.sol(np.log(den))[0]); y=.001*den
        if isentropic: y=.001*max(den)*(n/max(n))**(4/3)
        v=-va*x*np.exp(-(x/(2*L))**2) if A!='f' else -va*x/np.sqrt(1+(va*x)**2)
        nb,yb=n[-1],y[-1]
    Dc,Sc,Ec,p,c=state(eos,n,y,v); mf,mc,X,Xf=geometry(Ec)
    U=np.array([X*Dc,X**2*Sc,Ec])
    start=U@weight
    def fields(U):
        mf,mc,X,Xf=geometry(U[2]); p,v,C,n,d,y=primitive(eos,np.array([U[0]/X,U[1]/X**2,U[2]]))
        F=U[1]/X**2*v+p
        alog=X**2*(mc/x**2+x*F)
        af=np.exp(np.r_[0,np.cumsum(alog)*dx]); a=np.sqrt(af[:-1]*af[1:])
        return mf,mc,X,Xf,p,v,C,n,d,y,F,a,af,alog
    minheat=np.inf
    def rhs(U):
        nonlocal minheat
        mf,mc,X,Xf,p,v,C,n,d,y,F,a,af,alog=fields(U)
        minheat=min(minheat,float(np.min(y/d)))
        if np.min(y/d)<-1e-7:
            raise RuntimeError('negative recovered thermal energy {}'.format(np.min(y/d)))
        # Piecewise linear reconstruction on n,y,v. Exterior fixed TOV or outflow.
        Z=np.array([n,y,v])
        outer=np.array([nb,yb,0.]) if case=='tov' else Z[:,-1]
        B=np.column_stack((Z[:,0]*[1,1,-1],Z,outer))
        if order==2:
            G=np.diff(B,axis=-1)
            M=minmod(2*G[:,:-1],.5*(G[:,:-1]+G[:,1:]),2*G[:,1:])
        else:M=np.zeros_like(Z)
        D=np.column_stack((M[:,0]*[-1,-1,1],M,np.zeros(3)))
        FL=fluxes(B[:,:-1]+.5*D[:,:-1],B[:,1:]-.5*D[:,1:],eos,af,Xf,order)
        J=(FL*rf**2)
        dU=-np.diff(J,axis=1)/weight
        dU[1]+=a*X*(p*np.diff(rf**2)/weight-X**2*(U[2]+F)*mc/x**2)
        sout=np.sqrt(np.maximum(outer[1],0)/outer[0]**(4/3))
        return dU,-J[:,-1],-J[0,-1]*sout
    h=min(dtfac*dx,tmax); steps=int(np.ceil(tmax/h)); h=tmax/steps
    ledger=np.zeros(3); ent_flux=0.; grav_mom=0.; hist=[]; slopes=[]
    def histrow(t,U):
        f=fields(U); mf,mc,X,Xf,p,v,C,n,d,y,F,a,af,alog=f
        H=np.polyfit(x[:7]**2,v[:7]/x[:7],2)[-1]
        D0=np.polyfit(x[:7]**2,d[:7],2)[-1]
        g0=np.polyfit(x[:7]**2,y[:7],2)[-1]
        cpt=compactness(mf,rf)
        ratio=y/n**(4/3); ent=np.sqrt(np.maximum(ratio,0.))
        Gd=np.abs(np.diff(np.log(d))); k=np.argmax(Gd)
        front=rf[k+1]
        if 0<k<len(Gd)-1:
            q=Gd[k-1:k+2];denom=q[0]-2*q[1]+q[2]
            if denom<0:front+=np.clip(.5*(q[0]-q[2])/denom,-.5,.5)*dx
        cp=np.polyfit(x[:7]**2,p[:7],2)
        grav=-(D0+3*cp[-1])/3
        phess=-2*cp[-2]/(D0+cp[-1]);
        exactH=exactR=None
        if case=="FLRW":
            nz=np.exp(csol.sol(t)[0]); exactR=float(eos.rho(nz)+3*Y*nz**(4/3)); exactH=-np.sqrt(2*exactR/3)
        return dict(t=t,H=H,H_FLRW=exactH,D_FLRW=exactR,grav_center=grav,pressure_hessian=phess,d_center=D0,y_center=g0,compact=float(max(cpt)),
                    heatmax=float(max(y/d)),shockgrad=float(Gd[k]),front=float(front),
                    minnull=float(np.min(1/Xf)),S_total=float(np.sum(U[0]*ent*weight)),
                    trace_cold_center=float((d-3*p)[0]),r_heat=float(x[np.argmax(y/d)]))
    hist.append(histrow(0,U))
    # Two radial light rays staying in the regular chart.
    rays=np.array([.30,1.15]); signs=np.array([1.,-1.])
    logE=np.zeros(2)
    Fint=np.zeros(2); Haff0=signs/np.interp(rays,x,X)
    rayStop=False; rerr=None
    def rays_rhs(U,ray,le):
        f=fields(U); _,_,X,_,p,v,_,n,d,y,F,a,af,alog=f
        S=U[1]/X**2
        I=lambda q:np.interp(ray,x,q)
        vel=signs*I(a/X)
        dl=I(a*X*x*S)-signs*I(a*alog/X)
        dF=-np.exp(le)*ray*I(a*(d+p)/(1-v*v))*(1-signs*I(v))**2
        return vel,dl,dF
    for i in range(steps):
        k,b,e1=rhs(U); Us=U+h*k; ks,bs,e2=rhs(Us)
        ent_flux+=.5*h*(e1+e2)
        grav_mom+=.5*h*((k[1]+ks[1])@weight-b[1]-bs[1])
        new=U+.5*h*(k+ks)
        ledger+=.5*h*(b+bs)
        if (i+1)%max(1,steps//100)==0 or i==steps-1:
            hx=histrow(h*(i+1),new); hist.append(hx)
        if i%max(1,steps//20)==0:
            # Time derivative of radial constraint compared with point flux.
            f=fields(U); X=f[2]; a=f[11]
            xt=(geometry(new[2])[2]-X)/h
            xp=-a*x*U[1]
            sl=slice(10,-10)
            slopes.append([i*h,float(np.max(abs(xt[sl]-xp[sl])))])
        if not rayStop and i*h>=ray_at:
            if i==int(np.ceil(ray_at/h)):
                Haff0=signs/np.interp(rays,x,geometry(U[2])[2])
            r1,e1,f1=rays_rhs(U,rays,logE); r2,e2,f2=rays_rhs(Us,rays+h*r1,logE+h*e1)
            rays+=.5*h*(r1+r2); logE+=.5*h*(e1+e2); Fint+=.5*h*(f1+f2)
            rerr=(signs*np.exp(logE)/np.interp(rays,x,geometry(new[2])[2])-Haff0-Fint).tolist()
            if min(rays)<.12 or max(rays)>R-2*dx: rayStop=True
        U=new
    finish=U@weight
    hvec=np.array([q['H'] for q in hist]); tt=np.array([q['t'] for q in hist])
    ix=np.flatnonzero((hvec[:-1]<0)&(hvec[1:]>0))
    turns=[float(tt[j]-hvec[j]*(tt[j+1]-tt[j])/(hvec[j+1]-hvec[j])) for j in ix]
    f=fields(U);v=f[5]
    if save:
        mf,mc,X,Xf,p,v,C,n,d,y,F,a,af,alog=f
        np.savez_compressed(save,r=x,rf=rf,X=X,Xf=Xf,p=p,v=v,C=C,n=n,d=d,y=y,a=a,af=af)
    turn_tests=[]
    for j,t in zip(ix,turns):
        a,b=hist[j:j+2]; w=(t-a["t"])/(b["t"]-a["t"])
        turn_tests.append(dict(Hdot_fd=(b["H"]-a["H"])/(b["t"]-a["t"]),grav=(1-w)*a["grav_center"]+w*b["grav_center"],pressure=(1-w)*a["pressure_hessian"]+w*b["pressure_hessian"]))
    return dict(case=case,isentropic=isentropic,N=N,R=R,t=tmax,dx=dx,order=order,tag=tag,end=hist[-1],
                turn_times=turns,turn_tests=turn_tests,ledger=(finish-start-ledger-np.array([0.,grav_mom,0.])).tolist(),
                entropy_change_net=hist[-1]['S_total']-hist[0]['S_total']-ent_flux,
                entropy_initial=hist[0]['S_total'],initial=start.tolist(),
                min_heat=minheat,tov_drift=float(max(abs(v))) if case=='tov' else None,
                hist=hist,metric_time_samples=slopes,light_focus=Fint.tolist(),light_closure=rerr,ray_at=ray_at,
                ray_ends=rays.tolist(),rayStop=rayStop)
if __name__=="__main__":
    P=argparse.ArgumentParser()
    P.add_argument("name");P.add_argument("case");P.add_argument("--n",type=int,default=512)
    P.add_argument("--R",type=float,default=5.6);P.add_argument("--t",type=float,default=1.08)
    P.add_argument("--tag",default="switch");P.add_argument("--order",type=int,default=2)
    P.add_argument("--save",action="store_true");P.add_argument("--isentropic",action="store_true");P.add_argument("--ray-at",type=float,default=0.);P.add_argument("--cfl",type=float,default=.30);a=P.parse_args()
    d=run(a.n,a.R,a.t,a.case,a.tag,a.cfl,a.order,a.ray_at,a.isentropic, ("profile_"+a.name+".npz") if a.save else None)
    print({k:v for k,v in d.items() if k not in ('hist','metric_time_samples')},flush=True)
    Path("result_"+a.name+".json").write_text(json.dumps(d,indent=1))
