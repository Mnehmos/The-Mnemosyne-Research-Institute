"""CP112: smooth, positive-density radial Einstein-scalar-Euler test, m=1."""
import numpy as np
from scipy.integrate import solve_ivp,cumulative_simpson
from scipy.interpolate import CubicSpline
from evolve import tracked,state
from math import sqrt
rt=sqrt(3.)
par=np.array([-1.,-1.,1.,1.,1.,1.,1.,-1.,1.,1.,-1.])[:,None]
def fd(y,h,order):
    g=np.concatenate((par*y[:,:3][:,::-1],y),axis=1)
    d=np.zeros_like(y)
    if order==6:
        d[:,:-3]=(-g[:,:-6]+9*g[:,1:-5]-45*g[:,2:-4]+45*g[:,4:-2]-9*g[:,5:-1]+g[:,6:])/(60*h)
    else:
        d[:,:-2]=(g[:,1:-4]-8*g[:,2:-3]+8*g[:,4:-1]-g[:,5:])/(12*h)
    return d,g
def oddfd(y,h):
    t=np.r_[-y[:2][::-1],y];d=np.zeros_like(y)
    d[:-2]=(t[:-4]-8*t[1:-3]+8*t[3:-1]-t[4:])/(12*h)
    return d
class Fluid:
    def __init__(self,s,z):
        self.alpha,self.d=(2/3,s) if z=='switch' else (1/3,s/2)
        x=np.linspace(-32,8,18001);D=np.exp(x)
        f,cs=self.rates(D)
        self.enth=CubicSpline(x,cumulative_simpson(cs/(1+f),x=x,initial=0))
        self.lnum=CubicSpline(x,x+cumulative_simpson(-f/(1+f),x=x,initial=0))
    def rates(self,D):
        x=D/self.d
        xx=np.maximum(x,1e-30)
        raw=1-np.log1p(xx)/xx
        p=self.alpha*np.where(xx<1e-4,xx*(.5-xx/3+xx*xx/4-xx**3/5),raw)
        return p,self.alpha*xx/(1+xx)
def interp(y,x,l,h):
    a=(x-l[0])/h;i=np.clip(np.floor(a).astype(int),1,len(l)-3);z=a-i
    return (-z*(z-1)*(z-2)*y[...,i-1]+3*(z+1)*(z-1)*(z-2)*y[...,i]
      -3*(z+1)*z*(z-2)*y[...,i+1]+(z+1)*z*(z-1)*y[...,i+2])/6
def patch(C,fluid,l):
    z,ds,dc,v,L,profile,atm,seed=C
    if profile=='FLRW':
        Y,K=tracked(dc/ds,ds,.45,z);B0,hh,f,p,ld=Y;X=K*np.exp(-2*B0)
        G=np.sqrt(1-X*l*l)
        D=np.exp(ld-4*f/rt); V=3/8*np.expm1(-2*f/rt)**2
        H=2*(D+p*p/2+V)/3
        ini=np.array([l,hh*l,G,1/G,0*l+hh-p/rt,0*l+f,0*l+p,0*l,0*l+H,0*l+ld,0*l])
        sol=solve_ivp(lambda t,y:state(y,ds,z,K)[0]*np.exp(y[2]/rt),[0,1.8],Y,method='DOP853',rtol=2e-13,atol=2e-14,dense_output=True)
        assert sol.success
        def exact(t):
            logb,h,f,p,ld=sol.sol(t);a=np.exp(logb-B0)
            return np.array([a*l,h*a*l,G,a/G,0*l+h-p/rt,0*l+f,0*l+p,0*l,0*l+(h*h+X/(a*a)),0*l+ld,0*l])
        return ini,exact,None
    power=2 if profile=='gauss' else 4
    D=lambda r:atm+dc*np.exp(-(r/L)**power)
    dD=lambda r:-(D(r)-atm)*power/(L**power)*r**(power-1)
    U=lambda r:-v*r*np.exp(-(r/(2*L))**2)
    Up=lambda r:-v*np.exp(-(r/(2*L))**2)*(1-2*(r/(2*L))**2)
    if seed=='screen':
        # Massive flat screened trace of the radial profile; subtract its constant-atmosphere source.
        Satm=atm*(1-3*fluid.rates(atm)[0])/rt
        def S(r):
            d=D(r)
            return d*(1-3*fluid.rates(d)[0])/rt-Satm
        edge=l[-1]+4
        qc=solve_ivp(lambda r,x:[-np.exp(-r)*r*S(r),np.sinh(r)*r*S(r)],
                     [edge,0],[0,0],dense_output=True,rtol=3e-11,atol=6e-14,max_step=.035)
        C0=-qc.y[1,-1];f0=qc.y[0,-1]+Satm;f2=(f0-S(0)-Satm)/3
        def scalar(r):
            if np.ndim(r)==0 and r<1e-4:return f0+f2*r*r/2,f2*r
            f,g=qc.sol(r);g+=C0
            u=(g*np.exp(-r)+f*np.sinh(r))/r
            der=(-g*np.exp(-r)+f*np.cosh(r)-u)/r
            return u+Satm,der
    else:
        f0=f2=0.
        scalar=lambda r:(np.zeros_like(r),np.zeros_like(r))
    def F(r,M):
        ph,phx=scalar(r);N=np.exp(ph/rt);V=(3/8)*np.expm1(-2*ph/rt)**2
        G2=1+U(r)**2-2*M[0]/r
        assert G2>0
        return [r*r*(D(r)/N**4+G2*phx*phx/2+V)]
    ep=min(l[0]*.3,1e-6)
    M=solve_ivp(F,[ep,l[-1]],[F(ep,[0])[0]*ep/3],dense_output=True,rtol=2e-11,atol=2e-14,max_step=.027)
    assert M.success
    mm=M.sol(l)[0];f,fx=scalar(l);G=np.sqrt(1+U(l)**2-2*mm/l);N=np.exp(f/rt)
    DJ=D(l);rP,cs=fluid.rates(DJ);b=G*cs/(1+rP)*dD(l)/DJ
    y=np.array([l,U(l),G,1/G,Up(l),f,0*l,G*fx,2*mm/l**3,np.log(DJ),b])
    rPc,csc=fluid.rates(D(0));N0=np.exp(f0/rt);de=D(0)/N0**4
    V0=3/8*np.expm1(-2*f0/rt)**2;Vp=1.5/rt*np.exp(-4*f0/rt)*np.expm1(2*f0/rt)
    hf2=-2*dc*csc/(L*L*D(0)*(1+rPc)) if power==2 else 0.
    hc=N0*N0*(-v*v-2*de/3+2*V0/3+Vp/rt-2*f2/rt-hf2)
    return y,None,dict(Hc0=float(-v*N0),dHc=float(hc),pressure_part=float(-N0*N0*hf2),scalar_phi0=f0,
                       central_D0=float(D(0)),min_initial_out=float(np.min(U(l)+G-l*G*fx/rt)),
                       max_initial_in=float(np.max(U(l)-G+l*G*fx/rt)))
sgn=np.array([[1.],[-1.]])
def fields(y,fluid,h,order,ko,diag=False,flux=False,project=True,gr=False):
    r,U,G,B,S,f,p,q,H,d,b=y
    N=np.exp(f/rt); A=np.exp(float(fluid.enth(d[0]))-fluid.enth(d));AE=A*N
    W=S+p/rt;a=q/rt-b
    V=3/8*np.expm1(-2*f/rt)**2;Vp=1.5/rt*np.exp(-4*f/rt)*np.expm1(2*f/rt)
    DJ=np.exp(d);pa,cs=fluid.rates(DJ);D=DJ/N**4;P=pa*D
    ep=(p*p+q*q)/2;rho=D+ep+V;pr=P+ep-V;pt=P+(p*p-q*q)/2-V
    dY,Y=fd(y,h,order);sY=dY/B
    L=W+2*U/r-rt*p
    fpi=(2*G/r+a)*q-(W+2*U/r)*p-Vp+(D-3*P)/rt
    if gr:fpi=0.*fpi
    dp=sY[7]+fpi if not flux else oddfd(r*r*q,h)/(B*r*r)+fpi-2*G*q/r
    dq=sY[6]+a*p-W*q
    du=-r*(H/2+pr)+a*G
    dS=-W*W+a*a+H+pr-rho-2*pt-fpi/rt-sY[10]+(sY[7]-(dp-fpi))/rt
    dg=a*U-r*p*q
    dH=-(3*H+2*pr)*U/r+2*G*p*q/r
    if project:
        sUr=G*(W-U/r)/r-p*q
    else:
        sUr=(sY[1]-U*sY[0]/r)/r
    sL=sY[4]+2*sUr-2*sY[6]/rt
    sc=b*(1+pa)/(1+DJ/fluid.d)
    db=-cs*sL-sc*L-a*cs*L-W*b
    rhs=AE*np.array([U,du,dg,W*B,dS,p,dp,dq,dH,-(1+pa)*L,db])
    if ko:
        W6=Y[:,:-6]-6*Y[:,1:-5]+15*Y[:,2:-4]-20*Y[:,3:-3]+15*Y[:,4:-2]-6*Y[:,5:-1]+Y[:,6:]
        rhs[:,:-3]+=ko*(AE/B)[:-3]*W6/(64*h)
    rhs[:,-3:]=0
    if not diag:return rhs,AE/B
    C=np.array([H+2*(W*U-sY[2])/r-2*rho, sY[1]-W*G+r*p*q, sY[0]-G,sY[5]-q,
                1+U*U-G*G-H*r*r,cs/(1+pa)*sY[9]-b,
                oddfd(H*r**3/2,h)/B-r*r*(rho*G-p*q*U)])
    Y=U-r*p/rt+sgn*(G-r*q/rt)
    g=p+sgn*q; kE=W+sgn*a; kJ=N*(W-p/rt-sgn*b)
    lg=dp+sgn*(dq+sY[6])+sY[7]
    opt=-AE*r*(D+P+4*g*g/3+(lg-kE*g)/rt)
    z=N*(U/r-p/rt)
    return C,Y,AE/B,A*kJ,opt,z,DJ,pa,cs,N,AE
def compute_center_geom(y,l,fluid,gr,hc,rhs):
    r,U,G,B,S,f,p,q,H,d,b=y
    x=l[:6]**2
    N0=float(np.exp(np.polynomial.polynomial.polyfit(x,f[:6],2)[0]/rt))
    a0=float(np.polynomial.polynomial.polyfit(x,(B[:6]/np.exp(f[:6]/rt)),2)[0])
    J2=np.polynomial.polynomial.polyfit(x,(G-r*q/rt)[:6],2)[1]
    b_slope=np.polynomial.polynomial.polyfit(x,b[:6]/l[:6],2)[0]
    hrhs=np.exp(f[:6]/rt)*(rhs[1,:6]/r[:6]-U[:6]*rhs[0,:6]/r[:6]**2-rhs[6,:6]/rt
                       +(U[:6]/r[:6]-p[:6]/rt)*rhs[5,:6]/rt)
    rhsd=np.polynomial.polynomial.polyfit(x,hrhs,2)[0]
    h2=np.polynomial.polynomial.polyfit(x,fluid.enth(d[:6]),2)[1]
    spatial=-12*J2/(a0*a0)
    lap_h=6*h2/(a0*a0)
    dc=float(np.exp(np.polynomial.polynomial.polyfit(x,d[:6],2)[0]))
    ricci=2*dc*(1-3*fluid.rates(dc)[0]) if gr else 3*(N0*N0-1)
    curv=(ricci-spatial)/6-2*hc*hc
    return dict(spatial=float(spatial),ricci=float(ricci),pressure_part=float(-lap_h/3),curvature_part=float(curv),
                Hdot_pred=float(curv-lap_h/3),Hdot_rhs=float(rhsd),pressure_from_b=float(-N0*b_slope/a0))
def simulate(case,N=600,Lout=5.2,tstop=1.,order=4,ko=.22,cfl=.28,flux=False,project=True,rays=True,jump=.30,gr=False,ray_at=.12):
    z,ds,*_=case
    if gr:assert case[-1]=="zero" and case[-3]!="FLRW"
    fl=Fluid(ds,z);h=Lout/N;l=(.5+np.arange(N))*h
    y,exact,init=patch(case,fl,l);ini=y.copy()
    if gr:
        DJ=init['central_D0'];pp=fl.rates(DJ)[0]*DJ
        init.update(dHc_R2=init['dHc'],dHc=init['dHc']+(DJ-3*pp)/3)
    # CP112 uses a causal interior with a tested slack buffer, not an exterior vacuum.
    reach=1.36 if exact is None else .8
    ok=l<reach;j=(l>=.035)&ok;outer=l>=reach
    c0=fl.lnum(ini[9])+np.log(ini[3])+2*np.log(ini[0])-rt*ini[5]
    t=0.;record=[];low=1.;speed=0.;anti=-1e99;trapped=None;ctr=None;two=None;cross=None;minin=0.
    boundary_travel=0.;affmax=0.;next=0.;ray_done=False;rayfinal=None
    rd=None;r0=None;ray_start=None;ray_end=None
    start=[.30,.45,.59,.72]
    def evo(yy,v):
        if v is None:
            d,V=fields(yy,fl,h,order,ko,False,flux,project,gr);return d,None,V
        zq=fields(yy,fl,h,order,ko,True,flux,project,gr)
        d,V=fields(yy,fl,h,order,ko,False,flux,project,gr)
        kk=np.stack([interp(zq[3][i],v[0,i],l,h) for i in (0,1)])
        op=np.stack([interp(zq[4][i],v[0,i],l,h) for i in (0,1)])
        return d,np.array([sgn*interp(V,v[0],l,h),-kk,np.exp(v[1])*op]),V
    def center(q,Nf):
        zc=q[:5]
        return float(np.polynomial.polynomial.polyfit(l[:5]**2,zc,2)[0])
    def read():
        nonlocal affmax,rayfinal,anti,trapped,ctr,two,cross,minin,ray_start,rd,r0,ray_done,ray_end
        C,Y,V,K,O,Z,DD,ppa,cs,F,_=fields(y,fl,h,order,ko,True,flux,project,gr)
        hc=center(Z,F);tau=DD[0]*(1-3*ppa[0])
        n0=compute_center_geom(y,l,fl,gr,hc,fields(y,fl,h,order,ko,False,flux,project,gr)[0])
        YY=Y[:,ok]
        anti=max(anti,float(max(np.min(YY,axis=0))))
        if np.min(np.max(YY,axis=0))<0 and trapped is None:trapped=t
        if max(np.min(YY,axis=0))>0 and two is None:two=t
        if hc>0 and ctr is None:ctr=t
        if tau<0 and cross is None:cross=t
        if rays and not ray_done and t>=ray_at-1e-12:
            ray_done=True
            rd=np.array([np.tile(start,(2,1)),np.zeros((2,len(start))),np.zeros((2,len(start)))])
            r0=np.stack([interp(Y[i],rd[0,i],l,h) for i in (0,1)])
            ray_start=dict(t=t,l=rd[0].tolist(),Y=r0.tolist(),physical=(interp(y[0]/F,rd[0],l,h)).tolist())
        res=dict(t=t,Hc=hc,geometry_center=n0,centerD=float(DD[0]),centerTrace=float(tau),centerF=float(F[0]**2),
          Cmax=np.max(abs(C[:,j]),axis=1).tolist(),Ccenter=np.max(abs(C[:,ok]),axis=1).tolist(),
          BJ_min=float(min((y[3]/F)[ok])),min_Yout=float(min(Y[0,ok])),max_Yin=float(max(Y[1,ok])),
          max_anti=float(max(np.min(YY,axis=0))),margin=Lout-reach-boundary_travel,
          baryon=float(np.max(abs((fl.lnum(y[9])+np.log(y[3])+2*np.log(y[0])-rt*y[5]-c0)[ok]))))
        if exact is not None:
            z=exact(t);res['exact_error']=np.max(abs(y[:,j]-z[:,j]),axis=1).tolist()
        if rd is not None:
            yf=np.stack([interp(Y[i],rd[0,i],l,h) for i in (0,1)])
            er=np.exp(rd[1])*yf-r0-rd[2]
            affmax=max(affmax,float(np.max(abs(er))))
            rayfinal=dict(t=t,l=rd[0].tolist(),direct=(np.exp(rd[1])*yf-r0).tolist(),ledger=rd[2].tolist(),closure=affmax)
            if min(rd[0].ravel())<.035 or max(rd[0].ravel())>reach-.03:ray_end=t;rd=None
            res['affine']=rayfinal
        record.append(res)
        return V,hc
    V,hc=read();next=.02
    ttest=h*1.7;fdcenter=None
    failure=None
    while t<tstop-1e-12:
        jj=int(np.argmax(abs(np.diff(y[9])))); maxjump=float(abs(y[9,jj+1]-y[9,jj]))
        if maxjump>jump:
            why='gradient resolution'; failure=dict(x=float(l[jj]),jump=maxjump,inside=bool(l[jj]<reach),r=float(y[0,jj]/np.exp(y[5,jj]/rt)));break
        if Lout-reach-boundary_travel<.15:why='causal buffer';break
        if min(y[3,ok]/np.exp(y[5,ok]/rt))<.19:why='radial metric floor';break
        if max(np.abs(y[4,ok]))>16:why='gradient floor';break
        dt=min(tstop-t,cfl*h/max(V))
        if t<next:dt=min(dt,next-t)
        if fdcenter is None and t<ttest:dt=min(dt,ttest-t)
        if rd is not None and (np.min(rd[0])<.065 or np.max(rd[0])>reach-.08):
            read();ray_end=t;rd=None
        prev=y.copy();oldrd=None if rd is None else rd.copy();oldtime=t
        d1,p1,V1=evo(y,rd)
        d2,p2,V2=evo(y+dt*d1/2,None if rd is None else rd+dt*p1/2)
        d3,p3,V3=evo(y+dt*d2/2,None if rd is None else rd+dt*p2/2)
        d4,p4,V4=evo(y+dt*d3,None if rd is None else rd+dt*p3)
        y+=dt*(d1+2*d2+2*d3+d4)/6
        if rd is not None:rd+=dt*(p1+2*p2+2*p3+p4)/6
        if not np.isfinite(y).all() or min(y[0])<=0 or min(y[3])<=0:
            bad=~np.isfinite(y).all(axis=0)|(y[0]<=0)|(y[3]<=0)
            jj=int(np.argmax(bad))
            failure=dict(x=float(l[jj]),inside=bool(l[jj]<reach),jump=maxjump,attempted_dt=dt)
            y=prev;rd=oldrd;t=oldtime
            why='rejected invalid step';break
        V=V4;t+=dt
        boundary_travel+=dt*max(float(max(Q[outer])) for Q in (V1,V2,V3,V4))
        if fdcenter is None and t>=ttest-1e-12:
            q=fields(y,fl,h,order,ko,True,flux,project,gr)
            fdcenter=(center(q[5],q[9])-hc)/t
        if t>=next-1e-11:
            read();next+=.02

    else:why='planned duration'
    if t>record[-1]['t']+1e-12:read()
    return dict(case=case,N=N,Lout=Lout,end=t,why=why,failure=failure,jump=jump,order=order,ko=ko,flux=flux,project=project,gr=gr,ray_at=ray_at,
                initial=init,central_fd=fdcenter,affine_closure=affmax,ray_start=ray_start,ray_final=rayfinal,ray_end=ray_end,
                first_center_positive=ctr,first_trapped=trapped,first_anti=two,first_center_negative_trace=cross,
                max_anti=anti,records=record)
