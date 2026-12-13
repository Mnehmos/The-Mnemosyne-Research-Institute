"""CP108 regular-center comoving scalar/dust. Python + NumPy/SciPy."""
import json
import numpy as np
from scipy.integrate import solve_ivp
from screened_initial import calc,edge
from infall_initial import solve as solve_infall
rt=np.sqrt(3.)
import os
KO=float(os.environ.get('CP109_KO','0.18'))
FLUX=os.environ.get('CP109_FLUX','1')=='1'
parity=np.array([-1,-1,1,1,1,1,1,-1,1])[:,None]
def der(y,h):
    u=np.concatenate((y[:,:2][:,::-1]*parity,y),axis=1)
    d=np.zeros_like(y)
    d[:,:-2]=(u[:,:-4]-8*u[:,1:-3]+8*u[:,3:-1]-u[:,4:])/(12*h)
    return d
def dscalar(y,h,sgn=1):
    u=np.r_[sgn*y[:2][::-1],y]
    d=np.zeros_like(y); d[:-2]=(u[:-4]-8*u[1:-3]+8*u[3:-1]-u[4:])/(12*h)
    return d
def make(l,m,w,P,kind):
    if kind=='flat':
        r,p,ph,q,D=l,1+0*l,0*l,0*l,0*l
        L=1.
    elif kind=='gr':
        L=.69
        def f(s,Y):
            r,p=Y
            return [p,(1-p*p)/(2*r)-r*(1.5*edge((L-s)/w)[0])]
        a=1e-6
        r,p=solve_ivp(f,(a,l[-1]),[a-a**3/6,1-a*a/2],rtol=3e-13,atol=2e-15,dense_output=True).sol(l)
        ph=q=0*l;D=1.5*edge((L-l)/w)[0]
    else:
        # Center spherical initial data, top-hat core plus smooth taper. Sequence stays away from neck.
        src, out=calc(m,w,P,prev=None,tol=8e-10,eps=1e-6,outer=34)
        L=src.p[0]; Rvac=4+out['outer']/m; a=L-w
        y=np.zeros((4,len(l))); i=l<a;j=(l>=a)&(l<L);k=l>=L
        y[:,i]=src.sol((l[i]-out['eps'])/(a-out['eps']))[:4]
        y[:,j]=src.sol((l[j]-a)/w)[4:8]
        y[:,k]=src.sol((l[k]-L)/Rvac)[8:]
        r,p,f,fl=y;Eq=rt/2*np.log1p(1/m**2);ph=Eq*f;q=Eq*fl
        D=1.5*edge((L-l)/w)[0]*np.exp(-4*ph/rt)
    H=(1-p*p)/r**2
    # Override cancellation-sensitive origin samples by integrating the mass constraint in the central core.
    if kind!='flat':
        i=l<min((L-w)*.30,.08)
        # Match the even center series from the regular source data; leave input mass elsewhere unchanged.
        if kind=='gr':H[i]=1.
        else:
            coef=np.polynomial.polynomial.polyfit(l[(l>.008)&i]**2,H[(l>.008)&i],4)
            H[l<.008]=np.polynomial.polynomial.polyval(l[l<.008]**2,coef)
    assert min(p)>0 and min(p-r*q/rt)>0
    return np.array([r,0*l,p,1+0*l,0*l,ph,0*l,q,H]),D,L
def fields(y,ini,D0,m,h,kind,diag=False):
    r,U,G,B,S,f,p,q,H=y
    L=np.exp(f/rt); W=S+p/rt;a=q/rt
    V=3*m*m/8*np.expm1(-2*f/rt)**2;Vp=1.5*m*m/rt*np.exp(-4*f/rt)*np.expm1(2*f/rt)
    D=D0*(ini[0]/r)**2*np.exp(-(f-ini[5])/rt)*ini[3]/B
    ep=(p*p+q*q)/2; press=ep-V
    ysp=der(y,h)/B
    F=(2*G/r+a)*q-(W+2*U/r)*p-Vp+D/rt
    if kind=='gr':F=0*F
    dp=(dscalar(r*r*q,h,-1)/(B*r*r)+F-2*G*q/r) if FLUX else ysp[7]+F
    dq=ysp[6]+a*p-W*q
    dU=-r*(H/2+press)+a*G
    dS=-W*W+a*a+H-D-p*p+q*q-F/rt
    dG=a*U-r*p*q
    dH=-(3*H+2*press)*(U/r)+2*G*p*(q/r)
    rhs=L*np.array([U,dU,dG,W*B,dS,p,dp,dq,dH])
    if KO and kind!='gr':
        g=np.concatenate((y[:,:3][:,::-1]*parity,y),axis=1)
        # Six-point derivative in the 7-point dissipation stencil; negative Fourier sign.
        D6=g[:,:-6]-6*g[:,1:-5]+15*g[:,2:-4]-20*g[:,3:-3]+15*g[:,4:-2]-6*g[:,5:-1]+g[:,6:]
        rhs[:,:-3]+=KO*(L/B)[:-3]*D6/(64*h)
    if kind=='gr':rhs[5:8]=0
    # On the boundary a smooth frozen layer stays outside the numerical report's past light cones.
    rhs[:,-2:]=0
    if not diag:return rhs
    Hc=H+2*(W*U-ysp[2])/r-2*(D+ep+V)
    Pc=ysp[1]-W*G+r*p*q
    Cr=ysp[0]-G;Cf=ysp[5]-q;Cm=1+U**2-G**2-H*r**2
    M=r**3*H/2
    CfM=dscalar(M,h,-1)/B-r*r*((D+ep+V)*G-p*q*U)
    J=G-r*q/rt;Z=U-r*p/rt;yy=np.array([Z+J,Z-J]);k=L*S
    g=np.array([p+q,p-q]);ka=W+np.array([a,-a])
    dg=np.array([dp+dq+ysp[6]+ysp[7],dp-dq-ysp[6]+ysp[7]])
    opt=-L*r*(D+4*g*g/3+(dg-ka*g)/rt)
    return (Hc,Pc,Cr,Cf,Cm,CfM),yy,L/B,k,opt,D,Z
def interp(y,x,l,h):
    a=(x-l[0])/h;i=np.clip(np.floor(a).astype(int),1,len(l)-3);z=a-i
    return (-z*(z-1)*(z-2)*y[...,i-1]+3*(z+1)*(z-1)*(z-2)*y[...,i]
      -3*(z+1)*z*(z-2)*y[...,i+1]+(z+1)*z*(z-1)*y[...,i+2])/6
def exactGR(ini,t):
    r0=ini[0];H=ini[-1]; c=1/(2*np.sqrt(H));v=t/(2*c)
    for _ in range(13):v-=(v+np.sin(v)-t/c)/(1+np.cos(v))
    R=r0*(1+np.cos(v))/2
    U=-r0*np.sqrt(np.maximum(H*(r0/R-1),0.))
    return R,U
def simulate(kind,m,w,P,N=2400,Lout=5.6,tstop=1.35,cfl=.28,hubble=0.,floor=.21,initializer=None,launch_arg=None,gr_exact_fn=None):
    h=Lout/N;l=(.5+np.arange(N))*h
    if initializer is not None:ini,D0,Lb,initial_info=initializer(l)
    else:ini,D0,Lb=(solve_infall(l,m,w,P,hubble) if kind=="infall" else make(l,m,w,P,kind));initial_info=None
    scale=initial_info.pop("shell_scale",np.ones_like(l)) if initial_info else np.ones_like(l)
    y=ini.copy()
    t=0.;records=[]; reach=max(2.75,Lb+.40); safe=l<reach;central=(l>.025)&(l<reach)
    core=l<Lb; outer=(l>reach);first_trap=None;first_trap_ef=None
    minBJ=1.;speedmax=1.;maxspeed_boundary=1.;exit_reason="planned time"
    maxanti=-np.inf; maxcore_rate=-np.inf;ray=None;r0=None;ray_started=False;ray_end=None
    sign=np.array([[1],[-1]])
    trap_prev=None;edge_one=None;trap_geom=None;edge0=interp(y[0]*np.exp(-y[5]/rt),Lb,l,h); Mb_profile=np.r_[0,np.cumsum((D0*ini[0]**2*ini[3]*np.exp(ini[5]/rt))[:-1]+(D0*ini[0]**2*ini[3]*np.exp(ini[5]/rt))[1:])]*h/2
    def curves(yy,s):
        o,rate,k,opt=yy[1:5]
        dd=sign*interp(rate,s[0],l,h)
        kd=-interp(k,s[0],l,h)
        vv=np.stack([interp(opt[i],s[0,i],l,h) for i in (0,1)])
        return np.array([dd,kd,np.exp(s[1])*vv])
    def stage(z,s):
        d=fields(z,ini,D0,m,h,kind)
        if s is None:return d,None
        return d,curves(fields(z,ini,D0,m,h,kind,True),s)
    def start_rays():
        ds=np.linspace(-.10,.10,9)
        z=Lb+ds
        q=fields(y,ini,D0,m,h,kind,True)[1]
        c=np.stack([interp(q[i],z,l,h) for i in (0,1)])
        return np.stack([np.tile(z,(2,1)),np.zeros((2,len(z))),np.zeros((2,len(z)))]),c
    def snap_event():
        return [max(np.abs(z[central])) for z in fields(y,ini,D0,m,h,kind,True)[0]]
    def snap(pos):
        R,yy,speed,k,opt,D,Z=fields(y,ini,D0,m,h,kind,True)
        bj=scale*y[3]/np.exp(y[5]/rt)
        closure=max(abs(y[0,0]/l[0]/y[3,0]-1),abs(y[2,0]-1))
        res=dict(t=t,outer_coord=Lb,bjmin=float(bj[safe].min()),max_D=float(D[safe].max()),
             origin_closure=closure,center_scale=float(y[0,0]/l[0]/np.exp(y[5,0]/rt)),
             center_rate=float(Z[0]/l[0]),constraint=[max(np.abs(z[central])) for z in R],
             center_constraint=[max(np.abs(z[l<.025])) for z in R],
             edge_R=float(interp(y[0]/np.exp(y[5]/rt),Lb,l,h)), origin_phi=float(interp(y[5],0.,l,h)),
             ADM_proxy=float(y[-1,-3]*y[0,-3]**3/2), y_at_edge=[float(interp(yy[i],Lb,l,h)) for i in (0,1)])
        if kind=='gr':
            rr,uu=exactGR(ini,t) if gr_exact_fn is None else gr_exact_fn(ini,t)
            res['gr_exact_error']=[max(abs(rr[safe]-y[0,safe])),max(abs(uu[safe]-y[1,safe]))]
        if ray is not None:
            q=np.stack([interp(yy[i],ray[0,i],l,h) for i in (0,1)])
            err=np.exp(ray[1])*q-r0-ray[2]
            res.update(ray_l=ray[0].tolist(),ray_y=q.tolist(),ray_optical=ray[2].tolist(),
                       ray_err=float(max(abs(err).ravel())))
        records.append(res)
    snap(0); oldstep=0;next_out=.06
    launch=launch_arg if launch_arg is not None else (.80 if kind in ("screen","infall") else .61)
    while t<tstop-1e-12:
        speeds=np.exp(y[5]/rt)/y[3];bj=scale*y[3]/np.exp(y[5]/rt)
        if min(bj[safe])<floor:
            exit_reason="radial volume safety floor";break
        if max(speeds/scale)>1.33/floor:
            exit_reason="coordinate light speed safety stop";break
        if not ray_started and edge_one is not None and t>=edge_one+.46 and Lb>.55:
            ray,r0=start_rays();ray_started=True
        if ray is not None and (np.min(ray[0])<.06 or np.max(ray[0])>reach-.15):
            snap(oldstep);ray_end=t;ray=None
        dt=min(tstop-t,cfl*h/max(speeds),next_out-t if t<next_out-1e-12 else tstop-t)
        
        d1,e1=stage(y,ray)
        if ray is None:
            d2,_=stage(y+dt*d1/2,None);d3,_=stage(y+dt*d2/2,None);d4,_=stage(y+dt*d3,None)
        else:
            d2,e2=stage(y+dt*d1/2,ray+dt*e1/2);d3,e3=stage(y+dt*d2/2,ray+dt*e2/2);d4,e4=stage(y+dt*d3,ray+dt*e3)
            ray+=dt*(e1+2*e2+2*e3+e4)/6
        y+=dt*(d1+2*d2+2*d3+d4)/6;t+=dt
        S=y[2]-y[0]*y[7]/rt;Z=y[1]-y[0]*y[6]/rt
        anti=np.max((Z-np.abs(S))[safe]);trap=np.min((Z+np.abs(S))[safe])
        edge1=interp(y[0]*np.exp(-y[5]/rt),Lb,l,h)
        if edge_one is None and edge1<=1 and edge0>1:
            edge_one=float(t-dt*(edge1-1)/(edge1-edge0))
        if first_trap is None and trap<0:
            first_trap=t if trap_prev is None else t-dt*trap/(trap-trap_prev)
            i=int(np.argmin(np.where(safe,Z+np.abs(S),np.inf)))
            trap_geom=dict(R=float(y[0,i]*np.exp(-y[5,i]/rt)),r0=float(l[i]),edge_R=float(edge1),
                           Mb=float(Mb_profile[i]),incoming=float(Z[i]-S[i]),
                           constraints=[float(v) for v in snap_event()])
        edge0=edge1
        if first_trap_ef is None and min((y[1]+abs(y[2]))[safe])<0:first_trap_ef=t
        trap_prev=trap
        maxanti=max(maxanti,anti)
        maxcore_rate=max(maxcore_rate,float(max(Z[core]/l[core])))
        minBJ=min(minBJ,float(min(bj[safe])))
        speedmax=max(speedmax,float(max(speeds)));maxspeed_boundary=max(maxspeed_boundary,float(max(speeds[outer])))
        if t>=next_out-1e-12:
            snap(oldstep);next_out+=.06;oldstep+=1
        if not np.isfinite(y).all() or min(y[0])<=0:raise RuntimeError('numerical degeneration')
    if abs(records[-1]['t']-t)>1e-12:snap(oldstep)
    ff=np.exp(-y[5]/rt)
    jj=int(np.argmin(np.where(safe,scale*y[3]*ff,np.inf)))
    Dnow=fields(y,ini,D0,m,h,kind,True)[5]
    near=dict(r0=float(l[jj]),R=float((y[0]*ff)[jj]),Mb=float(Mb_profile[jj]),
              D_E=float(Dnow[jj]),J=float((y[2]-y[0]*y[7]/rt)[jj]),BJ=float((scale*y[3]*ff)[jj]),
              min_outgoing=float(np.min((Z+abs(S))[safe])),min_EF_outgoing=float(np.min((y[1]+abs(y[2]))[safe])))

    assert maxspeed_boundary*t<Lout-reach-.08
    return dict(initial_info=initial_info,kind=kind,m=m,w=w,P=P,N=N,Lout=Lout,cfl=cfl,Lb=Lb,end=t,exit=exit_reason,
       hubble=hubble,floor=floor,ray_end=ray_end,initial_min_G=float(min(ini[2][safe])),initial_min_J=float(min((ini[2]-ini[0]*ini[7]/rt)[safe])),initial_min_Yout=float(min((ini[1]-ini[0]*ini[6]/rt+ini[2]-ini[0]*ini[7]/rt)[safe])),
       near_stop=near,edge_one=edge_one,trap_geom=trap_geom,trapped=first_trap,trapped_EF=first_trap_ef,max_anti=maxanti,max_core_rate=maxcore_rate,
       minimum_BJ=minBJ,max_speed=speedmax,max_outer_speed=maxspeed_boundary,records=records)
