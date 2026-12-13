"""CP107: Python 3, NumPy/SciPy. Run OPENBLAS_NUM_THREADS=1 python evolve.py."""
import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from screened_initial import calc,edge
ROOT=np.sqrt(3.)
def initial(l,w,excess):
    m=2.
    L0=np.sqrt(1.) # GR curvature radius unit
    ptab=[r for r in json.load(open('cp106-reference.json'))['rows'] if r['m']==m and r['width']==w][0]
    P=ptab['P']+excess
    z=None
    for f in (.4,.18,.05,0.,P/2,P):z,d=calc(m,w,f,z)
    # Map all three CP106 segments into their proper-radius coordinates.
    L=z.p[0];cut=L-w; eps=d['eps']; vac=4+d['outer']/m
    vals=np.zeros((4,len(l)))
    a=l<cut;b=(l>=cut)&(l<L);c=l>=L
    vals[:,a]=z.sol((l[a]-eps)/(cut-eps))[:4]
    vals[:,b]=z.sol((l[b]-cut)/w)[4:8]
    vals[:,c]=z.sol((l[c]-L)/vac)[8:]
    r,p,f,fl=vals
    eq=ROOT/2*np.log1p(1/m**2);ph=eq*f;q=eq*fl
    D=1.5*edge((L-l)/w)[0]*np.exp(-4*ph/ROOT)
    y=np.array([r,0*l,p,1+0*l,0*l,ph,0*l,q])
    center=d['minimum_l']
    assert min(p-r*q/ROOT)>0.
    a=d['minimum']; r1,p1,q1,phi1,D1=[a[k] for k in ['r','p','q','phi','D']]
    H1=(1-p1*p1)/r1**2;W1=H1+q1*q1-D1
    Vp1=1.5*m*m/ROOT*np.exp(-4*phi1/ROOT)*np.expm1(2*phi1/ROOT)
    qp=Vp1-D1/ROOT-2*p1*q1/r1
    A2=np.exp(2*phi1/ROOT)*(a['A4']/2-2*W1*q1*q1/ROOT+q1*q1*qp/3)
    return y,D,center,L,A2
def control(l,kind):
    if kind=='flat':
        y=np.array([l,0*l,1+0*l,1+0*l,0*l,0*l,0*l,0*l])
        return y,0*l,1.5,1.
    def D(s):return 1.5*edge((.87-s)/.19)[0]
    def ode(s,y):
        r,p=y;return [p,(1-p*p)/(2*r)-r*D(s)]
    ep=4e-6
    r,p=solve_ivp(ode,(ep,l[-1]),[ep-ep**3/6,1-ep**2/2],rtol=4e-13,atol=1e-14,dense_output=True).sol(l)
    return np.array([r,0*l,p,1+0*l,0*l,0*l,0*l,0*l]),D(l),1.5,.87
def deriv(y,h):
    d=np.zeros_like(y)
    d[...,2:-2]=(y[...,:-4]-8*y[...,1:-3]+8*y[...,3:-1]-y[...,4:])/(12*h)
    return d
def get(y,init,D0,m,h,fields=False,gr=False):
    r,u,G,B,S,phi,p,q=y
    L=np.exp(phi/ROOT); W=S+p/ROOT; a=q/ROOT
    mass=r*(1+u*u-G*G)/2
    V=3*m*m/8*np.expm1(-2*phi/ROOT)**2
    Vp=1.5*m*m/ROOT*np.exp(-4*phi/ROOT)*np.expm1(2*phi/ROOT)
    D=D0*(init[0]/r)**2*np.exp(-(phi-init[5])/ROOT)/B
    e=(p*p+q*q)/2
    z=deriv(y,h)/B
    dtp=z[7]+(2*G/r+a)*q-(W+2*u/r)*p-Vp+D/ROOT
    if gr:dtp=0*p
    dts=-W*W+a*a+2*mass/r**3-D-p*p+q*q-(dtp-z[7])/ROOT
    dtu=-mass/r**2-r*(e-V)+a*G
    dtG=a*u-r*p*q
    dtq=z[6]+a*p-W*q
    state_rhs=L*np.array([u,dtu,dtG,W*B,dts,p,dtp,dtq])
    if gr:
        state_rhs[5:]=0
    state_rhs[:,:2]=0;state_rhs[:,-2:]=0
    if not fields:return state_rhs
    H=2*mass/r**3+2*(W*u-z[2])/r-2*(D+e+V)
    P=z[1]-W*G+r*p*q
    Cg=z[0]-G;Cp=z[5]-q
    Msp=deriv(mass,h)/B-r*r*((D+e+V)*G-p*q*u)
    J=G-r*q/ROOT; Z=u-r*p/ROOT; yy=np.array([Z+J,Z-J])
    gg=np.array([p+q,p-q]); kappa=W+np.array([a,-a]); lgg=np.array([dtp+dtq+z[6]+z[7],dtp-dtq-z[6]+z[7]])
    opt=-L*r*(D+4*gg**2/3+(lgg-kappa*gg)/ROOT)
    phi_nn=dtp-a*q
    return (H,P,Cg,Cp,Msp),yy,L/B,L*S,opt,phi_nn,mass,D
def interp(z,ell,l,h):
    u=(ell-l[0])/h
    i=np.clip(np.floor(u).astype(int),1,len(l)-3);a=u-i
    return (-a*(a-1)*(a-2)*z[...,i-1]+3*(a+1)*(a-1)*(a-2)*z[...,i]
           -3*(a+1)*a*(a-2)*z[...,i+1]+(a+1)*a*(a-1)*z[...,i+2])/6
def gr_exact(y,t):
    r0=y[0]; M0=r0*(1-y[2]**2)/2
    c=np.sqrt(r0**3/(8*M0)); A=np.minimum(t/(2*c),1.0)
    for _ in range(12):A-=(A+np.sin(A)-t/c)/(1+np.cos(A))
    rr=r0*(1+np.cos(A))/2
    U=-np.sqrt(np.maximum(2*M0*(1/rr-1/r0),0.))
    return rr,U
def run(kind,N,w=.15,excess=.012,tend=.36,lo=.24,hi=3.18,cfl=.34):
    l=np.linspace(lo,hi,N)
    A2=None
    h=l[1]-l[0];m=2.
    if kind=='screen':
        y0,D0,c,surface,A2=initial(l,w,excess)
    else:y0,D0,c,surface=control(l,kind)
    y=y0.copy()
    # Annular outer and inner boundary ghost values are fixed; report only strictly interior causal region.
    mstep=int(np.ceil(tend/(cfl*h)));dt=tend/mstep
    ell=c+np.linspace(-.125,.125,13)
    st=np.stack([np.tile(ell,(2,1)),np.zeros((2,len(ell))),np.zeros((2,len(ell)))])
    signs=np.array([[1],[-1]])
    t=0.;times=[]; early=[];safe=(l>.79)&(l<2.63)
    check_speed=1.35
    assert tend*check_speed<min(l[safe][0]-l[0],l[-1]-l[safe][-1])-.035
    cons,yy,vv,k,opt,A,M,D=get(y,y0,D0,m,h,True,kind=='gr')
    initopt=np.stack([interp(yy[i],ell,l,h) for i in (0,1)])
    def stage(q,s):
        d=get(q,y0,D0,m,h,False,kind=='gr')
        _,_,speed,kk,op,_,_,_=get(q,y0,D0,m,h,True,kind=='gr')
        sdot=signs*interp(speed,s[0],l,h)
        gdot=-interp(kk,s[0],l,h)
        bd=np.stack([interp(op[i],s[0,i],l,h) for i in (0,1)])
        return d,np.array([sdot,gdot,bd*np.exp(s[1])])
    targets=np.linspace(0.,tend,13)
    pos=0; errors=[]; minB=1.;mspeed=0.;earliest_trap=None;max_anti=-1e99
    old_trap=None
    first_root=None
    vmax_anti=-np.inf
    maxres=np.zeros(5)
    phase_cross=np.zeros(2,dtype=int)
    def snap():
        nonlocal earliest_trap,max_anti,minB,mspeed
        cons,yy,speed,k,opt,A,M,D=get(y,y0,D0,m,h,True,kind=='gr')
        itr=np.stack([interp(yy[i],st[0,i],l,h) for i in (0,1)])
        err=(itr*np.exp(st[1])-initopt)-st[2]
        ray_ok=(st[0]>.77).all() and (st[0]<2.65).all()
        assert ray_ok
        anti=np.max(np.min(yy[:,safe],axis=0));trap=np.min(np.max(yy[:,safe],axis=0))
        max_anti=max(max_anti,anti)
        if trap<0 and earliest_trap is None:earliest_trap=t
        minB=min(minB,float(y[3,safe].min()));mspeed=max(mspeed,float(speed[safe].max()))
        assert minB>.65 and mspeed<check_speed
        diag=dict(t=t,anti=anti,trap=trap,conditional_constraint_max=[max(abs(x[safe])) for x in cons],
                 max_affine_error=max(np.abs(err).ravel()),ray_y=itr.tolist(),running_affine_budget=st[2].tolist(),
                 ray_locations=st[0].tolist(),ray_inv_affine=st[1].tolist(),
                 sphere_A=float(interp(A,c,l,h)),local_y=[float(interp(yy[i],c,l,h)) for i in (0,1)],
                 safe_min_B=minB,safe_max_speed=mspeed)
        if kind=='gr':
            rr,U=gr_exact(y0,t)
            diag['gr_radius_error']=max(abs(rr[safe]-y[0,safe]))
            diag['gr_velocity_error']=max(abs(U[safe]-y[1,safe]))
        times.append(diag)
    snap();pos=1
    old_trap=times[-1]["trap"];vmax_anti=times[-1]["anti"]
    for i in range(mstep):
        d1,r1=stage(y,st);d2,r2=stage(y+dt/2*d1,st+dt/2*r1)
        d3,r3=stage(y+dt/2*d2,st+dt/2*r2);d4,r4=stage(y+dt*d3,st+dt*r3)
        y+=dt*(d1+2*d2+2*d3+d4)/6;st+=dt*(r1+2*r2+2*r3+r4)/6;t=(i+1)*dt
        J=y[2]-y[0]*y[7]/ROOT; Z=y[1]-y[0]*y[6]/ROOT
        anti=np.max((Z-np.abs(J))[safe]);trap=np.min((Z+np.abs(J))[safe])
        vmax_anti=max(vmax_anti,anti)
        if first_root is None and trap<0 and old_trap>=0:
            first_root=t-dt*trap/(trap-old_trap)
        old_trap=trap
        if kind=='screen' and len(early)<3 and t>=([.002,.004,.008][len(early)]-.5*dt):
            _,_,_,_,_,A,_,_=get(y,y0,D0,m,h,True)
            _,_,_,_,_,A0,_,_=get(y0,y0,D0,m,h,True)
            early.append(dict(time=t,ratio=(interp(A,c,l,h)-interp(A0,c,l,h))/t**2))
        ns=np.exp(y[5]/ROOT)/y[3]
        assert (np.max(ns)<check_speed and y[3].min()>.65)
        if pos<len(targets) and t>targets[pos]-.5*dt-1e-13:snap();pos+=1
    assert len(times)==len(targets)
    if kind=='flat':assert np.max(abs(y-y0))<1e-11
    if kind=='gr':assert max(x['gr_radius_error'] for x in times)<1e-9
    if kind=='screen':
        assert vmax_anti<0 and earliest_trap is not None and first_root is not None
    return dict(kind=kind,N=N,w=w,excess=excess,surface=surface,center=c,tend=tend,
      tsteps=mstep,lo=lo,hi=hi,cfl=cfl,max_grid_min_slope=vmax_anti,earliest_diagnostic_trap=earliest_trap,
      interpolated_first_grid_trap=first_root,early_A2_prediction=A2,early=early,
      max_constraints_all_diagnostic_times=np.max([x['conditional_constraint_max'] for x in times],axis=0).tolist(),
      max_affine_residual_over_diagnostics=max(x['max_affine_error'] for x in times),history=times)
def main():
    data=[]
    for k,N,w,e in [('flat',481,.15,.012),('gr',601,.15,.012)]+[('screen',n,w,e)
           for w,e in [(.15,.012),(.06,.010)] for n in [601,1201,2401]]:
        z=run(k,N,w,e)
        data.append(z)
        h=z['history'][-1]
        print(k,N,w,'trapped',z['interpolated_first_grid_trap'],'maxmin',z['max_grid_min_slope'],
            'final',h['local_y'],h['conditional_constraint_max'],h['max_affine_error'],flush=True)
    for kw in [dict(N=1351,lo=.1175,hi=3.425),dict(N=1201,cfl=.17)]:
        z=run('screen',w=.15,excess=.012,**kw)
        data.append(z)
        print('boundary/timestep',kw,z['interpolated_first_grid_trap'],z['history'][-1]['local_y'],flush=True)
    with open('results.json','w') as f:json.dump(data,f,indent=2)
if __name__=='__main__':main()
