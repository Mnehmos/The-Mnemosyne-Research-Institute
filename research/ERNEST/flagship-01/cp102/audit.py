import numpy as np,json
from scipy.integrate import quad
from scipy.optimize import brentq

def rad(t,v):
    D=2*np.sinh(np.arcsinh(1.5*t*v/np.sqrt(2))/3)
    return 1+D*D

def qs(r,R,m):
    if m==0:return 3/R**3*np.where(r<R,r*(R*R/2-r*r/6),R**3/3)
    pm=np.exp(-m*np.abs(R-r)); q=np.exp(-m*(R+r)); x=m*R
    return 3/R**3*np.where(r<R,(r-(1+x)*(pm-q)/(2*m))/m**2,
                            ((x-1)*pm+(x+1)*q)/(2*m**3))
def mf_direct(t,r,v):
    def br(tau):
        R=rad(t-tau,v);a=max(-R,r-tau);b=min(R,r+tau)
        return .75*(b*b-a*a)/R**3 if b>a else 0.
    def early(tau):return tau-r-rad(t-tau,v)
    u=2+r
    while early(u)<0:u*=2
    lim=brentq(early,0,u)
    roots=[]
    for f in [lambda z:r-z-rad(t-z,v), lambda z:r+z-rad(t-z,v)]:
        if f(0)*f(lim)<0:roots.append(brentq(f,0,lim))
    return quad(br,0,lim,points=roots,epsabs=2e-12,epsrel=2e-12)[0]

def run(v,m,dx,T,check_massless=False):
    ts=2*np.sqrt(2)/v; dt=.55*dx
    r=dx*np.arange(int(np.ceil((T+ts+9)/dx))+1)
    j=np.where((r>=.20)&(r<=4.3))[0]; rr=r[j]
    far=(r[1:-1]+dx/2); near=r[1:-1]-dx/2
    def src(R):
        return 3/(2*dx*R**3)*np.maximum(np.minimum(R,far)**2-near**2,0.)
    def force(Y,R):return (Y[2:]-2*Y[1:-1]+Y[:-2])/dx**2-m*m*Y[1:-1]+src(R)
    def E(X,Y):
        z=(Y-X)/dt
        return .5*dx*(np.dot(z,z)+np.dot(np.diff(X),np.diff(Y))/dx**2+m*m*np.dot(X,Y))
    def Slopes(Y,V):
        F=Y[j]/rr; fr=(Y[j+1]-Y[j-1])/(2*dx*rr)-F/rr
        ft=V[j]/rr
        delta=v*v*rr/3
        return -delta*(ft-fr),-delta*(ft+fr),ft-fr
    a=qs(r,rad(-T,v),m);a[-1]=0.
    if m==0:
        # A static outer Dirichlet value differs from zero for rF. The
        # boundary is outside the backward light cone of all probes.
        a[-1]=qs(r[-1],rad(-T,v),m)
    b=a.copy()
    qdt=(qs(r,rad(-T+1e-4,v),m)-qs(r,rad(-T-1e-4,v),m))/(2e-4)
    b[1:-1]=a[1:-1]+dt*qdt[1:-1]+.5*dt*dt*force(a,rad(-T,v))
    out=dict(v=v,m=m,dx=dx,T=T,max_help=0.,min_ingoing=0.,max_outgoing=0.,min_outgoing=0.,max_qs_difference=0.,
             max_hessian_help_away_edge=0.,min_ray_delta=0.,max_ray_delta=0.)
    E0=E(a,b); work=0.; err=0.; snap=None; ray=[]
    for n in range(1,int((T+ts)/dt)+1):
      t=-T+n*dt; R=rad(t,v)
      S=src(R)
      nxt=b.copy()
      nxt[1:-1]=2*b[1:-1]-a[1:-1]+dt*dt*((b[2:]-2*b[1:-1]+b[:-2])/dx**2-m*m*b[1:-1]+S)
      vel=(nxt-a)/(2*dt)
      work+=dt*dx*np.dot(vel[1:-1],S)
      if n%120==0:err=max(err,abs(E(b,nxt)-E0-work))
      if t>=-ts and n%2==0:
        di,do,K=Slopes(b,vel)
        q=qs(r[:j[-1]+2],R,m)
        qv=(qs(r[:j[-1]+2],rad(t+1e-4,v),m)-qs(r[:j[-1]+2],rad(t-1e-4,v),m))/(2e-4)
        qi,qo,_=Slopes(q,qv)
        for name,z in [('max_help',di),('max_outgoing',do),('max_qs_difference',np.r_[np.abs(di-qi),np.abs(do-qo)])]:
            out[name]=max(out[name],float(np.max(z)))
        out['min_ingoing']=min(out['min_ingoing'],float(np.min(di)))
        out['min_outgoing']=min(out['min_outgoing'],float(np.min(do)))
        # hess = -v²/3 (d_t-d_r)^2 F. Avoid moving edge through differencing cell.
        if t<0:
            rr2=(b[j+1]-2*b[j]+b[j-1])/dx**2
            r1=(b[j+1]-b[j-1])/(2*dx)
            t2=(nxt[j]-2*b[j]+a[j])/dt**2
            rt=(vel[j+1]-vel[j-1])/(2*dx)
            hess=-v*v/3*((t2+rr2-2*rt)/rr+2*(vel[j]-r1)/rr**2+2*b[j]/rr**3)
            ok=(np.abs(rr-R)>.14)&(rr>.35)
            out['max_hessian_help_away_edge']=max(out['max_hessian_help_away_edge'],float(np.max(hess[ok])))
        if -.0<=t<2*dt:
            rp=np.array([.45,.9,1.25,2.5])
            out['central_probe_t']=float(t)
            snap=np.interp(rp,r,b)
            out['psi_probe']=snap.tolist()
            if check_massless:
                out['massless_retarded_probe_error']=max(abs(snap-np.array([mf_direct(t,x,v) for x in rp])))
        if -2.5<=t<=-.2:
            rad_ray=.55-t
            Lm=np.interp(rad_ray,rr,K); Rq=np.interp(rad_ray,rr,di)
            ray.append([float(t),float(rad_ray),float(Lm),float(Rq)])
      a,b=b,nxt
    out['max_energy_work_error']=float(err/max(E0,abs(work),1e-15))
    out['ray_endpoints']=ray[0],ray[-1]
    out['ray_delta_span']=[min(x[-1] for x in ray),max(x[-1] for x in ray)]
    return out

if __name__=='__main__':
    cases=[(.08,.25,.04,115),(.08,.25,.02,115),(.08,.25,.02,230),(.08,1.2,.04,115),(.08,1.2,.02,230),(.12,.25,.04,115),(.12,.25,.02,230),(.08,3.8,.02,155)]
    rows=[run(*x) for x in cases]
    rows.append(run(.08,0.,.02,115,True))
    assert max(x['max_energy_work_error'] for x in rows)<2e-7
    assert rows[-1]['massless_retarded_probe_error']<.003
    print(json.dumps(rows,indent=2))
