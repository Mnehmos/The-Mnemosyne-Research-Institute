import json,numpy as np
RT=np.sqrt(3.)
def rad(t):return (-1.5*t)**(2/3)
def shift(r,t):
    R=rad(t)
    return -np.where(r<R,r/R**1.5,1/np.sqrt(np.maximum(r,1.e-30)))
def qs(r,R,m):
    pm=np.exp(-m*np.abs(R-r));q=np.exp(-m*(R+r));x=m*R
    return RT/(2*R**3)*np.where(r<R,(r-(1+x)*(pm-q)/(2*m))/m**2,
                       ((x-1)*pm+(x+1)*q)/(2*m**3))

def run(m,dx,T,control=False):
    t_end=-.50; dt=.29*dx
    # The dust is dilute at start. The outer boundary is causally outside probes.
    r=dx*np.arange(int(np.ceil((T+12)/dx))+1)
    rr=r[1:-1];l=rr-dx/2;h=rr+dx/2
    ind=np.where((r>.12)&(r<3.4))[0]; ri=r[ind]
    def rhs(Y,t):
        X,P=Y; R=rad(t); V=shift(r,t); v=V[1:-1]
        D=np.zeros_like(Y)
        D[0,1:-1]=P[1:-1]-v*(X[2:]-X[:-2])/(2*dx)+v*X[1:-1]/rr
        Src=RT/(4*R**3)*np.maximum(np.minimum(R,h)**2-l*l,0.)/dx if not control else 0.
        vp=V*P
        D[1,1:-1]=(X[2:]-2*X[1:-1]+X[:-2])/dx**2-(vp[2:]-vp[:-2])/(2*dx)-v*P[1:-1]/rr-m*m*X[1:-1]+Src
        return D
    R=rad(-T)
    if control:
        Y=np.array([.01*r,np.zeros_like(r)])
    else:
        X=qs(r,R,m); x_t=(qs(r,rad(-T+1e-4),m)-qs(r,rad(-T-1e-4),m))/(2e-4)
        P=x_t.copy();V=shift(r,-T)
        P[1:-1]+=V[1:-1]*((X[2:]-X[:-2])/(2*dx)-X[1:-1]/rr)
        Y=np.array([X,P]);Y[:,-1]=0.
    Y0=Y.copy()
    best=-np.inf; extra=0.; helpful=0.; max_phi=0.; emax=0.; crossing=None; last=None
    center=[]; rstable=[]
    N=round((T+t_end)/dt);dt=(T+t_end)/N
    for n in range(N):
        t=-T+n*dt
        k1=rhs(Y,t); k2=rhs(Y+dt*k1/2,t+dt/2);k3=rhs(Y+dt*k2/2,t+dt/2);k4=rhs(Y+dt*k3,t+dt)
        Y+=dt*(k1+2*k2+2*k3+k4)/6
        t+=dt
        if t< -1.5 or n%3: continue
        R=rad(t); X,P=Y; f=X[ind]/ri
        f_r=(X[ind+1]-X[ind-1])/(2*dx*ri)-f/ri
        Pi=P[ind]/ri; V=shift(ri,t)
        dm=-ri*(Pi-f_r)/RT; dp=-ri*(Pi+f_r)/RT
        Ym=V-1+dm;Yp=V+1+dp
        best=max(best,float(np.max(Ym)));extra=min(extra,float(np.min(dm)));helpful=max(helpful,float(np.max(dm)));max_phi=max(max_phi,float(np.max(abs(f))))
        # Canonical scalar mass fraction estimate from linear stress, to r=3.4.
        en=dx*np.sum(ri*ri*(Pi**2+f_r**2+m*m*f**2))
        emax=max(emax,float(en))
        # Surface derivatives by interpolation; use this only as diagnostic.
        splus=float(1-R**(-.5)+np.interp(R,ri,dp)); sm=float(-1-R**(-.5)+np.interp(R,ri,dm))
        if last is not None and last[1]>0>=splus and crossing is None:
            crossing=float(last[0]+(t-last[0])*last[1]/(last[1]-splus))
        last=t,splus
        rstable=[float(t),float(R),splus,sm,float(np.interp(R,ri,f))]
        if int(n)%60==0:center.append([float(t),float(ri[0]),float(f[0])])
    return dict(m=m,dx=dx,T=T,max_optical_inward=float(best),extra_inward_min=float(extra),help_inward_max=float(helpful),
                max_abs_phi=float(max_phi),scalar_mass_proxy_at_most_r34=float(emax),surface_outgoing_zero_t=crossing,
                last_surface_sample=rstable,flat_scalar_control_error=float(np.max(abs(Y-Y0))) if control else None)
def baseline():
    R=rad(-2/3)
    return dict(R_at_GR_crossing=float(R),inward_surface_at_crossing=float(-1-R**(-.5)),
                outgoing_surface_at_crossing=float(1-R**(-.5)))
if __name__=='__main__':
    runs=[run(*x) for x in [(.7,.035,24),(.7,.0175,24),(.7,.0175,48),(1.8,.035,24),(1.8,.0175,48),(4.,.035,24),(4.,.0175,48)]]
    flat=run(0.,.07,6,True)
    assert flat['flat_scalar_control_error']<1e-11
    print(json.dumps(dict(baseline=baseline(),runs=runs,constant_control=flat),indent=2))
