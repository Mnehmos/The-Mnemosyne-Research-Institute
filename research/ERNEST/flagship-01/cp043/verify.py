"""CP043 ray-ODE and integral-bound controls; kappa=8*pi*G set to one."""
import csv,sys
import numpy as np
from math import sin,cos,pi,sqrt,tanh,atan,exp
from scipy.integrate import solve_ivp,quad

def rect(a,tau):
    return sqrt(2*a)*tanh(sqrt(a/2)*tau)

def run(stress,u,L,rtol=1e-10,rt=False):
    def event(t,z):return z[1]
    event.terminal=True;event.direction=1
    def center(t,z):return z[0]
    center.terminal=True;center.direction=-1
    sol=solve_ivp(lambda t,z:(z[1],-.5*stress(t)*z[0]),(0,L),(1.,-u/2),
                  events=(event,center),rtol=rtol,atol=rtol*.02,max_step=L/(140 if rt else 90))
    return (len(sol.t_events[0])>0,sol.t[-1],sol.y[:,-1])

rows=[]
for a in (.04,.4,2.):
    for L in (.25,1.,3.):
        u=rect(a,L)
        ls,ts,x=run(lambda t:-a,u*(1-1e-6),L)
        lg,tg,y=run(lambda t:-a,u*(1+1e-6),L)
        assert ls and not lg
        b=a/3
        # Same positive and negative fluence, different order, matching lifetime.
        q=.8*u
        positive_then=solve_ivp(lambda t,z:(z[1],-.5*b*z[0]),(0,3*L),(1.,-q/2),
                                  rtol=1e-11,atol=1e-13,dense_output=True)
        pr,pv=positive_then.y[:,-1]
        order_late=False if pr<=0 or min(positive_then.y[0])<=0 else run(lambda t:-a,-2*pv/pr,L)[0]
        order_early=run(lambda t:-a,q,L)[0]
        assert order_early and not order_late
        rows.append(['square',a,L,u,a*L,u/(a*L),int(ls),int(lg)])

err=0.
for a in (.18,1.2,3.):
    for L in (.3,1.5,4.):
        om=2*pi/L
        fn=lambda t:-a*sin(om*t)
        backward=lambda tol:solve_ivp(lambda t,z:-z*z/2-fn(t),(L/2,0),[0.],rtol=tol,atol=tol*.02,max_step=L/150).y[0,-1]
        u=-backward(1e-11);r2=-backward(1e-8)
        err=max(err,abs(r2-u))
        A=a*L/pi
        opt=sqrt(2*a)*tanh(A/sqrt(2*a))
        assert u<=min(A,opt)
        yes=run(fn,u*(1-2e-6),L/2,1e-11,True)[0]
        no=run(fn,u*(1+2e-6),L/2,1e-11,True)[0]
        assert yes and not no
        for phase in (0,pi/4,pi/2,pi,3*pi/2):
            psi=lambda t:-a*sin(om*t+phase)
            Ai=a*(1+cos(phase))/om
            a1=run(psi,1.00001*max(Ai,1e-5),3*L,1e-10)[0]
            assert not a1
            rows.append(['sine',a,L,u,A,opt,phase,Ai])
print('9 rectangular and 9 smooth near-critical checks; sinusoid tolerance convergence:',err)

def first_fall(a,L,mean,th_i,phase):
    from math import floor
    om=2*pi/L
    P=lambda t:a*cos(om*t+phase)/om
    Pmax=a/om
    S=mean*L+.5*L*1.5*(a/om)**2
    maxN=1+floor(max(0,th_i+P(0)-Pmax)/S+1e-10)
    def ev(t,y):return y[0]
    ev.terminal=True;ev.direction=-1
    sol=solve_ivp(lambda t,y:-y*y/2-(mean-a*sin(om*t+phase)),(0,(maxN+1)*L),[th_i],
          events=ev,rtol=1e-11,atol=1e-13,max_step=L/180)
    assert len(sol.t_events[0])==1
    assert sol.t[-1]<(maxN+1)*L+1e-10
    return sol.t[-1],maxN,S
times=[]
for a in (.8,1.4,2.7):
    for mean in (0.,.13):
        for phase in (0.,.9,2.3,3.9):
            t,N,S=first_fall(a,2.,mean,1.6,phase)
            times.append(t)
            rows.append(['no_sustained',a,2.,1.6,mean,S,phase,t])
print('24 initially expanding periodic controls; first negative crossing times:',min(times),max(times))

# Comparison caustic time after bounding the primitive; evolve radius to zero.
for mean in (0.,.12,.6):
    for phase in (0.,.4,1.8,3.9):
        a=.7;om=2*pi
        Ai=a*(1+cos(phase))/om
        u=.24+Ai
        z=u-Ai
        H=sqrt(2*mean)
        limit=2/z if not mean else 2/H*(pi/2-atan(z/H))
        turned,tc,rc=run(lambda t:mean-a*sin(om*t+phase),u,limit,1e-11,True)
        assert not turned and abs(rc[0])<1e-8 and tc<=limit+1e-10
        rows.append(['caustic',a,1.,u,Ai,limit,phase,tc])
print('12 caustic-time checks passed')

# Static proper-distance weighting: no affine-flat assumption.
for a in (.6,1.2):
    for phase in (0.,.4,2.4,4.2):
        for g in (0.,.55,1.):
            x=1.75; E=.8; apsi=.2
            # Phi= g*l+apsi*sin(2*pi*l); E factor carried separately.
            Phi=lambda l:g*l+apsi*sin(2*pi*l)
            w=lambda l:exp(-Phi(l))
            wprime=lambda l:-(g+2*pi*apsi*cos(2*pi*l))*w(l)
            val=E*quad(lambda l:w(l)*a*sin(2*pi*l+phase),0,x,epsabs=1e-12)[0]
            tv=quad(lambda l:abs(wprime(l)),0,x,epsabs=1e-10,limit=200)[0]
            bound=E*(a/pi)*(w(0)+w(x)+tv)/2
            assert abs(val)<=bound+1e-10
            rows.append(['redshift',a,1.,g,a/pi,bound,phase,val])
print('24 redshift-weighted integral controls passed; no stellar PDE')
# A zero proper-distance mean need not be a zero affine mean.
q=quad(lambda x:(1-.2*sin(2*pi*x))*sin(2*pi*x),0,1)[0]
assert abs(q+.1)<1e-13
rows.append(['redshift_mean_counterexample',1.,1.,.2,0.,0.,0.,q])
print('zero proper-distance mean, negative weighted affine integral:',q)
print('near saturation: weak rectangular ratio',rect(.04,.25)/(.04*.25))

with open(sys.argv[1] if len(sys.argv)>1 else 'checks.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['test','amplitude','period_or_window','u_or_g','primitive_or_mean','bound_or_ratio','phase_or_event','value_or_event'])
    w.writerows(rows)
