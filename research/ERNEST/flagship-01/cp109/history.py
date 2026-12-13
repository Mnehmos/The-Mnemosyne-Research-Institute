"""CP109 pressureless converging shell history and flat massive retarded preparation."""
import numpy as np
from scipy.integrate import cumulative_trapezoid,solve_ivp
from scipy.interpolate import PchipInterpolator,CubicSpline
from scipy.fft import dst,idst,next_fast_len
from screened_initial import edge
rt=np.sqrt(3.)
class History:
 def __init__(self,C,width=.18):
    a=np.linspace(0,1,12001)
    shape=edge((1-a)/width)[0]
    integ=cumulative_trapezoid(a*a*shape,a,initial=0.)
    self.scale=(C/2)/integ[-1];self.Mtot=C/2
    mass=self.scale*integ
    self.a=a;self.width=width
    self.mtab=PchipInterpolator(a,mass)
    self.b0=1.5*np.sqrt(2*self.scale/3)
    self.b1=1.5*np.sqrt(C)
    b=1.5*np.sqrt(2*mass[1:]/a[1:]**3);b[a[1:]<1-width]=self.b0
    self.b=np.r_[self.b0,b]
    self.btab=PchipInterpolator(a,self.b)
 def D(self,a):return self.scale*edge((1-a)/self.width)[0]
 def mass(self,a):
    x=np.clip(a,0.,1.);q=self.mtab(x)
    return np.where(x<1-self.width,self.scale*x**3/3,q)
 def speed(self,a):
    return -np.sqrt(2*self.mass(a)/np.maximum(a,1e-30))
 def x_edge(self,u):return (1+self.b1*u)**(2/3)
 def push(self,a,u):return a*(1+self.btab(a)*u)**(2/3)
 def source(self,r,dx,u):
    edges=r[0]-dx/2+dx*np.arange(len(r)+1)
    mapped=self.a*(1+self.b*u)**(2/3)
    aq=np.interp(np.minimum(edges,mapped[-1]),mapped,self.a)
    dM=np.diff(self.mass(aq))
    d=3*dM/(edges[1:]**3-edges[:-1]**3)
    return r*d/rt
 def tail_bound(self,m,T):
    # d=rho in 4 pi G units. d/(1+cu) <= (3M/a³)/(b*u) <= scale/(b0? use b_min).
    dmax=self.scale/((1+self.b1*T)*self.b1*T)
    # v_u and acceleration on shells at |past|=u, bounds proportional to u^-1/3 and u^-4/3.
    vco=2/3*self.b0**(2/3)
    aco=2/9*self.b0**(2/3)
    Dco=self.scale/self.b1**2
    pref=np.sqrt(4*np.pi*self.Mtot*Dco/3)
    return dict(D_sup_bound_at_T=dmax,
      two_term_energy_tail_bound=pref*(1.5*vco**2*T**(-2/3)+.75*aco/(2*m)*T**(-4/3)))
def prep(C,m,T,dx,dt,extra=0.,zero_remote=False):
    H=History(C)
    n=next_fast_len(int(np.ceil((T+H.x_edge(T)+5+extra)/dx)))-1
    L=dx*(n+1);r=dx*np.arange(1,n+1);kw=np.pi/L*np.arange(1,n+1)
    # Radius travelled by radial waves cannot connect the initial cloud to the outer boundary and back.
    assert L>T+H.x_edge(T)+4.9+extra
    om=np.sqrt(kw*kw+m*m)
    steps=int(np.ceil(T/dt));dt=T/steps
    c=np.cos(om*dt);sn=np.sin(om*dt)
    A0=2*np.sin(om*dt/2)**2/om**2;A1=(1-np.sinc(om*dt/np.pi))/om**2
    B0=sn/om;B1=A0/dt
    expect=dst(H.source(r,dx,T),type=1,norm='ortho')
    q0=dst((H.source(r,dx,T-dt/2)-H.source(r,dx,T+dt/2))/dt,type=1,norm='ortho')/om**2
    f=expect/om**2
    if zero_remote:f*=0;q0*=0
    p=q0
    for i in range(steps):
        u=max(0.,T-(i+1)*dt)
        v=dst(H.source(r,dx,u),type=1,norm='ortho')
        f,p=c*f+B0*p+A0*expect+A1*(v-expect),-om*sn*f+c*p+B0*expect+B1*(v-expect)
        expect=v
    s0=expect/om**2
    sd=dst((H.source(r,dx,-dt/2)-H.source(r,dx,dt/2))/dt,type=1,norm='ortho')/om**2
    def restore(y):
        v=idst(y,type=1,norm='ortho')/r
        c0=np.polynomial.polynomial.polyfit(r[:6]**2,v[:6],3)[0]
        return CubicSpline(np.r_[0.,r],[c0,*v],bc_type=((1,0.),'not-a-knot'))
    return H,dict(C=C,m=m,T=T,dx=dx,dt=dt,outer=L,seed_zero=zero_remote,tail=H.tail_bound(m,T)),restore(f),restore(p),restore(s0),restore(sd)
def initial(l,C,m,T,dx,dt,variant="retarded",extra=0.):
    H,info,ret,rd,sta,stp=prep(C,m,T,dx,dt,extra,variant=="empty")
    if variant=="tracking": ph,dp=sta,stp
    elif variant=="still": ph,dp=sta,lambda x:0*np.asarray(x)
    else: ph,dp=ret,rd
    def U(x):
        return H.speed(x)
    def DU(x):
        v=U(x);M=H.mass(x);d=H.D(x)
        return v/2*(x*x*d/np.maximum(1e-90,M)-1/x)
    def fun(x,ml):
        q=ph(x,1);Π=dp(x)+U(x)*q;g2=1+U(x)**2-2*ml[0]/x
        f=ph(x);D=H.D(x)*np.exp(-4*f/rt);V=3*m*m/8*np.expm1(-2*f/rt)**2
        return [x*x*(D+(Π*Π+g2*q*q)/2+V-Π*q*U(x))]
    eps=1e-6
    M=solve_ivp(fun,[eps,l[-1]],[fun(eps,[0])[0]*eps/3],rtol=4e-11,atol=1e-13,max_step=.025,dense_output=True).sol(l)[0]
    f=ph(l);Π=dp(l)+U(l)*ph(l,1);p2=1+U(l)**2-2*M/l
    G=np.sqrt(p2);B=1/G;q=G*ph(l,1);W=DU(l)+l*Π*ph(l,1)
    D=H.D(l)*np.exp(-4*f/rt)
    y=np.array([l,U(l),G,B,W-Π/rt,f,Π,q,2*M/l**3])
    # Initial reconstructed mass residual is exact to floating-point accuracy by the definition of Gamma.
    if np.any(p2<=0):raise RuntimeError('negative initial radial slope square')
    assert min(U(l)-l*Π/rt+G-l*q/rt)>0 and max(U(l)-l*Π/rt-G+l*q/rt)<0
    info.update(variant=variant,origin_phi=ph(0),origin_Pi=dp(0),ADM_proxy=M[-1],
               initial_min_G=min(G),initial_min_J=min(G-l*q/rt),max_historical_compactness=C)
    return y,D,1.,info
