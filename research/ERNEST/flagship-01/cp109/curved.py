"""Fixed GR marginal PG retarded field, linear probe, not coupled past."""
import json,numpy as np
from scipy.fft import dst,idst,next_fast_len
from scipy.interpolate import CubicSpline
from history import History,rt,initial
from regular_solver import simulate
def curved_prep(C,m,T,dx,cfl=.36):
 H=History(C)
 n=next_fast_len(int(np.ceil((1.58*T+H.x_edge(T)+6)/dx)))-1;L=dx*(n+1)
 r=dx*np.arange(1,n+1);om2=(np.pi/L*np.arange(1,n+1))**2+m*m
 def hydro(u):
    mp=H.a*(1+H.b*u)**(2/3)
    a=np.interp(np.minimum(r,mp[-1]),mp,H.a)
    mt=H.mass(a)
    D=H.source(r,dx,u)*rt/r
    v=-np.sqrt(2*mt/r)
    dv=v/2*(r*r*D/mt-1/r)
    return v,dv,D,2*mt/r**3
 def dif(z,sgn):
    g=np.r_[sgn*z[1],sgn*z[0],0. if sgn<0 else (4*z[0]-z[1])/3,z]
    # At i=0, l=dx. Two left nodes -dx and 0; g starts at -2dx by construction.
    d=np.zeros_like(z);d[:-2]=(g[1:-4]-8*g[2:-3]+8*g[4:-1]-g[5:])/(12*dx)
    return d
 T0=H.source(r,dx,T)
 chi=idst(dst(T0,type=1,norm='ortho')/om2,type=1,norm='ortho')
 Sdot=(H.source(r,dx,T-.001)-H.source(r,dx,T+.001))/.002
 chidot=idst(dst(Sdot,type=1,norm='ortho')/om2,type=1,norm='ortho')
 xi=dif(chi,-1); v,dv,D,A=hydro(T)
 y=np.array([chi,chi*0+chidot+v*xi,xi])
 nsteps=int(np.ceil(T/(dx*cfl/(1+np.sqrt(C)))));dt=T/nsteps
 sgn=np.array([-1,-1,1])[:,None]
 def rhs(y,h):
    c,p,q=y; v,dv,D,A=h
    d=np.array([p-v*q,dif(q,1)-v*dif(p,-1)-dv*p-(m*m+A-D)*c+r*D/rt,
                    dif(p,-1)-v*dif(q,1)-dv*q])
    # 6th-order KO; even xi has a smooth origin. At latest time the outgoing boundary is causally irrelevant.
    origin=np.array([0.,0.,(4*q[0]-q[1])/3])[:,None]
    p7=np.concatenate((sgn*y[:,2::-1],origin,y),axis=1)
    d6=p7[:,1:-6]-6*p7[:,2:-5]+15*p7[:,3:-4]-20*p7[:,4:-3]+15*p7[:,5:-2]-6*p7[:,6:-1]+p7[:,7:]
    d[:,:-3]+=.20*(1+abs(v[:-3]))*d6/(64*dx)
    d[:,-3:]=0
    return d
 for j in range(nsteps):
    a=hydro(T-(j+.5)*dt);b=hydro(max(0,T-(j+1)*dt))
    k1=rhs(y,(v,dv,D,A)); k2=rhs(y+dt*k1/2,a); k3=rhs(y+dt*k2/2,a); k4=rhs(y+dt*k3,b)
    y+=dt*(k1+2*k2+2*k3+k4)/6;v,dv,D,A=b
 chi,p,xi=y
 def curve(f):
    c0=np.polynomial.polynomial.polyfit(r[:6]**2,f[:6],3)[0]
    return CubicSpline(np.r_[0,r],np.r_[c0,f],bc_type=((1,0.),'not-a-knot'))
 ph=curve(chi/r)
 # n phi=(n chi - v phi)/r; regular at center.
 pi=curve((p-v*ph(r))/r)
 res=float(np.max(np.abs((dif(chi,-1)-xi)[r<3.])))
 return H,ph,pi,dict(C=C,m=m,prehistory="curved-PG linear GR probe",T=T,dx=dx,dt=dt,L=L,
            origin_phi=float(ph(0)),origin_Pi=float(pi(0)),scalar_gradient_residual=res)
def run():
 out=[]
 for C,N,T,dx in [(.30,2000,14.,.024),(.30,3600,24.,.016)]:
    H,f,p,info=curved_prep(C,2.,T,dx)
    d=np.linspace(0,3,1001);_,_,flat,dt0,_,_=__import__('history').prep(C,2.,30,.018,.023)
    a=np.stack([f(d),p(d),f(d,1)])
    b=np.stack([flat(d),dt0(d)+H.speed(d)*flat(d,1),flat(d,1)])
    info['rel_to_flat']=np.sqrt(np.sum((a-b)**2*d*d)/np.sum(b*b*d*d))
    # Use exactly the same nonlinear constraint construction as the flat historical data.
    def make(l):
        from scipy.integrate import solve_ivp
        m=2.;dl=H.D(l)
        R=lambda x:(H.speed(x),p(x),f(x,1),f(x))
        def mass_rhs(x,y):
            U,Pi,q,phi=R(x);g2=1+U*U-2*y[0]/x
            D=H.D(x)*np.exp(-4*phi/rt);V=3*m*m/8*np.expm1(-2*phi/rt)**2
            return [x*x*(D+(Pi*Pi+g2*q*q)/2+V-Pi*q*U)]
        a0=1e-6
        y=solve_ivp(mass_rhs,(a0,l[-1]),[mass_rhs(a0,[0.])[0]*a0/3],
            rtol=4e-11,atol=1e-13,max_step=.025,dense_output=True).sol(l)[0]
        U,Pi,q,phi=R(l);g=np.sqrt(1+U*U-2*y/l)
        du=U/2*(l*l*dl/H.mass(l)-1/l);W=du+l*Pi*q
        arr=np.array([l,U,g,1/g,W-Pi/rt,phi,Pi,g*q,2*y/l**3])
        assert min(g)>0 and min(U-l*Pi/rt+g-l*g*q/rt)>0
        return arr,dl*np.exp(-4*phi/rt),1.,info
    r=simulate('screen',2.,.18,C,N=N,Lout=5.8,tstop=1.35,floor=.10,initializer=make,launch_arg=.65)
    out.append(r);print(info,r['trapped'],r['end'],r['records'][-1]['constraint'],flush=True)
    json.dump(out,open('results_curved.json','w'),indent=2,default=float)
if __name__=='__main__':run()
