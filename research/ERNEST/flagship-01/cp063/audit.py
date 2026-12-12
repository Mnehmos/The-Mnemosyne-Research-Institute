"""Independent radial field evaluation and actual mass integration."""
import sys,json
import numpy as np
from scipy.special import roots_legendre,eval_legendre
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp

def factory(data,N):
    n=data['n'];a=np.array(data['x']);z=a[:n]+1j*a[n:]
    x,w=roots_legendre(N);p,w=2*(1+x),2*w
    coeff=(np.stack([np.sqrt((2*k+1)/4)*eval_legendre(k,x) for k in range(n)],axis=1)@z)*w
    E=np.sqrt(1+p*p)
    A=coeff*np.sqrt((E+1)/np.pi)/E
    B=coeff*p/np.sqrt(np.pi*(E+1))/E
    def f(r):
        r=np.atleast_1d(r)
        v=r[:,None]*p
        sn=np.sin(v);cs=np.cos(v);hh=cs-np.sinc(v/np.pi)
        ratio=np.divide(hh,v,out=np.zeros_like(v),where=v!=0)
        g=sn@A; h=hh@B
        ge=sn@(A*E);he=hh@(B*E)
        gp=cs@(p*A);hp=-(sn+ratio)@(p*B)
        d=2*np.real(g.conj()*ge+h.conj()*he)
        j=2*np.imag(g.conj()*gp+h.conj()*hp)
        return d,j,g,h
    return f,z.conj()@z

def solve(f,R,end,anchor,mesh,scalar=lambda r:0):
    x=np.linspace(*sorted([R,end]),mesh)
    d,j,_,_=f(x)
    D=CubicSpline(x,d);J=CubicSpline(x,j)
    def fun(r,u):
        return [D(r)-np.sqrt(max(u[0]/r,0))*J(r)+scalar(r)]
    sol=solve_ivp(fun,(R,end),[anchor],method='DOP853',rtol=1e-11,atol=1e-13,
            max_step=abs(end-R)/1500,dense_output=True)
    v=np.linspace(R,end,4001)
    return v,sol.sol(v)[0]/v

def run(data,N,mesh):
    R,s=data['R'],data['s'];f,norm=factory(data,N)
    d,j,g,h=[q[0] for q in f(R)]
    score=abs(g)**2-abs(h)**2-2*np.real(g.conjugate()*h)/R
    xx=np.array([R-.00005,R+.00005]);dd,jj,_,_=f(xx)
    dp=np.diff(dd-jj)[0]/.0001
    gap=1-d+j
    scalar=lambda r:0
    if data['mode']=='fill':
        # Smooth scalar pure normal momentum: d_s is the square of a bump,
        # with center value equal to the required tangent gap and chosen slope.
        width=.025
        k=(max(dp,0)+.1)/gap
        def scalar(r):
            v=(r-R)/width
            return float(gap*np.exp(-k*(r-R)+2*(1-1/(1-v*v)))) if abs(v)<1 else 0
    for end in [s,18,40]:
        r,q=solve(f,R,end,R,mesh,scalar)
        d2,j2,_,_=f(r)
        d2+=np.array([scalar(x) for x in r])
        print(dict(R=R,mode=data['mode'],N=N,mesh=mesh,z=score,d0=d,j0=j,gap=gap,fprime=dp,norm=norm.real,
                   end=end,peak=max(q[1:]),peak_r=r[1:][q[1:].argmax()],q_end=q[-1],q_min=q.min(),density_min=d2.min()),flush=True)
    r0=1e-5
    d0,j0,_,_=f(r0)
    r,q=solve(f,r0,R,float(d0[0]*r0/3),mesh,scalar)
    d3,j3,_,_=f(r)
    print(dict(R=R,mode=data['mode'],N=N,center_qR=q[-1],center_qmax=max(q),center_qmax_r=r[q.argmax()],
               center_qmin=min(q),center_dmin=min(d3),center_dcoef=float(d0[0]/r0**2)),flush=True)

if __name__=='__main__':
    for p in sys.argv[1:]:
        data=json.load(open(p))
        for N,mesh in [(200,2600),(360,5200)]:run(data,N,mesh)
