"""CP047. Python 3.12, NumPy, SciPy. Run with one BLAS thread."""
import csv
import numpy as np
from scipy.special import roots_legendre

pi=np.pi

def nodes(lo,hi,n):
    x,w=roots_legendre(n)
    return lo+(x+1)*(hi-lo)/2,w*(hi-lo)/2
def bump(x):
    m=np.abs(x)<1; z=np.zeros_like(x); z[m]=np.exp(1-1/(1-x[m]**2))
    return z

def cut(x):
    # Smooth cutoff is 1 through |x|=7, zero at |x|>=8.
    z=np.clip(np.abs(x)-7,1e-10,1-1e-10)
    from scipy.special import expit
    return expit(1/z-1/(1-z))
def profile(x):
    return np.exp(-x*x/2)*cut(x)
def map_x(x,a):
    # Up to an irrelevant additive constant: p(0)=0.
    z,w=nodes(0,1,56)
    return x*(np.exp(-2*a*profile(x[...,None]*z))@w)
def fder(x,a):
    y=np.abs(x)-7
    C=cut(x)
    p=np.zeros_like(x)
    q=p.copy()
    m=(y>0)&(y<1)
    z=y[m]
    k=-z**(-2)-(1-z)**(-2)
    kp=2*z**(-3)-2*(1-z)**(-3)
    p[m]=np.sign(x[m])*C[m]*(1-C[m])*k
    q[m]=C[m]*(1-C[m])*((1-2*C[m])*k*k+kp)
    G=-a*np.exp(-x*x/2)
    return G*C,G*(p-x*C),G*(q-2*x*p+(x*x-1)*C)

def chiral(a,cutoff=18,n=180,m=160,tau=1):
    x,w=nodes(-8,8,m)
    k,wk=nodes(0,cutoff,n)
    H=np.exp(-x*x/2)
    p=map_x(x,a)
    f,b,c=fder(x,a)
    ex=np.exp(-1j*k[:,None]*p)
    # Integral in p-coordinate: transformed test times dp = H p'^2 du.
    hat=ex@(w*H*np.exp(4*f))
    sd=np.sqrt(np.sum(wk*k**3*abs(hat)**2)/(48*pi**2))/tau
    mu=np.sum(w*H*(b*b-c))/(12*pi*tau)
    return mu,sd,-mu/sd

def mode(k,u,v,a):
    s=v-u
    pp=np.exp(-2*a*profile(u)); pu=map_x(u,a); pv=map_x(v,a)
    # Use expm1 to exhibit IR cancellation.
    return np.exp(-1j*k[:,None]*pu)*(1j*k[:,None]*pp+
           np.expm1(-1j*k[:,None]*(pv-pu))/s)/np.sqrt(4*pi*k[:,None])

def qmean(u,v,a):
    s=v-u
    fu,b,c=fder(u,a); fv,_,_=fder(v,a)
    pbar=(map_x(v,a)-map_x(u,a))/s
    Cdiag=-b/(4*pi)
    Cxuv=(np.exp(2*fu)/pbar-1)/(4*pi*s)
    D=(np.log(pbar)-fu-fv)/(2*pi)
    return (b*b-c)/(12*pi)-2*(Cxuv-Cdiag)/s+D/s**2

def windows(d,n=60,single=False):
    u,wu=nodes(-4,4,n); H=bump(u/4)
    if single: v=np.array([d]); J=np.ones(1)
    else:
        y,wv=nodes(-3,3,n)
        v=d+y
        J=wv*bump(y/3);J=J/J.sum()
    return np.repeat(u,len(v)),np.tile(v,len(u)),np.outer(wu*H,J).ravel()

def actual(d,a,K,nk=160,n=60,single=False):
    u,v,win=windows(d,n,single)
    h=win*d/(v-u)
    k,w=nodes(0,K,nk)
    knots=np.zeros((len(k),len(k)),dtype=complex)
    for i in range(0,len(u),640):
        q=slice(i,i+640)
        A=mode(k,u[q],v[q],a)
        knots+=(A*h[q])@A.T
    var=2*np.sum(abs(knots)**2*np.outer(w,w))
    mu=np.sum(h*qmean(u,v,a))
    return mu,np.sqrt(var)
def high_high(d,K,n=160):
    u,v,win=windows(d,420,True); h=win*d/(v-u)
    lo=6
    t,w=nodes(np.log(lo),np.log(K),n)
    k=np.exp(t)
    A=mode(k,u,v,0)
    M=(A*h)@A.T
    var=2*np.sum(abs(M)**2*np.outer(k*w,k*w))
    pred=(np.sum(h/(v-u)**2)**2)/(8*pi*pi)
    return var,pred,var/np.log(K/lo)**2
def chiral_vac_compact(K=24,n=180):
    u,w=nodes(-4,4,120); H=bump(u/4)
    k,wk=nodes(0,K,n)
    hat=np.exp(-1j*k[:,None]*u)@(w*H)
    return np.sqrt(np.sum(wk*k**3*abs(hat)**2)/(48*pi*pi))

def run():
    with open("results.csv","w",newline="") as f:
        writer=csv.writer(f);writer.writerow(["test","parameters","values..."])
        def emit(name,parameters,vals):
            writer.writerow([name,":".join(str(x) for x in parameters),*map(lambda z:f"{z:.15g}",vals)]);f.flush()
        mu,sd,_=chiral(0)
        pred=1/np.sqrt(48*pi)
        assert abs(sd-pred)<1e-12
        emit("Gaussian_vacuum_normalization",[0],[mu,sd,pred])
        E=.001
        for width in [1,.25,.0625,.015625,.00390625]:
            a=np.sqrt(E*width*24*np.sqrt(pi))
            m,sd,r=chiral(a,tau=width)
            m2,sd2,r2=chiral(a,22,230,220,tau=width)
            assert abs(sd/sd2-1)<3e-8
            emit("Gaussian_fixed_core_energy",[width,a],[E,m,sd,r,r2,r/np.sqrt(E*width),np.sqrt(2*np.sqrt(pi))])
        for d in [12,20,32]:
            for a in [0,.1]:
                c=actual(d,a,18,nk=160,n=124)
                z=actual(d,a,24,nk=210,n=158)
                emit("double_null_projected",[d,a],[*c,*z,-z[0]/z[1],chiral_vac_compact()])
                # Smooth compact bump is not band-limited. State convergence tolerance.
                assert abs(c[1]/z[1]-1)<.002
        for K in [14,22,32,42]:
            emit("single_null_high_high",[12,K],high_high(12,K))
if __name__=="__main__":run()
