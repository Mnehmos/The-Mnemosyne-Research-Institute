#!/usr/bin/env python3
import json
import numpy as np
import scipy.linalg as la
import scipy.optimize as opt
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
from math import pi, sqrt, asin, log

Im=2*log(2)-1.25
def bounds(zeta,N,band,yi):
    p=sqrt(zeta/N)/band
    Ip=(band*band-1)/4
    u=(3*p*p/pi)*(Im+Ip)
    integ=9/sqrt(2*N)*(asin(p/sqrt(3*pi))-asin(yi*p/sqrt(3*pi)))
    A=2*sqrt(Im*Ip)*integ/(1-u)
    repA=2*sqrt(Im*Ip)*integ/3
    unweighted=sqrt(band**3-1)*integ/3
    return dict(zeta=zeta,N=N,band=band,yi=yi,u=u,A=A,logcap=A-.5*np.log1p(-u),
                repulsive_logcap=repA+.5*np.log1p(u/3),naive_logcap=unweighted)

def closed(zeta,N,band,yi):
    pf=sqrt(zeta/N)/band; pi0=yi*pf
    c=1/(3*pi)
    q=sqrt(pf*pf-pi0*pi0)
    pref=3*sqrt(3/(2*pi*N))
    exact=9/sqrt(2*N)*asin(sqrt(c)*q/sqrt(1-2*c*pi0*pi0))
    def direct(th):
        p=pi0+(pf-pi0)*th*th
        # remove the turning-point root exactly
        return 2*p*sqrt(pf-pi0)/sqrt((p+pi0)*(1-c*(p*p+pi0*pi0)))
    integ=pref*quad(direct,0,1,epsabs=1e-13)[0]
    assert abs(exact/integ-1)<1e-12
    bs=bounds(zeta,N,band,yi)
    u=bs["u"]; Iplus=(band*band-1)/4
    logcap=2*sqrt(Im*Iplus)*exact/(1-u)-.5*np.log1p(-u)
    uup=3*zeta/(4*pi*N)
    analytic=3*sqrt(3/(2*pi))*sqrt(Im)*sqrt(zeta)/N/((1-uup)*sqrt(1-2*zeta/(3*pi*N)))-.5*np.log1p(-uup)
    assert logcap<=analytic+1e-13
    return dict(zeta=zeta,N=N,band=band,yi=yi,clock=exact,logcap=logcap,universal_cap=analytic,clock_error=abs(exact-integ))

def solve(zeta,N,band,yi,ng,steps,kind):
    r,w=leggauss(ng)
    x=np.r_[(1+r)/2,1+(band-1)*(1+r)/2]
    w=np.r_[w/2,w*(band-1)/2]
    P=np.sign(x-1)
    v=x*np.sqrt(w); sv=P*v; j=v@sv
    W=2*abs(x-1)+2; D=2*(x-1)
    p=sqrt(zeta/N)/band
    c=p*p/(3*pi)
    gamma=sqrt(3*pi/(2*N))/p
    u0=sqrt(1/yi**2-c); u1=sqrt(1-c)
    dt=gamma*(u0-u1)/steps
    phase=np.exp(-1j*dt*D/2)
    M=np.eye(2*ng,dtype=complex); maxgain=1.
    for i in range(steps):
        y2=1/((u0+(u1-u0)*(i+.5)/steps)**2+c)
        k=(3/pi)*p*p*y2*kind
        vM=v@(phase[:,None]*M)
        M=(phase**2)[:,None]*M+(phase*sv)[:,None]*vM*(np.expm1(-1j*dt*k*j)/j if j else -1j*dt*k)
        if (i+1)%(max(1,steps//8))==0 or i==steps-1:
            maxgain=max(maxgain,la.svdvals(np.sqrt(W[:,None]/W)*M)[0])
    gain=la.svdvals(np.sqrt(W[:,None]/W)*M)[0]
    residual=np.max(abs((M.conj().T*P)@M-np.diag(P)))
    assert residual<3e-10
    assert np.log(maxgain)<=bounds(zeta,N,band,yi)["logcap"]+2e-10
    return dict(zeta=zeta,N=N,band=band,yi=yi,ng=ng,steps=steps,kind=kind,
                gain=gain,maxgain=maxgain,indefinite_residual=residual)

def frozen():
    b=.25; w=1.
    rows=[]
    for a in [.2,.3,.5]:
        target=2*b/np.sqrt(np.expm1(2/(a*w)))
        x,q=leggauss(180)
        up=b*(1+x)/2; wt=w*b*q/2
        def f(g): return a*np.sum(wt*4*up/(4*up*up+g*g))-1
        root=opt.brentq(f,target*.7,target*1.3,xtol=1e-15)
        err=abs(root/target-1)
        assert err<1e-7
        rows.append([a,target,root,err])
    return rows

if __name__=='__main__':
    cap=[bounds(z,N,L,y) for z in [.01,.1,1.] for N in [1,2,10,100] for L in [1.2,2,4,16,256,1e4] for y in [0.,.2]]
    rows=[]
    for z,N,L,y,kind in [(.01,1,2,.2,-1.),(.1,1,4,.2,-1.),(.1,1,4,.2,1/3),(.1,10,4,.2,-1.),(.1,1,16,.4,-1.),(1.,1,4,.2,-1.)]:
        scale=2 if L==16 else 1
        for n,nt in [(24,4096),(36,8192),(48,16384)]:
            rows.append(solve(z,N,L,y,n,scale*nt,kind))
    closed_rows=[closed(z,N,L,i) for z in [.01,.1,1.] for N in [1,10] for L in [1.2,4,64,1e4] for i in [.02,.5,.9]]
    print(json.dumps(dict(I_minus=Im,closed=closed_rows,bounds=cap,evolutions=rows,frozen=frozen()),indent=2))
