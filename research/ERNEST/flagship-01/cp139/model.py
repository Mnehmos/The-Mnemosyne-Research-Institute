"""Reusable globally smooth CP138 comparison metric (including flat past)."""
import numpy as np
from scipy.special import expit
from radial import profile, target, gder, fix_poly, R

def switch(x):
    x=np.asarray(x,float)
    out=np.zeros_like(x);dx=np.zeros_like(x)
    out[x>=1]=1
    m=(x>0)&(x<1)
    v=x[m]
    w=expit(1/(1-v)-1/v)
    out[m]=w
    dx[m]=w*(1-w)*(1/v**2+1/(1-v)**2)
    return out,dx

class SmoothModel:
    def __init__(self,step=1,sigma=.025,method='r6'):
        if method not in ('gaussian','r4','r6') or sigma<=0:
            raise ValueError('method/sigma')
        self.sigma=sigma;self.method=method
        _,self.x,self.w,self.y=profile(step)
        base=self._der(R,3)[0]
        self.repair=[np.asarray(t)-base[k,:len(t)] for k,t in enumerate(target)]
    def _der(self,r,N):
        f=lambda ss:gder(r,ss,self.x,self.w,self.y,N=N)
        s=self.sigma
        if self.method=='gaussian':return f(s)
        if self.method=='r4':return (4*f(s)-f(2*s))/3
        return (64*f(s)-20*f(2*s)+f(4*s))/45
    def radial(self,r,N=2):
        rr=np.atleast_1d(r)
        d=self._der(rr,N)
        for i,x in enumerate(rr):
            for k,dd in enumerate(self.repair):
                d[i,k]+=fix_poly(dd,x,deg=N-1)
        return d
    def fields(self,t,r,T=1.):
        """Broadcast inputs. Return U, W=1/L, U_r, (log L)_r. T>0."""
        if T<=0:raise ValueError('T must be positive')
        tt,rr=np.broadcast_arrays(np.asarray(t,float),np.asarray(r,float))
        m=(rr>35)&(rr<75)&(np.abs(tt)<T)
        U=np.zeros_like(tt);W=np.ones_like(tt)
        Ur=np.zeros_like(tt);ellr=np.zeros_like(tt)
        if np.any(m):
            x=rr[m];tm=tt[m]
            # Avoid repeated evaluation for repeated radial positions.
            uq,idx=np.unique(x,return_inverse=True)
            data=self.radial(uq)[idx]
            a,da=switch((x-35)/7);b,db=switch((75-x)/7)
            f,_=switch((T-np.abs(tm))/(.75*T))
            k=f*a*b;kr=f*(da*b-a*db)/7
            value=data[:,:,0];der=data[:,:,1]
            a0=value[:,0]+tm*value[:,1]
            l0=tm*value[:,2]+.5*tm*tm*value[:,3]
            U[m]=k*a0;W[m]=np.exp(-k*l0)
            Ur[m]=kr*a0+k*(der[:,0]+tm*der[:,1])
            ellr[m]=kr*l0+k*(tm*der[:,2]+.5*tm*tm*der[:,3])
        return U,W,Ur,ellr

if __name__=='__main__':
    m=SmoothModel()
    r=np.array([0.,12.,46.,50.,52.,77.,120.])
    t=np.array([-1.1,-.5,-.2,-.05,0.,.05,.2])
    for dur in [.25,1.,4.]:
        a=m.fields(-dur-1,r,dur)
        assert np.all(a[0]==0) and np.all(a[1]==1)
        b=m.fields(t,0,dur)
        assert np.all(b[0]==0) and np.all(b[1]==1)
    # all histories agree on their common final plateau |t| <= .25/4
    one=m.fields(-.05,r,.25)
    for dur in [1.,4.]:
        other=m.fields(-.05,r,dur)
        assert all(np.array_equal(a,b) for a,b in zip(one,other))
    assert abs(m.fields(0.,50.)[0]-1.)<1.e-13
    print('exact flat and common final-slab controls passed')
