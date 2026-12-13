import numpy as np
import json
from numpy.polynomial.legendre import leggauss

def uniform(z,r,R,inside):
    """Unit source (-lap+z**2)^-1 and radial derivative at fixed R."""
    if abs(z)<1e-12:
        return (np.where(inside,R*R/2-r*r/6,R**3/(3*r)),
                np.where(inside,-r/3,-R**3/(3*r*r)))
    zp=z*r; Z=z*R
    p=np.exp(-z*np.abs(R-r)); q=np.exp(-z*(R+r))
    Y=(p-q)/(2*z*r)
    dy=(z*np.where(inside,p+q,-p+q))/(2*z*r)-Y/r
    ins=(1-(1+Z)*Y)/z**2
    dins=-(1+Z)*dy/z**2
    out=((Z-1)*p+(Z+1)*q)/(2*z**3*r)
    return np.where(inside,ins,out),np.where(inside,dins,(-z-1/r)*out)

def setup(r,e,g,w):
    a=np.arccos(np.clip((1-r[:,0])/e,-1,1))
    lo=np.stack([a*0,a],axis=1)[...,None]
    hi=np.stack([a,a*0+np.pi],axis=1)[...,None]
    theta=lo+(g+1)*(hi-lo)/2
    R=1-e*np.cos(theta); s=theta-e*np.sin(theta)
    # ds/dtheta=R; factor 3/R^3 in normalized field; even source -> 1/pi.
    weights=3/R**2*(hi-lo)*w/(2*np.pi)
    return R,s,weights

def run(e,v,ratio,N,nr,nt):
    m=v*ratio
    r=np.unique(np.r_[np.linspace(.035,2.25,nr),1-e,1+e])[:,None]
    g,w=leggauss(int(1.15*N)+40)
    R,s,weights=setup(r,e,g,w)
    ij=np.broadcast_to(np.array([False,True])[None,:,None],R.shape)
    c=np.zeros((len(r),nt//2+1),complex); d=c.copy()
    for n in range(N+1):
        z=np.sqrt(m*m-(n*v)**2+0j).conjugate()
        y,dy=uniform(z,r[...,None],R,ij)
        J=weights*np.cos(n*s)
        c[:,n]=np.sum(J*y,axis=(1,2))
        d[:,n]=np.sum(J*dy,axis=(1,2))
    def periodic(coeff,der=False):
        return np.fft.irfft(np.conj(coeff)*(1j*v*np.arange(coeff.shape[1]) if der else 1),n=nt,axis=1)*nt
    dr=periodic(d); dt=periodic(c,True)
    # Evaluate instantaneous field; solve Kepler equation by Newton.
    ph=np.linspace(0,2*np.pi,nt,endpoint=False); th=ph.copy()
    for _ in range(24): th-=(th-e*np.sin(th)-ph)/(1-e*np.cos(th))
    R0=1-e*np.cos(th); Rdot=v*e*np.sin(th)/R0
    S,dS=uniform(m,r,R0,r<R0)
    SR=R0*(np.exp(-m*np.abs(r-R0))-np.exp(-m*(r+R0)))/(2*m*r)
    qdr=3*dS/R0**3
    qdt=3*(SR-3*S/R0)*Rdot/R0**3
    factor=v*v*r/3
    minus=-factor*(dt-dr); plus=-factor*(dt+dr); qm=-factor*(qdt-qdr); qp=-factor*(qdt+qdr)
    field=periodic(c)
    return {'e':e,'v0':v,'ratio':ratio,'mA':m,'N':N,'nr':len(r),'nt':nt,
            'compactness2GM_Rmin':2*v*v/(1-e),'max_speed':v*e/np.sqrt(1-e*e),
            'max_abs_phi_over_sqrt3':float(np.max(abs(v*v*field/3))),
            'minus_span':[float(minus.min()),float(minus.max())],
            'plus_span':[float(plus.min()),float(plus.max())],
            'max_abs_retarded_minus_QS':float(max(np.max(abs(minus-qm)),np.max(abs(plus-qp)))),
            'max_abs_QS':float(max(np.max(abs(qm)),np.max(abs(qp)))),
            'max_n_last16_slope_coeff':float(np.max(np.abs(factor*(d[:,N-15:N+1])+0j))+
                                     np.max(abs(factor*c[:,N-15:N+1]*v*np.arange(N-15,N+1)))),
            'scaled_limit_center_static_error':float(abs(uniform(0.,.3,1.1,True)[0]-(1.1**2/2-.3**2/6)))}

cases=[(.4,.08,20.4),(.82,.08,20.4),(.82,.08,4.001),(.82,.08,3.999),(.4,.04,60.4)]
if __name__=='__main__':
    for m in (.04,1.6,6.):
      for r in (.13,.8,1.23):
        eps=1e-5
        a,b=uniform(m,r,1.,r<1)
        derivative=(uniform(m,r+eps,1.,r+eps<1)[0]-uniform(m,r-eps,1.,r-eps<1)[0])/(2*eps)
        assert abs(b-derivative)<2e-7
    for z in (.0004,-.0004j):
      for r in (.13,.8,1.23):
        a,b=uniform(z,r,1.,r<1); A,B=uniform(0.,r,1.,r<1)
        assert abs(a-A)<.0002 and abs(b-B)<2e-5
    rows=[run(*case,N,nr,nt) for case in cases for N,nr,nt in [(72,45,512),(144,65,768),(256,91,1024)]]
    print(json.dumps(rows,indent=2))
