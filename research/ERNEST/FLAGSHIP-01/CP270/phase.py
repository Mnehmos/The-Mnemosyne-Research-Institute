"""Isoconstrained launch-phase fibre in the conjugate paired-spinor class."""
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline
from scipy.special import expit

def smooth(u):
    z=np.clip(u,0,1)
    v=6*z**5-15*z**4+10*z**3
    w=30*z**2*(1-z)**2
    return v,w

def window(s,l,h):
    mid=0.
    yu,dy=smooth((s-l)/(mid-l)); yd,dd=smooth((h-s)/(h-mid))
    return yu*yd,dy*yd/(mid-l)-yu*dd/(h-mid)

def limits(s,u,v):
    c=(u+v)/np.sqrt(2);a=(u-v)/np.sqrt(2)
    C=abs(c)**2;A=abs(a)**2;H=C-A
    j=np.argmin(abs(s))
    ok=lambda i:abs(H[i])>.05*(A[i]+C[i]) and H[i]*H[j]>0
    assert ok(j)
    l=h=j
    while l>0 and ok(l-1) and s[l]>=-.16:l-=1
    while h<len(s)-1 and ok(h+1) and s[h]<=.16:h+=1
    # Round inward to 1 mm in solver-coordinate units and keep a 2 mm guard.
    return np.ceil(s[l]*1000)/1000+.002,np.floor(s[h]*1000)/1000-.002

class Shape:
    def __init__(self,source,l,h,eta):
        self.l,self.h,self.eta=l,h,eta
        s=np.linspace(l,h,12001)
        u,v,up,vp,R,S=source(s)
        d,dp=self.phip(s,u,v,R,S)
        phi=cumulative_simpson(dp,x=s,initial=0)
        self.Phi=CubicSpline(s,phi)
        self.source=source
    def phip(self,s,u,v,R,S):
        l,h,eta=self.l,self.h,self.eta
        C=(u+v)/np.sqrt(2);A=(u-v)/np.sqrt(2)
        P,Q=abs(C)**2,abs(A)**2
        a,b=window(s,l,h);d=eta*a
        ok=(s>l)&(s<h)
        gq=np.zeros_like(s,dtype=float)
        dQ=4*np.imag(A.conj()*C*np.expm1(1j*d))
        assert np.all(abs(P[ok]-Q[ok])>.046*(P[ok]+Q[ok]))
        gq[ok]=-(np.exp(S[ok])/R[ok]*dQ[ok]+(P[ok]+Q[ok])*eta*b[ok])/(2*(P[ok]-Q[ok]))
        return d,gq
    def apply(self,s,u,v,up,vp,R,S):
        l,h,eta=self.l,self.h,self.eta
        d,fp=self.phip(s,u,v,R,S);_,dd=window(s,l,h)
        f=self.Phi(np.clip(s,l,h))
        A=(u-v)/np.sqrt(2);C=(u+v)/np.sqrt(2)
        Ap=(up-vp)/np.sqrt(2);Cp=(up+vp)/np.sqrt(2)
        m=np.exp(1j*(f-d/2));p=np.exp(1j*(f+d/2))
        AT=m*A;CT=p*C
        AS=m*(Ap+1j*(fp-eta*dd/2)*A);CS=p*(Cp+1j*(fp+eta*dd/2)*C)
        if eta==0:return u,v,up,vp
        return (CT+AT)/np.sqrt(2),(CT-AT)/np.sqrt(2),(CS+AS)/np.sqrt(2),(CS-AS)/np.sqrt(2)
