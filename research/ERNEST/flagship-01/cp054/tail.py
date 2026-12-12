"""Explicit free-wave exterior tail bounds via repeated integration by parts."""
import csv,sys,math
from functools import lru_cache
from collections import defaultdict
import numpy as np
import sympy as S
from scipy.special import roots_legendre
from scipy.integrate import simpson
PI=np.pi
P=S.symbols('p',positive=True); X=S.symbols('x',real=True)
EP=S.sqrt(1+P**2)
UP=S.sqrt((EP+1)/(2*EP)); DN=P*UP/(EP+1)
b0=S.exp(1-1/(1-X*X))
Bfun=[S.lambdify(X,S.diff(b0,X,i),'numpy',cse=True) for i in range(6)]
Efun=[S.lambdify(P,S.diff(EP,P,i),'numpy',cse=True) for i in range(2,7)]
@lru_cache(None)
def funcs(f,Ppower,A):
    c=(UP if f=='g' else DN)*P**Ppower*EP**A
    return [S.lambdify(P,S.diff(c,P,i),'numpy',cse=True) for i in range(6)]
@lru_cache(None)
def terms(n):
    d={(0,(),0):1}
    for _ in range(n):
        d1=defaultdict(int)
        for (j,v,h),c in d.items():
            d1[j+1,v,h+1]+=c
            for i,k in enumerate(v):
                nv=tuple(sorted(v[:i]+(k+1,)+v[i+1:]))
                d1[j,nv,h+1]+=c
            d1[j,tuple(sorted(v+(2,))),h+2]-=(h+1)*c
        d=d1
    return sorted(d.items())
G,H=((.22,.85),(1.03,1.70))
@lru_cache(None)
def constants(band,f,power,ep,order=480):
    lo,hi=band; mid=(lo+hi)/2;width=(hi-lo)/2
    x,w=roots_legendre(order); p=mid+width*x
    norm=np.sqrt(width*(w@(Bfun[0](x)**2)))
    bf=[Bfun[j](x)/width**j/norm*np.sqrt(2/PI) for j in range(6)]
    fn=[ff(p) for ff in funcs(f,power,ep)]
    L=np.array([width*(w@np.abs(sum(math.comb(n,j)*bf[j]*fn[n-j] for j in range(n+1)))) for n in range(6)])
    return L
def edsup(band):
    a,b=band; c=1+a*a
    # Conservative, explicit analytic on the band, not sampled maxima.
    return {2:c**(-1.5),3:3*b*c**(-2.5),4:(3+12*b*b)*c**(-3.5),5:(45*b+60*b**3)*c**(-4.5)}
def single(band,f,power,ep,t,a,n,order=480,safety=1.02):
    L=constants(band,f,power,ep,order)*safety
    v=band[1]/np.hypot(1,band[1]);gap=a-t*v
    if gap<=0:return np.inf
    E=edsup(band)
    return sum(abs(c)*L[j]*math.prod(E[k] for k in d)*t**len(d)*gap**(.5-m)/np.sqrt(2*m-1)
               for (j,d,m),c in terms(n))
def pack(b,t,a,n,order=480):
    I=lambda f,p,e:single(b,f,p,e,t,a,n,order)
    return np.array([np.hypot(I('g',0,0),I('h',0,0)+I('h',-1,0)/a),
            np.hypot(I('g',0,1),I('h',0,1)+I('h',-1,1)/a),
            np.hypot(I('g',1,0),I('h',1,0)+I('h',0,0)/a+I('h',-1,0)/a**2)])
def pair(h,l):
    return (h[0]*l[1]+h[1]*l[0])/2+(h[0]*l[2]+h[2]*l[0])/4
def capped(b,T,W,n,order):
    t=T;a=T-W
    analytic=pack(b,t,a,n,order)
    p=b[1]
    return np.minimum(analytic,(1.,np.hypot(1,p),p))
def best_tail(T,W,order):
    vals=[]
    for n in (1,2,3,4):
        for m in (1,2,3,4):
            low,hi=pack(G,T,T-W,n,order),pack(H,T,T-W,m,order)
            # Every per-band estimate scales <=(T/t)^(n-1/2). Use the uncapped constants
            # for the simple closed integral, and keep a separate sharper capped integral.
            I0=2*T*W/(T-W)*pair(hi,low)/(n+m-1)
            x,w=roots_legendre(180);u=(x+1)/2
            L=np.minimum(low[:,None]*u**(n-.5),np.array([1.,np.hypot(1,G[1]),G[1]])[:,None])
            J=np.minimum(hi[:,None]*u**(m-.5),np.array([1.,np.hypot(1,H[1]),H[1]])[:,None])
            # ∫_0^1 pair/u; its integrand is monotonic apart from where both factors saturate;
            # this numerical improvement is only a comparison, not used as enclosure.
            Icap=T*W/(T-W)*(w@(pair(J,L)/u))
            vals.append((I0,Icap,n,m,low,hi))
    return min(vals,key=lambda z:z[0]),min(vals,key=lambda z:z[1])
if __name__=='__main__':
    with open('tail.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['T','W','mom_nodes','closed_tail_ratio','nL','nH','numeric_capped_tail_ratio','ncL','ncH','low_N','low_E','low_D','hi_N','hi_E','hi_D'])
        for T in (56,72,96,128,160,200):
            for o in (240,480,720):
                q,b=best_tail(T,6,o)
                row=[T,6,o,q[0],q[2],q[3],b[1],b[2],b[3],*q[4],*q[5]]
                w.writerow(row);f.flush();print(row,flush=True)
