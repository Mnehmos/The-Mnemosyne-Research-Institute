"""Poisson alias bridge and analytic exterior allowance."""
import math,json,csv,sys
from functools import lru_cache
import numpy as np
from scipy.special import zeta,roots_legendre
from tail import G,H,Bfun,constants,terms,edsup,pack,pair,best_tail
from pathlib import Path
iv=Path("constants_interval.json")
INTERVAL=json.loads(iv.read_text()) if iv.exists() and '--nominal' not in sys.argv else None
def cst(b,f,p,e):
    key='L' if b==G else 'H'
    if INTERVAL is not None:
        return np.array(INTERVAL[key]['weighted'][str((f,p,e))])
    return constants(b,f,p,e,720)*1.02
def norme(b,n,R):
    if INTERVAL is not None:
        J=INTERVAL['L' if b==G else 'H']
        l=J['b2_deriv'][n]; integral=J['b2_integral_lower']
    else:
        a,d=b;w=(d-a)/2; x,q=roots_legendre(720); fs=[Bfun[j](x) for j in range(n+1)]
        l=w**(1-n)*(q@abs(sum(math.comb(n,j)*fs[j]*fs[n-j] for j in range(n+1))))*1.02
        integral=w*(q@fs[0]**2)/1.02
    e=2*zeta(n)*(2*R)**(-n)*l/integral
    return (1-e)**(-.5)-1 if e<1 else np.inf
def aterm(b,f,p,e,T,R,n):
    """Absolute alias image sum in the continuum normalization."""
    A=cst(b,f,p,e); gap=R-T*b[1]/np.hypot(1,b[1]);E=edsup(b)
    return 2*sum(zeta(m)*abs(c)*A[j]*math.prod(E[z] for z in d)*T**len(d)/gap**m for (j,d,m),c in terms(n))
def er(b,T,R,n):
    f=lambda a,c,d:aterm(b,a,c,d,T,R,n)
    v=np.array([np.hypot(f('g',0,0),2*f('h',0,0)),np.hypot(f('g',0,1),2*f('h',0,1)),
                np.hypot(f('g',1,0),1.5*f('h',1,0))])*np.sqrt(R)
    p=b[1]; # Normalization residual multiplies the normalized box packet.
    return v+norme(b,n,R)*np.array([1.,np.hypot(1,p),p])
def interval_pack(b,T,a,n):
    if INTERVAL is None:
        return pack(b,T,a,n,720)
    v=b[1]/np.hypot(1,b[1]);E=edsup(b);g=a-T*v
    def II(f,p,e):
        A=cst(b,f,p,e)
        return sum(abs(c)*A[j]*math.prod(E[k] for k in d)*T**len(d)*g**(.5-m)/np.sqrt(2*m-1) for (j,d,m),c in terms(n))
    return np.array([np.hypot(II('g',0,0),II('h',0,0)+II('h',-1,0)/a),np.hypot(II('g',0,1),II('h',0,1)+II('h',-1,1)/a),
        np.hypot(II('g',1,0),II('h',1,0)+II('h',0,0)/a+II('h',-1,0)/a**2)])
def bridge(T,R,W):
    norm=lambda b:np.array([1.,np.hypot(1,b[1]),b[1]])
    ss=[]
    for n in (2,3,4):
        for m in (2,3,4):
            l=er(G,T,R,n);h=er(H,T,R,m)
            difference=pair(h,norm(G))+pair(norm(H),l)
            ss.append((difference,n,m,*l,*h))
    delta=min(ss)
    radial=min(pair(interval_pack(H,T,R,m),interval_pack(G,T,R,n)) for n in (1,2,3,4) for m in (1,2,3,4))
    late=min((2*T*W/(T-W)*pair(interval_pack(H,T,T-W,m),interval_pack(G,T,T-W,n))/(n+m-1),n,m) for n in (1,2,3,4) for m in (1,2,3,4))
    time=4*W+2*W*np.log((T-W)/W)
    return [T,R,W,int(INTERVAL is not None),*delta,time*delta[0],time*radial,*late]
if __name__=='__main__':
    with open('bridge_iv.csv' if INTERVAL is not None else 'bridge_nominal.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('T R W interval_inputs alias_uniform alias_nL alias_nH errL_N errL_E errL_D errH_N errH_E errH_D alias_integrated radial_integrated late late_nL late_nH'.split())
        for T,R in [(72,220),(96,260),(128,300),(128,360),(160,360),(200,440)]:
            a=bridge(T,R,6);w.writerow(a);f.flush();print(a,flush=True)
