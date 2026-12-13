#!/usr/bin/env python3
import json,math
import numpy as np
from scipy.optimize import brentq,minimize_scalar
pi=math.pi
def F(b):
    return (1+b**1.5)**2/(b*(1-b*b))
t=brentq(lambda s:2*s**3+3*s**4-1,0,1)
beta=t*t
Bflat=2/pi*F(beta)
Bround=16/9*Bflat
assert abs(F(beta)-minimize_scalar(F,bounds=(.1,.85),method="bounded").fun)<1e-9

def round_count(r):
    n=math.floor(r-1.5+1e-13)
    return max(0,(n+1)*(n+2)*(n+3)//3)
def exact_round(L,b=beta):
    r=L; C=0.; occ=0
    for _ in range(300):
        s=r*b
        top=round_count(r); low=round_count(s)
        if top==0:break
        if top>low:
            min_e=low_shell(s)
            C+=(sqrt(top)+sqrt(low))**2/min_e
            occ+=1
        r=s
    return 6*pi*C/(pi*pi*L*L),occ # 4g=6*pi G; C(r)=N count/pi² in R=1
def low_shell(x):
    return max(0,math.floor(x-1.5+1e-13)+1)+1.5
sqrt=math.sqrt
def near_lattice(xmax):
    R=math.ceil(xmax+.5)
    axis=np.arange(-R,R+1,dtype=float)+.5
    d=np.sqrt((axis[:,None,None]**2+axis[None,:,None]**2+axis[None,None,:]**2).ravel())
    return np.sort(d[d<=xmax+1e-12])
def flat_lattice(L,b=beta):
    a=near_lattice(L); C=0.;r=L;occ=0
    while r>=a[0]:
        s=r*b
        top,low=np.searchsorted(a,[r,s],side='right')
        if top>low:
            C+=(sqrt(top)+sqrt(low))**2/a[low]
            occ+=1
        r=s
    # periodic length 2π, density of two positive bands is 2/(2π)^3 times point count
    return 6*pi*(2/(2*pi)**3)*C/L**2,occ

if __name__=='__main__':
    rr=[(s,*exact_round(s),3*round_count(s)/s**3) for s in [1.5,2.5,3.5,5.5,10.5,20.5,50.5,100.5,1000.5,100000.5]]
    assert all(q[1]<Bround+1e-10 and q[-1]<=16/9+1e-13 for q in rr)
    fl=[(L,*flat_lattice(L)) for L in [1.,2.,4.,8.,16.,32.,64.]]
    print(json.dumps(dict(beta=beta,Cflat=Bflat,Cround=Bround,Bbeta_04=2/pi*F(.4),
                          SEC_flat=1/(2*Bflat),SEC_round=1/(2*Bround),
                          NEC_flat=2/(3*Bflat),NEC_round=2/(3*Bround),
                          round=rr,lattice=fl),indent=2))
