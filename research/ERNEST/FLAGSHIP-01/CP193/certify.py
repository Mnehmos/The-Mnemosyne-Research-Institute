#!/usr/bin/env python3
"""Certified rational enclosures conditional on CP179/182/189 inputs."""
from fractions import Fraction as F
from math import isqrt, factorial
import json, sys
PI0,PI1=F(314159,100000),F(22,7)
CUTOFF=128
D=10**25
BASE=F(1,128)
a=1/sum((BASE**i/F(factorial(i)) for i in range(8)),F(0))
exp_table=[D]
for j in range(128*55):
    exp_table.append((exp_table[-1]*a.numerator+a.denominator-1)//a.denominator)
def exp_up(x):
    """Rational upper bound on exp(-x), for x>=0."""
    n=int(x*128)
    assert n>=0
    return F(exp_table[min(n,len(exp_table)-1)],D)
def sqrt_down(x,n=10**6):
    assert x>=0
    return F(isqrt((x.numerator*n*n)//x.denominator),n)
def dec_up(v,n=6):
    d=10**n
    n0=(d*v.numerator+v.denominator-1)//v.denominator
    return f'{n0//d}.{n0%d:0{n}d}'
def bracket(q,rho1,e_global,r):
    m0=4*PI1*rho1*((1+q)/3+q)
    bb=8*PI1*rho1*(1+q)/3
    return m0,bb,max(e_global,1-m0*r*r/(2*(1-bb*r*r)))
def A(r):return F(200,49)/(r*r)
def B(r,k):return F(13,10)*(1+F(k)/(r-F(13,20)))
def bound(q,rho0,rho1,e_global,r,sigmas,step):
    m0,bb,e0=bracket(q,rho1,e_global,r)
    rbs=[r+F(j,2) for j in range(1,1+int(2*(F(17)-r)))]
    collars=[]
    for b in rbs:
        assert (b+F(13,20))<18 and 1-bb*b*b>0
        der=m0*b/sqrt_down(1-bb*b*b)
        assert der<1
        collars.append((b,(b-r)*F(10,13),e0**2*(1-der),F(13,10)*A(r)))
    result={sig:[F(0),F(0),F(0)] for sig in sigmas}
    channels={}
    for k in range(1,CUTOFF+1):
        c=(sqrt_down(1+(k/r)**2)+F(1,10**6))/2
        ef=max(e0,c)+2
        n=int((ef-e0)/step)+1
        b0=B(r,k); a0=A(r)
        rows=[]
        cache=[(l,F(k*(k-1),1)/(b*b)+m2,ab,B(b,k)) for b,l,m2,ab in collars]
        for i in range(n):
            E=e0+i*step; H=E+step
            pref=a0*(H+b0)
            for l,u,ab,bc in cache:
                if u>H**2:
                    pp=ab*(H+bc)*exp_up(2*l*sqrt_down(u-H**2))
                    pref=min(pref,pp)
            rows.append((E,pref))
        end=e0+n*step; dc=end-c
        for sig in sigmas:
            ss=F(sig)
            factor=4*ss*ss
            # w(E)=P(N(0,1)>=2s(E-c)) is decreasing, while prefix count grows.
            z=sum(pref*(1 if E<c else exp_up(2*ss*ss*(E-c)**2)/2) for E,pref in rows)*step
            t=factor*dc
            ztail=a0*exp_up(2*ss*ss*dc*dc)/2*((end+b0)/t+1/(t*t))
            conv=2*k/PI0*(1/rho0) # 100*(Gm^2) = 1 at benchmark.
            pct=(z+ztail)*conv
            result[sig][0]+=pct
            result[sig][1]+=ztail*conv
            result[sig][2]=max(result[sig][2],pct)
            if sig==3:channels[k]=dec_up(pct)
    # For k>=129, use b=5r/4 and u=(3/5)k/r. On [0,b], B^2-|B_x| >=0.
    b=5*r/4
    assert m0*b/sqrt_down(1-bb*b*b)<1
    k=CUTOFF+1
    assert F(16,25)*(1-F(1,k))-F(9,25)>=F(1,4)
    assert F(3,5)+F(13,10)*r/k+F(13,10)*r/(b-F(13,20))<2
    assert F(3,5)+F(13,10)*r/k+F(13,10)*r/(r-F(13,20))<F(23,10)
    h=F(97,1000)/r
    assert k*h<=k/(10*r)-r/(4*k)
    assert 16*k*h>=1
    assert exp_up(F(1,6))*(F(k+1,k))**3<F(88,100)
    low=(6*A(r)/(PI0*r*r*rho0))*k**3*exp_up(F(k,6))/(1-F(88,100))
    tails={}
    for s in sigmas:
        gamma=2*s*s*h*h
        assert exp_up(gamma*(2*k+1))*F(k+1,k)<F(93,100)
        hi=A(r)/(PI0*rho0)*k*exp_up(gamma*k*k)*((F(23,10)/r)/(4*s*s*h) + 1)/(1-F(93,100))
        tails[s]=low+hi
    return {'e0_floor_enclosure':[dec_up(e0-F(1,10**6)),dec_up(e0)],'widths':{str(s):{'percent_upper':dec_up(v[0]+tails[s]),
       'integral_tail_percent':dec_up(v[1]),'angular_tail_percent':dec_up(tails[s]),
       'max_channel_percent':dec_up(v[2])} for s,v in result.items()},
       'sigma3_first_channels_pct':{k:v for k,v in channels.items() if k<=24}}
param=[('weak',F('.14'),F('.000116253'),F('.000116285'),F('.88')),
       ('strong',F('.32'),F('.000163678'),F('.000163728'),F('.78'))]
if __name__=='__main__':
    step=F(sys.argv[1]) if sys.argv[1:] else F(1,20)
    out={}
    for name,*p in param:
        for r in [4,12]:
            out[f'{name}_r{r}']=bound(*p,F(r),[2,3,4,6,10,20],step)
            print(name,r,[(k,v['percent_upper']) for k,v in out[f'{name}_r{r}']['widths'].items()],file=sys.stderr,flush=True)
    print(json.dumps({'step':str(step),'cutoff':CUTOFF,'bounds':out},indent=2))
