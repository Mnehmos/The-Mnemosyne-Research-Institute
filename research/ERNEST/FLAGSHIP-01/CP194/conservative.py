#!/usr/bin/env python3
"""Outward rational ceilings for the spin-aware even-stress proof."""
from fractions import Fraction as F
from base193 import A,B,PI0,exp_up,sqrt_down,dec_up,bracket,param
import json
N=128
def cp193_tail(r,rho,k,s):
    assert k>=129
    h=F(97,1000)/r
    gamma=2*s*s*h*h
    assert exp_up(gamma*(2*k+1))*F(k+1,k)<F(93,100)
    low=6*A(r)/(PI0*r*r*rho)*k**3*exp_up(F(k,6))/(1-F(88,100))
    hi=A(r)/(PI0*rho)*k*exp_up(gamma*k*k)*((F(23,10)/r)/(4*s*s*h)+1)/(1-F(93,100))
    return low+hi
def prefixes(q,r,rho1,eg):
    m0,bb,e0=bracket(q,rho1,eg,r)
    assert m0*r*r/(1-bb*r*r)<F(1,2)
    assert e0>=F(78,100) and e0<=1
    # .75+.1625/sqrt(2) < sqrt(3)/2, certifies sin(delta) >= 1/2.
    assert F(3,4)+F(13,80)/sqrt_down(F(2)) < sqrt_down(F(3))/2
    assert F(13,40)<e0/2
    collars=[]
    for j in range(1,1+int(2*(F(17)-r))):
        b=r+F(j,2); d=m0*b/sqrt_down(1-bb*b*b)
        assert d<1
        collars.append((b,e0**2*(1-d),F(20,13)*(b-r)))
    def nu(k,E):
        pref=A(r)*(E+B(r,k))
        for b,mass,L in collars:
            u=k*(k-1)/(b*b)+mass
            if u>E*E:
                pref=min(pref,F(13,10)*A(r)*(E+B(b,k))*exp_up(L*sqrt_down(u-E*E)))
        return pref
    return e0,nu,m0*r*r/(1-bb*r*r)
def partial(q,rho,rho1,eG,r,sigmas):
    e0,nu,geom=prefixes(q,r,rho1,eG)
    res={}
    for s in sigmas:
        sums=[F(0),F(0),F(0)]
        for k in range(1,N+1):
            mu=sqrt_down(1+(k/r)**2); M=mu+F(1,10**6); c=M/2
            eta=F(13,20*k)
            t0=(3*e0+eta)/4
            a=c if k<r else min(c,t0)
            delta=e0-a
            assert delta>0
            tau=4*s*s*delta
            D=c-a; H=e0+B(r,k)
            # CP182 nonpositive feature truncated at a, with t0 separation.
            old=2*A(r)*s*exp_up(2*s*s*delta*delta)*(D*H/tau+(D+H)/tau**2+2/tau**3)
            conv=k/PI0/rho
            sums[0]+=old*conv
            if k<r or c<=t0:continue
            # 0.6 M remains safely below 0.75 mu and above the rounded c.
            es=F(3,5)*M
            assert es<=F(3,4)*mu
            b=(e0-eta)/2
            if es>=e0:
                sums[1]+=nu(k,es)/(4*s*s*b)*conv
            E=max(es,e0); h=E-c
            assert h>0
            u=4*s*s*h
            sums[2]+=M*M/(2*b)*A(r)*exp_up(2*s*s*h*h)*(E+B(r,k)+1/u)*conv
        tail=cp193_tail(r,rho,N+1,s)
        res[str(s)]={'percent_upper':dec_up(sum(sums)+tail),'old_far_t':dec_up(sums[0]),
            'spin_aware_low_energy':dec_up(sums[1]),'spin_aware_high_energy':dec_up(sums[2]),
            'cp193_angular_tail':dec_up(tail)}
    return dict(geometry_log_lapse_gradient_upper=dec_up(geom),e0_floor=dec_up(e0-F(1,10**6)),widths=res)
out={}
for name,*P in param:
    for r in (4,12):
        val=partial(*P,F(r),[4,6,8,10,12,16,20,24,32,48,64])
        out[f'{name}_r{r}']=val
        print(name,r,[(s,x['percent_upper']) for s,x in val['widths'].items()],file=__import__('sys').stderr)
print(json.dumps(out,indent=2))
