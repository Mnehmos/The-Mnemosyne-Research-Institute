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
    # Precompute rational spectral prefixes; both A choices hold on the same shell.
    modes=[]
    for k in range(1,N+1):
        mu=sqrt_down(1+(k/r)**2); M=mu+F(1,10**6); c=M/2
        eta=F(13,20*k)
        esopt=[]
        if k>=r:
            for frac in (F(54,100),F(57,100),F(60,100),F(64,100),F(70,100)):
                es=frac*M
                assert es<=F(3,4)*mu
                cosU=(es+eta)/mu
                assert cosU<1
                esopt.append((es,nu(k,es) if es>=e0 else F(0),4*(1-cosU*cosU)))
        modes.append((k,c,M,eta,esopt))
    def up(x):
        q=10**20
        return F((q*x.numerator+x.denominator-1)//x.denominator,q)
    for s in sigmas:
        sums=[F(0),F(0),F(0)]
        for k,c,M,eta,esopt in modes:
            def old(a):
                delta=e0-a
                assert delta>0
                tau=4*s*s*delta
                d=c-a; H=e0+B(r,k)
                return 2*A(r)*s*exp_up(2*s*s*delta*delta)*(d*H/tau+(d+H)/tau**2+2/tau**3)
            conv=k/PI0/rho
            if k<r:
                best=[old(c),F(0),F(0)]
            else:
                best=[old(c),F(0),F(0)] if c<e0 else None
                for f in (F(1,8),F(1,4),F(3,8),F(1,2),F(5,8),F(3,4)):
                    b=(e0-eta)*f
                    assert b>0
                    t0=(e0+eta+b)/2
                    if c<=t0:continue
                    low_t=old(t0)
                    for es,pref,C2 in esopt:
                        E=max(es,e0); h=E-c
                        assert h>0
                        low_e=pref/(4*s*s*b*C2)
                        u=4*s*s*h
                        high_e=M*M/(2*b)*A(r)*exp_up(2*s*s*h*h)*(E+B(r,k)+1/u)
                        combo=[low_t,low_e,high_e]
                        if best is None or sum(combo)<sum(best):best=combo
                assert best is not None
            for j,x in enumerate(best):sums[j]+=up(x*conv)
        tail=cp193_tail(r,rho,N+1,s)
        res[str(s)]={'percent_upper':dec_up(sum(sums)+tail),'old_far_t':dec_up(sums[0]),
            'spin_aware_low_energy':dec_up(sums[1]),'spin_aware_high_energy':dec_up(sums[2]),
            'cp193_angular_tail':dec_up(tail)}
    return dict(geometry_log_lapse_gradient_upper=dec_up(geom),e0_floor=dec_up(e0-F(1,10**6)),widths=res)
out={}
for name,*P in param:
    for r in (4,12):
        val=partial(*P,F(r),[4,6,8,9,10,11,12,14,16,20,24,32])
        out[f'{name}_r{r}']=val
        print(name,r,[(s,x['percent_upper']) for s,x in val['widths'].items()],file=__import__('sys').stderr)
print(json.dumps(out,indent=2))
