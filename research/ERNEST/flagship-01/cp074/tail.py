"""Analytic omitted-angular-sector trace ceiling for finite-shell duals."""
import json
from math import sqrt,pi,ceil,hypot

def allowance(R,m,zeta,t,Kmax):
    l0=ceil((R+Kmax)/2)
    assert Kmax>l0>=R
    b=(2*l0+3)/R
    v=2/(b+sqrt(b*b-4)) # stable small root v+1/v=b
    s=v*v
    K0=Kmax+1
    S1=K0/(1-s)+s/(1-s)**2
    S2=K0*K0/(1-s)+2*K0*s/(1-s)**2+s*(1+s)/(1-s)**3
    return (16*zeta/(3*pi))*R*R*s**(Kmax-l0)*((m+2*t*hypot(m,1))*S1+S2/R)
if __name__=='__main__':
 for a in map(json.loads,open('energy.jsonl')):
    d=a['basic'];s=a['short'];eps=allowance(d['R'],d['m'],d['zeta'],s['t'],d['Kmax'])
    print(json.dumps(dict(R=d['R'],zeta=d['zeta'],Kmax=d['Kmax'],n=d['n'],
                          upper_finite=s['dual_upper'],omitted_bound=eps,upper_with_tail=s['dual_upper']+eps)))
