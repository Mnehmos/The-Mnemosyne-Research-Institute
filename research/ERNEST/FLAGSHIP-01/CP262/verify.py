"""CP262 exact identities plus independent quadrature; Python 3 stdlib only."""
from math import sin, cos, tan, sqrt, pi
import csv, random

def q(f, a, b, N):
    h = (b-a)/N
    return h/3*(f(a)+f(b)+sum((4 if i%2 else 2)*f(a+i*h) for i in range(1,N)))

rng=random.Random(262)
for _ in range(1000):
    F=rng.uniform(1e-5,1.0)
    v=rng.uniform(0,4)
    z=sqrt(v*v+F)+v
    y=F/z
    assert z>=max(2*v,sqrt(F)) and abs(y*z-F)<3e-16
    G,R=1,rng.uniform(.5,5)
    rho,p,j=(rng.uniform(-2,2) for _ in range(3))
    mixed=-(1-F)/R+4*pi*G*R*(rho-p)
    own=-4*pi*G*R*(rho+p-2*j)
    alt=(8*pi*G*R*R*(rho-j)-(1-F))/(2*R)
    assert abs((mixed-own)/2-alt)<2e-13
A=G=1
params=[(2,1,1),(3,2,1),(2,1,0.2),(1.0001,1,0.0001)]
with open('results.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['a','b','c','eps','F_launch','in_slope','out_slope','first_marginal_eta','in_affine_window','stress_bound_over_rho0','asymptotic_ratio','budget_defect_in','budget_defect_out'])
    for a,b,c in params:
      for eps in [0.05,0.01,0.002,0.0004,0.00008]:
        chi0, chib=pi/2-a*eps,pi/2-b*eps
        t0,t1=c*eps,2*b*eps
        B=lambda eta:A*cos(eta/2)**2
        rho=lambda eta:3*A/(8*pi*G*B(eta)**3)
        V=lambda e,s,chi:(B(t0)/B(e))*(-tan(e/2)*sin(chi)+s*cos(chi))
        vv=[V(t0,s,chi0) for s in [-1,1]]
        assert vv[0]<0<vv[1] and chi0<chib
        F=-vv[0]*vv[1]
        # Alternative formula (susceptible to cancellation as eps decreases).
        assert abs(F-(1-A/B(t0)*sin(chi0)**2))<1e-15
        assert abs(V(t1,1,chib))<1e-15
        # Inside dust, d lambda/d eta=B(eta)^2/B(t0).
        L=q(lambda e:B(e)**2/B(t0),t0,t1,256)
        I=q(lambda e:B(e)*sin(chi0-(e-t0))*B(e)**2/B(t0),t0,t1,256)
        # Exact launch-radius-dust normalization, not an evolved exotic source.
        ratio=-vv[0]/(4*pi*G*I)/(3/(8*pi*G*A*A))
        limit=2*(a+c/2)/(3*(2*b-c))
        defects=[]
        for s,v0 in zip([-1,1],vv):
          stop=t1 if s<0 else min(t1,t0+chib-chi0)
          chi=lambda e:chi0+s*(e-t0)
          integ=q(lambda e:4*pi*G*B(e)*sin(chi(e))*rho(e)*B(t0),t0,stop,256)
          defects.append(abs(V(stop,s,chi(stop))-v0+integ))
          assert defects[-1]<8e-16
        if eps<=.002:
          assert abs(ratio/limit-1)<.0002 and abs(L/eps/(2*b-c)-1)<.0002
        w.writerow([a,b,c,eps,F,*vv,t1,L,ratio,limit,*defects])
print('PASS: 1000 algebra cross-checks and 20 two-ray exact-dust replays.')
