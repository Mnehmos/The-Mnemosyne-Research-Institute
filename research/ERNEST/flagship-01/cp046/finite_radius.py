"""Exact budget on an ingoing segment ending at a fixed nonzero radius."""
import csv
import mpmath as m
from run_cp046 import g,Q,bump,n
m.mp.dps=34
W=8
B=Q(lambda x:m.diff(g,x)**2,-9,9)/(12*m.pi)
H=Q(lambda x:m.diff(bump,x)**2,-1,1)/(12*m.pi*W)
E0=m.mpf(".001")
s0=m.mpf(4)  # v=4, u_f=0, r_f=2
with open("finite_radius.csv","w",newline="") as fs:
    wr=csv.writer(fs);wr.writerow(["width","core_amplitude","full_energy","R","Rsqrtwidth","asymptote"])
    for ell in map(m.mpf,(".25",".0625",".015625",".00390625",".0009765625",".000244140625")):
        def closure(a):
            deficit=-ell*Q(lambda z:m.expm1(2*a*g(z)),-9,9)
            return m.findroot(lambda b:W*Q(lambda z:m.expm1(2*b*bump(z)),-1,1,5)-deficit,(0,deficit/W))
        ac=m.sqrt(E0*ell/B)
        a=m.findroot(lambda x:B*x*x/ell+H*closure(x)**2-E0,(ac*m.mpf(".98"),ac))
        # u_i=-10 ell. The pre-entry f(u_i)=0 but divided difference need not be zero.
        u=lambda z:ell*(z-1)
        s=lambda z:s0-u(z)
        mass=Q(lambda z:m.expm1(2*a*g(z)),-9,9)
        d=lambda z:(m.log1p(ell*(mass-Q(lambda x:m.expm1(2*a*g(x)), -9,z))/s(z))-a*g(z))/(2*m.pi)
        sigma=lambda z:(a*a*m.diff(g,z)**2-a*m.diff(g,z,2))/(12*m.pi*ell**2)
        r=-4*(d(1)/s(1)**2-d(-9)/s(-9)**2+
             ell*Q(lambda z:sigma(z)/s(z)-d(z)/s(z)**3,-9,1))
        asym=m.sqrt(E0/B)*m.diff(g,1)/(3*m.pi*s0)
        wr.writerow([n(x) for x in [ell,a,a*a*B/ell+H*closure(a)**2,r,r*m.sqrt(ell),asym]])
    assert abs(r*m.sqrt(ell)/asym-1)<m.mpf('.02')
