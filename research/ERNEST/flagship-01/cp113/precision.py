"""Independent Taub audit using endpoint subtraction at high precision."""
import mpmath as m
def calc(ratio, digits):
    with m.workdps(digits):
        k=m.mpf(2)/3
        r1=m.mpf(2)
        p=lambda d:k*(d-m.log1p(d))
        dr=lambda d:1/(d+p(d))
        R=m.mpf(ratio)
        d2=m.findroot(lambda d:m.quad(dr,[r1,d])-m.log(R),
                       (r1,r1*R**(1+k)),verify=True)
        # n1 can be arbitrarily normalized for given n2/n1. This does not change y.
        n1=m.mpf(1); n2=R
        p1=p(r1); p2=p(d2); h1=(r1+p1)/n1; h2=(d2+p2)/n2
        x1=h1/n1; x2=h2/n2; dp=p2-p1
        C=dp*(x1+x2)-(h2*h2-h1*h1)
        B=7*x2-x1-4*dp/n2**2
        y=2*C/(B+m.sqrt(B*B+48*C/n2**2))
        X=x2+4*y/n2**2; J=(dp+y)/(x1-X)
        vals=(y,y/(R-1)**3,C)
        return [m.nstr(v,25) for v in vals]
print('r, y, y/(r-1)^3, cold deficit (normalized n1=1)')
for R in ('1.000000000001','1.00000001','1.0001','1.001','1.01','2','5'):
    a,b=calc(R,72),calc(R,96)
    assert a==b,(a,b)
    print(R,*a)
