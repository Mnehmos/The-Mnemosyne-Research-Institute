"""Exact massless anisotropic control and verified rational root intervals."""
import json
from fractions import Fraction as F
from mpmath import iv
iv.dps=48

def I(x):return iv.mpf(x.numerator)/x.denominator if isinstance(x,F) else iv.mpf(x)
def iso_bounds(a,b):return iv.mpf([I(a).a,I(b).b])
def bisect(fun,a,b):
    assert fun(a)<0<fun(b)
    for _ in range(75):
        c=(a+b)/2
        if fun(c)<0:a=c
        else:b=c
    return a,b
def end(x):return [str(x.a),str(x.b)]
def intn(a,b,n):return (b**(n+1)-a**(n+1))/(n+1)
def analytic_control():
    # Dimensionless with N b^3/(2*pi^2) for D, N b^4/(2*pi^2) for stress.
    d=e=s=p=F(0)
    rows=[
      (F(51,50),F(11,10),F(1,10),F(1,300),1),
      (F(9,10),F(49,50),F(1,20),F(1141,1200),-1)]
    for a,b,f,t2,hp in rows:
        nn=f*intn(a,b,2); y=f*intn(a,b,3)
        d+=hp*nn
        e+=hp*(y-nn)
        s+= hp*y*t2
        p+=hp*y
    assert d>0 and e+s<0 and e+p/3>0 and e+(p-s)/2>0
    # b=1 fixes G* N exactly from b=3*pi*G*D.
    z=I(F(2,3)*F(11,10)**2)/I(d)*iv.pi
    return dict(D=str(d),rho_eps=str(e),Pkin_ray=str(s),null_ray=str(e+s),
                null_iso=str(e+p/3),null_transverse=str(e+(p-s)/2),zeta_interval=end(z))
def threshold_proofs():
    c=iso_bounds(*bisect(lambda c:54*c**4-36*c**3-1,F(716,1000),F(718,1000)))
    chi=9*c**3-2;eta=2*iv.pi/chi;z=eta*(1+2*iv.pi/eta)**I(F(2,3))
    assert z.a>I(F(8356,1000)).b
    y=iso_bounds(*bisect(lambda y:3*y**4-5*y**3+2,F(144,100),F(145,100)))
    zz=2*iv.pi*y*y/(y**3-1)
    assert zz.a>I(F(6489,1000)).b
    return dict(c_root=end(c),eta_star=end(eta),sufficient_zeta=end(z),y40=end(y),zeta40=end(zz))
if __name__=='__main__':
    print(json.dumps(dict(anisotropic_exact=analytic_control(),intervals=threshold_proofs()),indent=2))
