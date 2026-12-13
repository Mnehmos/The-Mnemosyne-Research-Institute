"""Massive adiabatic Bloch recurrence and exact momentum moments."""
import sympy as S
from functools import cache

k=S.symbols('k', positive=True)
m0=S.symbols('M', positive=True)
m1,m2,m3,m4=S.symbols('M1 M2 M3 M4', real=True)
mz=[m0,m1,m2,m3,m4]
w=S.sqrt(k*k+m0*m0)
def d(f):return S.expand(sum(mz[i+1]*S.diff(f,m) for i,m in enumerate(mz[:-1])))
th=-k*m1/w**2
C1=-th/(2*w)
B2=d(C1)/(2*w)
A2=-C1**2/2
C3=-S.expand(d(B2)+th*A2)/(2*w)
B4=d(C3)/(2*w)
A4=S.expand(-B2**2/2-C1*C3-C1**4/8)
# Split as monomials k^(power)/w^q. Factor each denominator using powers before simplification.
def integral(f):
    out=0
    for term in S.Add.make_args(S.expand(f)):
        term=S.factor(term)
        co=term.as_powers_dict()
        kp=co.get(k,S.S(0)); wp=-2*co.get(k*k+m0*m0,S.S(0))
        rest=S.cancel(term/k**kp*(k*k+m0*m0)**(wp/2))
        assert not rest.has(k),(term,rest)
        assert wp>kp+1 and kp>-1,(kp,wp)
        u=(kp+1)/2;v=wp/2-u
        out+=rest*m0**(kp+1-wp)*S.gamma(u)*S.gamma(v)/(2*S.gamma(u+v))
    return S.factor(out)
rho=integral(S.expand(k*k*w*A4))
pressure=integral(S.expand(k**3*(k/w*A4+m0/w*B4)/3))
tr=S.factor(3*pressure-rho)
# conservation in conformal time for a^-4 times rho,p.
assert S.factor(d(rho)-(m1/m0)*(rho-3*pressure))==0
if __name__=='__main__':
    print('rho4 * pi² a⁴ =',rho)
    print('p4 * pi² a⁴ =',pressure)
    print('trace4 * pi² a⁴ =',tr)
# Convert exact integration to cosmic Hubble variables.
H,H1,H2,H3,aa=S.symbols('H Hdot Hddot Hdddot a', real=True)
sub={m1:m0*aa*H,m2:m0*aa**2*(2*H*H+H1),
     m3:m0*aa**3*(6*H**3+7*H*H1+H2),
     m4:m0*aa**4*(24*H**4+46*H*H*H1+7*H1*H1+11*H*H2+H3)}
Qr=S.expand(rho.subs(sub)/aa**4);Qp=S.expand(pressure.subs(sub)/aa**4)
D=lambda f:S.diff(f,H)*H1+S.diff(f,H1)*H2+S.diff(f,H2)*H3
R=6*(2*H*H+H1)
Rdot=D(R);Rddot=D(Rdot)
E00=2*R*(-3*(H1+H*H))+R*R/2+6*H*Rdot
Eii=2*R*(H1+3*H*H)-R*R/2-2*Rddot-4*H*Rdot
assert S.factor(Qr-E00/2880-11*H**4/960)==0
assert S.factor(Qp-Eii/2880+S.Rational(11,2880)*(3*H**4+4*H*H*H1))==0
assert S.factor(-Qr+3*Qp+S.Rational(11,360)*24*H**2*(H1+H*H)/16-(-Rddot-3*H*Rdot)/480)==0
assert S.factor(D(Qr)+3*H*(Qr+Qp))==0
if __name__=='__main__':
    print('cosmic, rho4*pi² =',Qr)
    print('cosmic, p4*pi² =',Qp)
# Independent crosswalk to del Rio et al. equations (50), (62), converted to physical pressure.
aa2=H1+H**2
aa3=H2+3*H*H1+H**3
aa4=H3+4*H*H2+3*H1**2+6*H**2*H1+H**4
literature_rho=(-S.Rational(21,2)*H**4+18*H*aa3-9*aa2**2+18*H**2*aa2)/1440
literature_p=(-S.Rational(7,2)*H**4-12*H*aa3-9*aa2**2+14*H**2*aa2-6*aa4)/1440
assert S.factor(Qr-literature_rho)==0
assert S.factor(Qp-literature_p)==0
