import sympy as s
from fractions import Fraction as F
R,g,Q,H,mu,j,Om=s.symbols('R g Q H mu j Om',positive=True)
S=mu/R; b=S+g; fi=1-H*H*R*R
u=(fi/b-b)/2; bi=u+b; bo=u+g
fo=g*(fi/b-S); M=R/2*(1+Q*Q/R**2-fo)
assert s.factor(bi*bi-u*u-fi)==0
assert s.factor(bo*bo-u*u-fo)==0
assert s.factor(M-(Q*Q/(2*R)+H*H*R**3/2+mu*bi-mu*mu/(2*R)))==0
Mr=s.diff(M,R); Mg=s.diff(M,g)
assert s.factor(Mg+mu*u/b)==0
Rp=u*g;gp=b/mu*(Mr*g+2*j/g)
assert s.factor(Mr*Rp+Mg*gp+2*u*j/g)==0
I=j/(4*s.pi*R**2*g**2)
proper_acc=(s.diff(u,R)*Rp+s.diff(u,g)*gp)/g
force=H*H*R+bi/mu*(Q*Q/(2*R**2)-3*H*H*R**2/2-mu*mu/(2*R**2)-8*s.pi*R**2*I)
assert s.factor(proper_acc-force)==0
# Shell tangent and outward normal reconstructions, gauge h=1, metric -Omega^2 dU dV.
rU=-Om**2/2;rV=g*(bo+u)/2;Ud=g/Om**2;Vd=1/g
assert s.factor(rU*Ud+rV*Vd-u)==0
assert s.factor(-rU*Ud+rV*Vd-bo)==0
assert s.factor(-4*rU*rV/Om**2-fo)==0
assert s.factor(Om**2*Ud*Vd-1)==0
lo,hi,w,mu0,q,hh=map(F,('.39','.43','.13','.25','.8','.1'))
bmin=mu0/hi;bmax=mu0/lo+w
flo=1-hh**2*hi**2
assert (flo/bmax-bmax)/2>F(1,4)
assert (1/bmin-bmin)/2<F(58,100)
assert flo/bmax-mu0/lo>0
assert mu0/hi**2-2*hh**2*hi/bmin>0
assert (q*q/hi**2-1)/(2*hi)>F(28,10)
assert 4*bmax/mu0<13
bi0=(2-q*q/lo-hh**2*lo**3+mu0**2/lo)/(2*mu0)
for q0 in [F(11,100),F(12,100)]:
    z=bi0-mu0/lo-q0
    assert z>0 and ((z*z>bi0**2-(1-hh**2*lo**2))==(q0==F(11,100)))
# Sufficient all-time displacement bounds at p=3,eta=1e-5 and p=2.5,eta=1e-7.
for p,eta,sq in [(F(3),F(1,10**5),F(1,100)),(F(5,2),F(1,10**7),F(8,10000))]:
    a=F(28,10);c=F(13)
    assert sq**2>=c*eta*(p-1)/(2*a-p)
    assert F(58,100)*(F(12,100)/a+sq/(p/2-1))<hi-lo
print('Verified exact shell, stress and clock relations and rational weak-tail box certificates.')
