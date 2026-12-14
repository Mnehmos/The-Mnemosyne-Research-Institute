import sympy as s
from fractions import Fraction as F
R,W,U,m,M,Q,H,T,j=s.symbols('R W U m M Q H T j',positive=True)
mu=s.sqrt(U); x=W/mu; zi=x+mu/R
fo=1-2*M/R+Q**2/R**2; fi=1-2*m/R-H**2*R**2
D=2*(M-m)-Q**2/R-H**2*R**3-W
fp=(D/U-1/R)*W
u=(fp/x-x)/2
assert s.simplify(fi-zi*(zi+2*u)-(fo-fp))==0
a=-s.diff(fo,R)/2+W/(2*R**2)+(Q**2/(2*R**2)-3*H**2*R**2/2)*W/U
Wp=-a*W+2*(1-T)*j
Up=2*(1-T)*j*U/W
mp=T*j*(1+U/(R*W))
Rp=x*u
xpv=Wp/mu-W*Up/(2*mu**3)
zipv=xpv+Up/(2*mu*R)-mu*Rp/R**2
Ko=(s.diff(fo,R)/2-xpv/x)/x
Ki=(s.diff(fi,R)/2-zipv/x)/zi
assert s.simplify(Ko-Ki-mu/R**2)==0
assert s.simplify(Up/W-U*Wp/W**2-a*U/W)==0
C=fo-fp
for rdot,mult in [(Rp,0),((fo-x*x)/2,(3*H**2*R**5*W+2*M*R*U-Q**2*R*W-2*Q**2*U-R*U*W)/(2*R**3*U))]:
    Cp=s.diff(C,R)*rdot+s.diff(C,M)*j+s.diff(C,W)*Wp+s.diff(C,U)*Up+s.diff(C,m)*mp
    assert s.simplify(Cp-mult*C)==0
lo,hi,r0,wmax,mu0,q,h,mmax=map(F,('.37','.43','.39','.05','.25','.8','.1','1.001'))
assert 1-2*mmax/lo+q*q/lo**2>(wmax/mu0)**2
assert 1-2/hi+q*q/hi**2<0
assert (mmax*hi-q*q)/hi**3<-2
assert q*q/(2*hi**2)-3*h*h*hi**2/2>0
mid=F(2,5);cap=F(27,100);im=F(5,1000)
beta=(2*(1-im)-q*q/r0-h*h*mid**3-cap**2/r0)/(2*cap)
assert beta>0 and beta*beta>1-2/r0+q*q/r0**2
print('Exact signed junction, constraint propagation, exposure, box and weak-tail signs verified.')
