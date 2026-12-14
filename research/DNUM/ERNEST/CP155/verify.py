import sympy as s
from fractions import Fraction as F
R,W,U,m,M,Q,H,T,j,zeta=s.symbols('R W U m M Q H T j zeta',positive=True)
mu=s.sqrt(U); x=W/mu; zi=x+mu/R
fo=1-2*M/R+Q**2/R**2; fi=1-2*m/R-H**2*R**2
D=2*(M-m)-Q**2/R-H**2*R**3-W
fp=(D/U-1/R)*W
u=(fp/x-x)/2
Rp=x*u
a0=-s.diff(fo,R)/2+W/(2*R**2)+(Q**2/(2*R**2)-3*H**2*R**2/2)*W/U
a=a0+zeta*D*W/(R*U)
Wp=-a*W+2*(1-T)*j
Up=2*(1-T)*j*U/W-2*zeta*U*Rp/R
mp=T*j*(1+U/(R*W))
xp=Wp/mu-W*Up/(2*mu**3)
zipv=xp+Up/(2*mu*R)-mu*Rp/R**2
Ko=(s.diff(fo,R)/2-xp/x)/x
Ki=(s.diff(fi,R)/2-zipv/x)/zi
assert s.simplify(Ko-Ki-(1+zeta)*mu/R**2)==0
assert s.simplify(Up/U-Wp/W-(a0+zeta*(W/R+x*x)/R))==0
assert s.simplify(Up/2+zeta*U*Rp/R+R*(mp-T*j)-j*U/W)==0
C=fo-fp
for projected in (False,True):
    rdot=Rp if projected else (fo-x*x)/2
    Us=2*(1-T)*j*U/W-2*zeta*U*rdot/R
    Cp=s.diff(C,R)*rdot+s.diff(C,M)*j+s.diff(C,W)*Wp+s.diff(C,U)*Us+s.diff(C,m)*mp
    mult=s.cancel(Cp/C)
    assert (mult == 0) if projected else (s.denom(mult)==2*R**3*U)
mu0,r0,lo,hi,ml,mh,wmax,q,hh=[F(f) for f in ['.25','.39','.37','.43','1','1.001','.05','.8','.1']]
f=lambda r,m:1-2*m/r+q*q/r**2
assert mu0*min((lo/r0)**2,(r0/hi)**2)>F(1,5)
assert f(lo,mh)>(wmax/F(1,5))**2 and f(hi,ml)<0
assert q*q/(2*hi**2)-3*hh*hh*hi**2/2>0
bounds=[]
for j in range(60):
 l=lo+F(j,1000);h=l+F(1,1000)
 # f_R < 0 on the box. Include full signed pressure multiplier and ignore positive W/U terms.
 assert mh*h<q*q
 fworst=max(abs(f(l,ml)+wmax/l),abs(f(h,mh)))
 a_lower=(q*q-mh*h)/h**3-2*fworst/l
 bounds.append(a_lower)
assert min(bounds)>1
assert -(wmax)+F(6,1000)<0
rr=F(2,5); cap=F(27,100); mm=F(5,1000)
beta=(2*(ml-mm)-q*q/r0-hh*hh*rr**3-cap*cap/r0)/(2*cap)
assert beta>0 and beta*beta>f(r0,ml)
print('Verified exact pressure/flux algebra; uniform damping bound exceeds',float(min(bounds)))
