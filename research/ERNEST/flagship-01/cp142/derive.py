"""Directional finite Weyl response, varied before imposing the conformal product."""
import sympy as S
u=S.symbols('u',real=True)
sigma,S1,S2,S3,S4=S.symbols('sigma S1 S2 S3 S4',real=True)
Q0=S.symbols('K0',nonnegative=True)
alpha,c=S.symbols('alpha c',real=True) # trace = (c C^2 - alpha E4)/(16 pi^2)
nl,ul,vl,nd,ud,vd,udd,vdd=S.symbols('n l v n1 l1 v1 l2 v2',real=True)
xx1,xx2,pp,qq=S.symbols('X Y P Q',real=True)
R=2*(xx1+2*xx2+2*pp+qq)
Riem=4*(xx1**2+2*xx2**2+2*pp**2+qq**2)
Ric=(xx1+2*xx2)**2+(xx1+2*pp)**2+2*(xx2+pp+qq)**2
Euler=S.factor(Riem-4*Ric+R**2)
Weyl=S.factor(Riem-2*Ric+R**2/3)
assert S.simplify(Euler-8*(xx1*qq+2*xx2*pp))==0
assert S.simplify(Weyl-S.Rational(4,3)*(xx1-xx2-pp+qq)**2)==0
# Seed metric exp(n), exp(l), b exp(v); all varied independently.
# Under g(u)=exp(2u sigma)*seed, first remove its common exp(-2u sigma)
# from the four sectional curvature variables.
d=u*S1;e=u*S2
bg={xx1:e,xx2:e,pp:d**2,qq:d**2+Q0}
dx=udd+d*(ud-nd)-2*e*nl
dy=vdd+d*(vd-nd)-2*e*nl
dp=d*(ud+vd)-2*d*d*nl
dq=2*d*vd-2*d*d*nl-2*Q0*vl
volume=nl+ul+2*vl
F=c*Weyl-alpha*Euler
lin=S.expand(F.subs(bg)*volume+sum(F.diff(x).subs(bg)*y for x,y in zip((xx1,xx2,pp,qq),(dx,dy,dp,dq))))
Wlin=S.integrate(sigma*lin,(u,0,1))
def D(f):
    return S.expand(sum(a*S.diff(f,b) for a,b in zip([S1,S2,S3,S4],[sigma,S1,S2,S3])))
def EL(f,y,dy=0,ddy=0):
    out=f.diff(y)-(D(f.diff(dy)) if dy else 0)+(D(D(f.diff(ddy))) if ddy else 0)
    return S.factor(out)
# Results scaled by 16 pi² a^4. Reference stress transforms separately as a^-4.
rho=-EL(Wlin,nl,nd)
pz=EL(Wlin,ul,ud,udd)
pt=EL(Wlin,vl,vd,vdd)/2
null=S.factor(rho+pz)
T0=4*c*Q0**2/3
Tc=S.factor(F.subs({xx1:S2,xx2:S2,pp:S1*S1,qq:S1*S1+Q0}))
assert S.simplify(-rho+pz+2*pt-(Tc-T0))==0
# Reminder: response tensor alone has an inhomogeneous Ward identity because the scaled seed has trace.
assert S.simplify(D(rho)+S1*(Tc-T0)+S1*T0)==0
upper_rho=alpha*(6*S1**4+4*Q0*S1**2)-S.Rational(4,3)*c*Q0**2*sigma
assert S.simplify(rho-upper_rho)==0
assert S.simplify(rho.subs(Q0,0)-6*alpha*S1**4)==0
assert S.simplify(pz.subs(Q0,0)-pt.subs(Q0,0))==0
assert S.simplify(pz.subs(Q0,0)-alpha*(2*S1**4-8*S1*S1*S2))==0
assert S.simplify(null.subs({S1:0,S2:0}))==0 # constant scale shift preserves longitudinal null zero
if __name__=='__main__':
    print('a^4 16*pi^2 times anomaly response in orthonormal components')
    for f in [rho,pz,pt,null,Tc]:print(S.expand(f))
    print('Trace, Ward, constant-Weyl-scale and FLRW controls passed.')
# Cosmic response 16*pi² in terms of physical H, Hdot and K=K0/a².
aa,K,H,J=S.symbols('a K H J',real=True,positive=True)
sub={Q0:K*aa**2,S1:aa*H,S2:aa**2*(J+H**2)}
form=[S.factor(f.subs(sub)/aa**4) for f in (rho,pz,pt,null,Tc)]
assert S.simplify(form[3]-8*((c/3)*K*H**2+(c/3-alpha)*K*J-alpha*H**2*J))==0
Hj=S.symbols('Hj',real=True)
AN=[]
# After affine compact-support integration: int a^-1 K Hdot=3 int a^-1 K H²;
# int a^-1 H² Hdot=(1/3) int a^-1 H⁴.
assert S.simplify(c/3+3*(c/3-alpha)-(4*c/3-3*alpha))==0
assert S.simplify((4*c/3-3*alpha).subs({c:S.Rational(1,20),alpha:S.Rational(11,360)})+S.Rational(1,40))==0
assert S.simplify((c/3-alpha).subs({c:S.Rational(1,20),alpha:S.Rational(11,360)})+S.Rational(1,72))==0
# Longitudinal Einstein-null bookkeeping for N fermion fields.
gN=S.symbols('G_N',real=True)
aD=S.Rational(11,360);cD=S.Rational(1,20)
stress=form[3].subs({c:cD,alpha:aD})/(16*S.pi**2)
eq=S.expand((2*J+8*S.pi*gN*stress)/2)
want=(1-gN*K/(36*S.pi)-11*gN*H**2/(180*S.pi))*J+gN*K*H**2/(30*S.pi)
assert S.simplify(eq-want)==0
# Verify the averaged rewrite by expressing the difference as a total derivative.
calD=lambda f:S.diff(f,aa)*aa*H+S.diff(f,K)*(-2*H*K)+S.diff(f,H)*J
aff=stress/aa
aff_red=-(K*H**2/40+S.Rational(11,1080)*H**4)/(2*S.pi**2*aa)
primitive=((cD/3-aD)*K*H-aD*H**3/3)/(2*S.pi**2*aa)
assert S.simplify(aff-aff_red-calD(primitive))==0
