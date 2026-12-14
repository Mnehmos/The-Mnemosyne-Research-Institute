import sympy as s
R,g,Q,H,mu,j=s.symbols('R g Q H mu j',positive=True)
b=mu/R+g;fi=1-H**2*R**2;u=(fi/b-b)/2;W=g*g
M=R/2*(1+Q**2/R**2-g*(fi/b-mu/R))
B=b*s.diff(M,R)/mu;c=4*b/mu
gV=g*B+c*j/(2*g); RV=u*g
la=u*g+W/2;nu=-s.Rational(1,2)
A=-nu*la/R-(1-Q**2/R**2)/(4*R)
lVs=s.diff(la,R)*RV+s.diff(la,g)*gV
ellV=(lVs-W*A+j/R)/(2*la)
assert s.factor(A+ellV-j/(R*W))==0
assert s.factor(lVs-W*A-2*ellV*la+j/R)==0
# Independent check of the cross-equations and both constraints on RN.
r,M0=s.symbols('r M0',positive=True)
f=1-2*M0/r+Q**2/r**2
rU,rV,omega=-f/2,f/2,f
assert s.factor(s.diff(rU,r)*rV+rU*rV/r+omega*(1-Q**2/r**2)/(4*r))==0
assert s.factor(-s.diff(f,r,2)*f/8-rU*rV/r**2-omega*(1-2*Q**2/r**2)/(4*r**2))==0
# Propagate null constraints algebraically, without dividing by either expansion.
ro,ph,nu_o,la_o,a_u,a_v,nu_u,la_v,L,J=s.symbols('ro ph nu_o la_o a_u a_v nu_u la_v L J')
o=s.exp(2*ph)
rhs=-nu_o*la_o/ro-o*(1-Q**2/ro**2)/(4*ro)
rhsph=nu_o*la_o/ro**2+o*(1-2*Q**2/ro**2)/(4*ro**2)
u_rhs=sum(s.diff(rhs,k)*v for k,v in [(ro,nu_o),(ph,a_u),(nu_o,nu_u),(la_o,rhs)])
v_rhs=sum(s.diff(rhs,k)*v for k,v in [(ro,la_o),(ph,a_v),(nu_o,rhs),(la_o,la_v)])
assert s.simplify(u_rhs-2*rhsph*nu_o-2*a_u*rhs-L*la_o/ro**2+(la_o/ro)*(nu_u-2*a_u*nu_o+L/ro))==0
assert s.simplify(v_rhs-2*rhsph*la_o-2*a_v*rhs-J*nu_o/ro**2+(nu_o/ro)*(la_v-2*a_v*la_o+J/ro))==0
# At finite lag d, scaled leading radius rise is positive throughout (d*,2d*).
k,d=s.symbols('k d',positive=True)
nu0=(-1+k*d)/2
dr=(d/2-k*d*d/4)
assert s.simplify(nu0.subs(d,1/k))==0 and s.simplify(dr.subs(d,2/k))==0
print('Both diagonal constraints, both propagation equations, RN controls and collar sign roots verified.')
# Exponential fixed-lag solution and fixed-V radius quadrature.
w=s.symbols('w',positive=True)
ph_d=-w*d/4
n_d=-s.Rational(1,2)+k/w*(1-s.exp(-w*d/2))
width=(s.Rational(1,2)-k/w)*(s.exp(w*d)-1)/w + 2*k/w**2*(s.exp(w*d/2)-1)
assert s.simplify(s.diff(n_d,d)-k/2*s.exp(2*ph_d))==0
assert s.simplify(s.diff(width,d)+s.exp(w*d)*n_d)==0
assert s.simplify(n_d.subs(w,2*k)+s.exp(-k*d)/2)==0
assert s.simplify(width.subs(w,2*k)-(s.exp(k*d)-1)/(2*k))==0
dr=s.log(2*k/(2*k-w))*2/w
assert s.simplify(n_d.subs(d,dr))==0
assert s.simplify(s.limit(width,w,0)-(d/2-k*d*d/4))==0
print('Exponential ingoing sign, radius quadrature, critical and power-tail controls verified.')
