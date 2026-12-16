"""Full metric curvature check and exact compact polynomial diagnostic; Python 3, sympy, mpmath."""
import itertools, json
from pathlib import Path
import sympy as S
import mpmath as mp
x,t=S.symbols('x t', real=True)
X=S.symbols('X',real=True)
idx=range(4)
f=S.Function('f')(x); r=S.Function('r')(x)
g=S.diag(-f,1/f,r**2,r**2*S.sin(t)**2); gi=g.inv()
def d(a,i):return S.diff(a,{1:x,2:t}[i]) if i in (1,2) else S.S.Zero
G={(i,j,k):z for i,j,k in itertools.product(idx,repeat=3) if (z:=S.simplify(sum(gi[i,l]*(d(g[l,j],k)+d(g[l,k],j)-d(g[j,k],l))/2 for l in idx)))!=0}
def C(i,j,k):return G.get((i,j,k),S.S.Zero)
def curv(i,j,k,l):
 return S.simplify(d(C(i,l,j),k)-d(C(i,k,j),l)+sum(C(i,k,m)*C(m,l,j)-C(i,l,m)*C(m,k,j) for m in idx))
Riem={(i,j,k,l):a for i,j,k,l in itertools.product(idx,repeat=4) if (a:=curv(i,j,k,l))!=0}
Ric=S.diag(*(S.simplify(sum(Riem.get((i,j,i,j),0) for i in idx)) for j in idx))
scalar=S.simplify(S.trace(gi*Ric))
assert S.simplify(scalar+S.diff(f,x,2)+4*(f*S.diff(r,x,2)+S.diff(f,x)*S.diff(r,x))/r-2*(1-f*S.diff(r,x)**2)/r**2)==0
def grad(j,a,b):return S.simplify(d(Ric[a,b],j)-sum(C(k,j,a)*Ric[k,b]+C(k,j,b)*Ric[a,k] for k in idx))
N={(j,a,b):v for j,a,b in itertools.product(idx,repeat=3) if (v:=grad(j,a,b))!=0}
def DG(j,a,b):return N.get((j,a,b),S.S.Zero)
def box_r(a,b):
 return S.simplify(sum(gi[j,j]*(d(DG(j,a,b),j)-sum(C(k,j,j)*DG(k,a,b)+C(k,j,a)*DG(j,k,b)+C(k,j,b)*DG(j,a,k) for k in idx)) for j in idx))
def box_s():return S.simplify(sum(gi[j,j]*(d(d(scalar,j),j)-sum(C(k,j,j)*d(scalar,k) for k in idx)) for j in idx))
def Hess(a):return d(d(scalar,a),a)-sum(C(k,a,a)*d(scalar,k) for k in idx)
def algebra(a):return S.simplify(sum(g[a,a]*Riem.get((a,j,a,j),0)*Ric[j,j]*gi[j,j]**2 for j in idx))
bS=box_s(); invariant=S.trace((gi*Ric)**2)
H1=[S.simplify(2*scalar*Ric[a,a]-2*Hess(a)+g[a,a]*(2*bS-scalar**2/2)) for a in idx]
H2=[S.simplify(2*algebra(a)+box_r(a,a)-Hess(a)+g[a,a]*(bS-invariant)/2) for a in idx]
# Strong convention check: independently verify contracted covariant divergence of each tensor.
for H in (H1,H2):
 for a in (0,1,2,3):
  assert S.simplify(sum(gi[j,j]*((d(H[a],j) if a==j else 0)-C(a,j,j)*H[a]-C(j,j,a)*H[j]) for j in idx)) == 0
# Exact weighted shape on [-1,1]; smooth interior cutoffs converge to these integrals.
phi=15*(1-X**2)**2/8
h=S.integrate(S.integrate(phi,X),X)
assert S.simplify(h.subs(X,1)-S.Rational(11,16))==0 and S.diff(h,X).subs(X,1)==1
gate=(1-X**2)**2
integr=lambda p:S.integrate(p,(X,-1,1))
A=integr(gate**2*phi)/integr(gate**2)
B=integr(gate**2*S.diff(phi,X,2))/integr(gate**2)
assert S.simplify(integr(S.diff(gate**2,X,2)*phi)/integr(gate**2)-B)==0
assert integr(S.diff(phi,X,2))==0 and B!=0
e=S.Rational(6,5); E=S.symbols('E',positive=True)
q1=H1[0]*(E/f)**2+H1[1]*(E**2-f)
q2=H2[0]*(E/f)**2+H2[1]*(E**2-f)
derivs=[S.diff(y,x,n) for y in (f,r) for n in range(5)]
vv=S.symbols('f0:5')+S.symbols('r0:5')
fn=S.lambdify([E,*vv],[S.simplify(z.subs(t,S.pi/2)).xreplace(dict(zip(derivs,vv))) for z in (q1,q2)],modules='mpmath',cse=True)
# Smooth interior of the CP281 geometry with the same dyonic RN-AdS example.
mp.mp.dps=60
rm=mp.mpf(1)
# f=1-2M/R+Q^2/R^2+R^2/L^2; r_-=1 simple root.
Q2=mp.mpf(2); L2=mp.mpf(25); M=(1+Q2+1/L2)/2
s=Q2-1-3/L2
energy=mp.mpf(6)/5; eta=mp.mpf(7)/5
hh=S.lambdify(X,h,'mpmath')
legx,legw=mp.gauss_quadrature(24,'legendre')
def eval_row(ell):
 a=rm-ell/eta
 def R(p):return a+ell*hh(p/ell)
 def F(p):
  z=R(p);return 1-2*M/z+Q2/z**2+z**2/L2
 out=[mp.mpf(0)]*4
 for z,w in zip(legx,legw):
  p=z*ell
  f0=F(p); assert f0>0
  values=[mp.diff(gfun,p,n) for gfun in (F,R) for n in range(5)]
  c1,c2=fn(energy,*values)
  tau=w*(1-z*z)**4/mp.sqrt(energy**2-f0)
  for k,y in enumerate((1,c1,c2,c1-2*c2)):out[k]+=tau*y
 return [ell**3*out[1]/out[0],ell**3*out[2]/out[0],ell**2*out[3]/out[0]]
target=-energy**2*s*mp.mpf(str(B.p))/int(B.q)
levels=[mp.mpf(10)**-j for j in range(2,8)]
rows=[eval_row(l) for l in levels]
assert abs(rows[-1][0]-2*target)<mp.mpf('0.0002')
assert abs(rows[-1][1]-target)<mp.mpf('0.0002')
assert abs(rows[-1][2]-rows[-2][2])<mp.mpf('0.01')
ans=dict(shape_A=str(A),shape_B=str(B),shape_ratio=str(B/A),parameters=dict(r_minus=1,Q_squared=2,ads_L_squared=25,e='6/5',eta='7/5',s=str(s)),predicted_scaled_H1=mp.nstr(2*target,14),predicted_scaled_H2=mp.nstr(target,14),levels=[dict(ell=mp.nstr(l,3),scaled_H1=mp.nstr(v[0],14),scaled_H2=mp.nstr(v[1],14),balanced_scaled=mp.nstr(v[2],14)) for l,v in zip(levels,rows)],exact_symbolic_conservation=True)
Path('cp283_results.json').write_text(json.dumps(ans,indent=2)+'\n'); print(json.dumps(ans,indent=2))
