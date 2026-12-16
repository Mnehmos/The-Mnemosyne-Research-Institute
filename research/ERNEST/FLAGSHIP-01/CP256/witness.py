"""Exact Bernstein certificates for the two strictly positive-density incoming histories."""
from fractions import Fraction as F
from math import comb
import sympy as s
import json
from exact import *
from prior.certify import bern_check
W=[F(v) for v in ['.6','.8','1','1.5','2.3','3.5','5','8']]
CASES=[
 ['three','3',['3.294','-13.110','17.681','-18.736','36.605','-87.736','123.668','-47.065'],'0.001', '0.96'],
 ['eleven','11',['2.32','-16.18','26.75','-17.61','5.94','7.93','-17.89','23.35'],'0.000001','0.27']]
x=s.Symbol('x')
def pol(expr):return s.Poly(expr,x,domain=s.QQ)
def scale(k,p):return s.Rational(k)*p
def pc(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def pcp(a,n):
 out=(pol(1),pol(0))
 for _ in range(n):out=pc(a,out)
 return out
def pa(a,b):return a[0]+b[0],a[1]+b[1]
def s_p(a,c):return scale(c,a[0]),scale(c,a[1])
def pp(c,a):return pc((pol(c[0]),pol(c[1])),a)
def preal(a,b):return a[0]*b[0]+a[1]*b[1]
def pimag(a,b):return a[0]*b[1]-a[1]*b[0]
def bern_finite(poly,a,b):
 # Exact affine power basis -> Bernstein basis on [0,1].
 n=poly.degree(); AP=poly.compose(pol(s.Rational(a)+s.Rational(b-a)*x))
 t=[F(AP.nth(i)) for i in range(n+1)]
 row=[sum(t[i]*F(comb(k,i),comb(n,i)) for i in range(k+1)) for k in range(n+1)]
 stack=[(row,0)];ds=[];minimum=None
 while stack:
  rs,d=stack.pop()
  assert d<=35 and rs[0]>0 and rs[-1]>0,(d,float(rs[0]),float(rs[-1]))
  u=min(rs)
  if u>0:ds.append(d);minimum=u if minimum is None else min(u,minimum);continue
  l=[rs[0]];r=[rs[-1]]
  while len(rs)>1:
   rs=[(a+b)/2 for a,b in zip(rs,rs[1:])]
   l.append(rs[0]);r.append(rs[-1])
  stack.append((l,d+1));stack.append((r[::-1],d+1))
 return {'degree':n,'n_leaves':len(ds),'max_depth':max(ds),'positive_margin_approx':float(minimum)}
def proof(r):
 name,el,cf,cut,tbad=r;L=F(el);c=list(map(F,cf));delta=F(cut);y=F(2,5)
 # Initial launch test by the prior closed-form half-line polynomial.
 Fs=[pol((x+s.Rational(d*d))**2) for d in W];P0=s.prod(Fs)
 H=sum((scale(v*d,P0.exquo(f)) for v,d,f in zip(c,W,Fs)),pol(0))
 J=sum((scale(v,P0.exquo(f)) for v,f in zip(c,Fs)),pol(0))
 Q=H*J+pol(x)*(H*J.diff()-J*H.diff())
 initial={n:{k:v for k,v in bern_check(f).items() if k!='min_bern'} for n,f in [('H',H),('J',J),('Q',Q)]}
 # For u=t-r, all U±,V± have common positive D=product (d²+u²)^3.
 bs=[pol(x*x+s.Rational(d*d)) for d in W];D=s.prod(b**3 for b in bs)
 um=up=vm=vp=(pol(0),pol(0))
 for b,d,cc in zip(bs,W,c):
  z=(pol(d),pol(-x));A=(d,L)
  def piece(n,m):
   v=D.exquo(b**m)
   return pp(scl(cc,cp(A,-n)),tuple(k*v for k in pcp(z,m)))
  um=pa(um,piece(1,2));vm=pa(vm,piece(1,3))
  up=pa(up,piece(2,1));vp=pa(vp,piece(3,1))
 qminus=preal(um,vm);qplus=preal(up,vp)
 r0=pol((s.Rational(L)-x)/2)
 RHO=16*r0*(qminus+qplus)+8*pimag(up,um)-scale(delta,r0*D**2)
 ends=( -L,L*(2*F('0.401')-1))
 rr=bern_finite(RHO,*ends)
 # Verifies algebra at one exact point, comparing rational tensor from a,b.
 yy=F(3,10);u=L*(2*yy-1);rs=(L-u)/2
 mat=exact_rho(L,yy,W); t=sum(c[i]*c[j]*mat[i][j] for i in range(len(c)) for j in range(len(c)))
 assert (F(RHO.eval(u))/(rs*F(D.eval(u))**2))+delta==t
 I=exact_integral(L,y,W); val=(0,0)
 for i in range(len(c)):
  for j in range(len(c)):val=plus(val,times(R(c[i]*c[j]),I[i][j]))
 assert val[1]<0
 E=sum(c[i]*c[j]*6/(W[i]+W[j])**4 for i in range(len(c)) for j in range(len(c)))
 # Explicit off-ray countercheck: initial nonnegative density does not persist globally.
 ob=F(tbad);r_bad=F(1,50); rb=exact_rho(r_bad+ob,ob/(r_bad+ob),W)
 badd=sum(c[i]*c[j]*rb[i][j] for i in range(len(c)) for j in range(len(c)))
 assert badd<0
 # Show local violation on the tested ray while ordinary density stays positive.
 # Try prespecified interior i/1000, all exact rational; output strongest sampled location.
 best=min((F(qminus.eval(L*(2*t-1)))*64/F(D.eval(L*(2*t-1)))**2,t) for t in [F(i,1000) for i in range(250,400)])
 assert best[0]<0
 return dict(name=name,ell=el,coeffs=cf,initial=initial,rho_lower_on_center_ray=F(cut).__str__(),rho_through_y='401/1000',rho_certificate=rr,prefix_y='2/5',prefix_int_units_1e_34=val,prefix_approx=[v/P for v in val],prefix_over_E_over_16pi2=float(F(sum(val),2*P)/E),off_ray={'r':str(r_bad),'t':str(ob),'rho':float(badd)},sample_negative_q_in={'y':str(best[1]),'q':float(best[0])})
if __name__=='__main__':
 out=[proof(r) for r in CASES];print(json.dumps(out,indent=2));json.dump(out,open('witnesses.json','w'),indent=2,sort_keys=True)
