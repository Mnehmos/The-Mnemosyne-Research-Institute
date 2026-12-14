"""CP146 exact-null symbol, ultra-cold mass, and regular-coordinate scaling checks."""
import json
import numpy as np
import sympy as s
from scipy.optimize import brentq

def exact():
 b,r,e,U,mu=s.symbols('b r e U mu',real=True, nonzero=True)
 c=-(r-b)**3*(r+3*b)/(6*b*b*r*r)
 F=1-2*(2*b/3+e*e*mu)/r+b*b/(2*r*r)-r*r/(6*b*b)
 assert s.simplify(F-c+2*e*e*mu/r)==0
 FF=F.subs(r,b+e*U)/e**2
 lead=s.limit(FF,e,0)
 assert lead==-2*mu/b
 assert s.simplify(s.limit(-s.diff(F,r,2).subs(r,b+e*U)/e,e,0)-4*U/b**3)==0
 assert s.simplify(r**4/(2*b**2)-r**2+b**2/2-(r*r-b*b)**2/(2*b*b))==0
 q,P,phi,R,g,K,H=s.symbols('q P phi R g K H',real=True)
 j=g/(36*s.pi); d=g/(15*s.pi)
 # q ~ P; H is the analytic factor after S=q^3 H(q).
 X=K*P*phi/(144*s.pi**2) - q**3*H*(phi+R/(2*P))/(2*s.pi**2/b**(-4))
 X=s.cancel(X.subs(q,P*b*b/4))
 assert s.simplify(s.limit(X/P,P,0)-K*phi/(144*s.pi**2))==0
 # Fourier gauge map on a nonzero null p=(1,1), Minkowski (-,+).
 p=s.Matrix([1,1]); xi=s.Matrix(s.symbols('xi0 xi1'))
 h=p*xi.T+xi*p.T
 gauge=s.Matrix([h[0,0],h[0,1],h[1,1]]).jacobian(xi)
 p_up=s.diag(-1,1)*p
 Rlin=-s.Matrix([[p_up[0]**2,2*p_up[0]*p_up[1],p_up[1]**2]])
 assert gauge.rank()==2 and Rlin.rank()==1 and Rlin*gauge==s.zeros(1,2)
 return dict(scaled_leading_F=str(lead),curvature_increment=str(4*U/b**3),
             null_gauge_rank=gauge.rank(),null_curvature_rank=Rlin.rank(),
             normalized_optical_at_exact_null=str(1-j),
             affine_curvature_coefficient=str(2*K*(2+d)/(1-j)))

def F(r,dm):
 return -(r-1)**3*(r+3)/(6*r*r)-2*dm/r

def numerics():
 rows=[]
 for mu in (-.2,0,.2):
  for e in (.05,.02,.005,.001):
   dm=mu*e*e
   u=.35
   r=1+e*u
   f=F(r,dm)
   root=brentq(lambda rr:F(rr,dm),.6,1.4,xtol=1e-15,maxiter=300) if dm else 1.0
   rows.append(dict(mu=mu,epsilon=e,gUU=f/e**2,
        classical_scaled_norm=-2*mu,theta_in=-2*e/r,
        theta_out=f/(e*r),root_disp=root-1,
        root_leading_ratio=(root-1)/np.cbrt(-3*dm) if dm else None))
 assert max(abs(d['gUU']-d['classical_scaled_norm']) for d in rows if d['epsilon']==.001)<2e-4
 assert all(d['theta_in']<0 for d in rows)
 assert max(abs(d['root_leading_ratio']-1) for d in rows if d['epsilon']==.001 and d['mu'])<.01
 return rows

if __name__=='__main__':
 print(json.dumps(dict(exact=exact(),families=numerics()),indent=2))
