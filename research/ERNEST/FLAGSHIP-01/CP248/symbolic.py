"""Exact Pauli-kernel proof with independent symbolic local jets."""
import sympy as S
import json
from pathlib import Path
x,v=S.symbols('x v')
I=S.I
A,A1,A2,B,C,C1,C2,C3,D,D1,E,L,L1,L2,L3,L4,H,H1,H2,J4=S.symbols('A A1 A2 B C C1 C2 C3 D D1 E L L1 L2 L3 L4 H H1 H2 J4',real=True)
def trunc(y,k):
 return S.Add(*[a*x**i*v**j for (i,j),a in S.Poly(y,x,v).terms() if i+j<=k])
p0=I*((A+A1*x+A2*x*x)*v**3+B*v**5)
py=I*((C+C1*x+C2*x*x+C3*x**3)*v+(D+D1*x)*v**3+E*v**5)
Lam0=L+L1*x+L2*x*x+L3*x**3+L4*x**4
Lam2=H+H1*x+H2*x*x
Lam4=J4
lams={0:Lam0,2:Lam2,4:Lam4}
def op(l,V):
 z=l.subs(x,x+v);w=l.subs(x,x-v)
 V0,Vx,Vy,Vz=V
 return [-S.diff(Vx,x)-I*(z-w)*Vy,-S.diff(V0,x)+(z+w)*Vz,I*S.diff(Vz,v)-I*(z-w)*V0,-I*S.diff(Vy,v)-(z+w)*Vx]
def mul(l,V):
 z=l.subs(x,x+v);w=l.subs(x,x-v)
 V0,Vx,Vy,Vz=V
 return [-I*(z-w)*Vy,(z+w)*Vz,-I*(z-w)*V0,-(z+w)*Vx]
P=[[p0,S.S(0),py,S.S(0)]]
for n in range(5):
 # lambda(t,x)=Lam0 + Lam2*t²/2! + Lam4*t⁴/4!.
 # These are time-derivative jets, not Taylor coefficients.
 y=op(lams[0],P[n])
 for k in [2,4]:
  if k<=n:
   z=mul(lams[k],P[n-k]);y=[u+S.binomial(n,k)*w for u,w in zip(y,z)]
 P.append([trunc(z,5-(n+1)) for z in y])
proof=[S.expand(2*p[2].subs({x:0,v:0})) for p in P]
# The physical difference is odd by time reversal; even terms vanish for these formal germs.
assert all(y==0 for y in proof[:5]),proof
assert S.simplify(proof[5]-(96*L1*A-24*L*A1))==0,proof
# Nonzero-gradient cancellation fixture: A'=4 lambda'/lambda times A.
assert proof[5].subs(A1,4*L1*A/L).simplify()==0
j=dict(Q_time_derivatives=[str(q) for q in proof],cancel_condition="A1=4*L1*A/L",q5_without_angular=0)
Path('symbolic.json').write_text(json.dumps(j,indent=2)+'\n')
print(j)
