"""Exact rational point tests for the CP270 stress/phase signs."""
from fractions import Fraction as R
import random
# Complex rationals to retain an independent implementation.
Q=lambda x=0,y=0:(R(x),R(y))
add=lambda a,b:(a[0]+b[0],a[1]+b[1])
neg=lambda a:(-a[0],-a[1])
sub=lambda a,b:add(a,neg(b))
mul=lambda a,b:(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
sc=lambda f,a:(f*a[0],f*a[1])
conj=lambda a:(a[0],-a[1])
ip=lambda a,b:mul(conj(a),b)
norm=lambda a:ip(a,a)[0]
# Unnormalized characteristic sum and difference A=u-v, C=u+v.
# Then the physical first-chirality populations are |A|²/2, |C|²/2,
# and the paired source Q=2 Im(A* C).
def direct(A,C,Ax,Cx,ga):
 u,v,ux,vx=(sc(R(1,2),b) for b in (add(C,A),sub(C,A),add(Cx,Ax),sub(Cx,Ax)))
 B=-2*add(ip(u,vx),ip(v,ux))[1]
 ang=4*ip(u,v)[1]
 # source() formulas multiplied by exp(2 S) R^2
 return (-2*B+2*ga*ang,-2*B,ga*ang), (norm(u)+norm(v),2*ip(u,v)[0])
def check():
 rng=random.Random(270)
 n=0
 for j in range(80):
  A,C,Ax,Cx=(Q(rng.randint(-8,8),rng.randint(-8,8)) for _ in range(4))
  p=norm(C)/2;q=norm(A)/2
  if p==q:continue
  r=R(rng.randint(-8,8),rng.randint(1,12))
  k=(1-r*r)/(1+r*r),2*r/(1+r*r)
  ga=R(rng.randint(1,9),rng.randint(1,8));d=R(rng.randint(-9,9),7)
  delta=2*mul(ip(A,C),sub(k,Q(1)))[1]
  fp=-(ga*delta+(p+q)*d)/(2*(p-q))
  AX=add(Ax,mul((0,fp-d/2),A))
  CX=mul(k,add(Cx,mul((0,fp+d/2),C)))
  x0,j0=direct(A,C,Ax,Cx,ga);x1,j1=direct(A,mul(k,C),AX,CX,ga)
  assert j0==j1 and x0[0]==x1[0] and x1[1]-x0[1]==-2*ga*delta and x1[2]-x0[2]==ga*delta
  n+=1
 print(n,'exact rational point identities checked')
if __name__=='__main__':check()
