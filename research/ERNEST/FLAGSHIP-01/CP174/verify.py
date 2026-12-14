import json, math, os
import numpy as np
from numpy.polynomial.legendre import leggauss
from sequence import fixtures, second, E, bar, v, G0, G, M,K,RADIUS,cz,grid
from reference import one
def tf(p,q,n):
 d=E(p)-E(q)-n@(p-q)
 return .5*d*bar(p)@(G0-np.einsum('i,ijk->jk',n,G))@v(q)
def overlap(p,q,kappa,nr,nang,n1,n2):
 rs,rw=leggauss(nr);u,w=grid(nang)
 r=(rs+1)*kappa/2; W=rw*kappa/2*r*r/(2*E(r[:,None]*np.ones((1,3))*np.array([[0,0,1.]]),M)*(2*np.pi)**3)
 f=np.exp(1-1/(1-(r/kappa)**2))
 I=one(kappa)["reference_integral"]
 W*=f*(I/(4*np.pi*np.dot(W,f)))
 terms=[]
 g1,g2=grid(n1),grid(n2)
 for i,rr in enumerate(r):
  st=np.zeros((2,2),complex)
  for k,wj in zip(rr*u,w):
   A,err,ag=second(p,k,q,g1,g2)
   assert ag>0
   st+=wj*A
  terms.append(st*W[i])
 return np.sum(terms,axis=0),float(I)
def exact_spincheck():
 import sympy as s
 from sympy.physics.matrices import mgamma
 R=s.Rational; I=s.I
 gg=[mgamma(j) for j in range(4)]
 g5=I*gg[0]*gg[1]*gg[2]*gg[3]
 ident=s.eye(4)
 def ds(k,k1):return k[0]*k1[0]-sum(k[j]*k1[j] for j in range(1,4))
 def sl(z):return z[0]*gg[0]-sum((z[j]*gg[j] for j in range(1,4)),s.zeros(4))
 def enum(a,b,x):
  A=s.zeros(4)
  for y,z in [(a,b),(b,a)]:
   q=x-y;D=s.simplify(ds(q,q)-1)
   assert D!=0
   A+=sl(y)*g5*I*(sl(q)+ident)*sl(z)*g5/D
  return A.applyfunc(s.simplify)
 M=R(3,4);K=s.sqrt(7)/4
 E0=3*s.sqrt(2)/4; Z=s.simplify((1-M)*(E0-M)/K); X=s.sqrt(R(1,8)-Z**2)
 Q=s.Matrix([E0,X,0,Z]);c=s.Matrix([1,0,0,K]);o=s.Matrix([M,0,0,0])
 P=Q+c-o;q=s.Matrix([E0,-X,0,-Z]);a=s.Matrix([E0,0,0,R(3,4)]);b=s.Matrix([E0,0,0,-R(3,4)])
 RR=I*enum(c,-o,P)*(sl(Q)+ident)*enum(a,b,Q)
 def contraction(RR,p,q,L):
  return s.simplify(ds(p-q,L)/2*s.trace((sl(p)+ident)*RR*(sl(q)-ident)*sl(L)))
 inc=contraction(RR,P,q,s.Matrix([1,0,0,1]))
 assert abs(complex(inc.evalf()))>.001
 # Prompt at CP170 nonresonant kinematics, no summand called a probability.
 import itertools
 k=[c,s.Matrix([1,0,0,-K]),c,-o]
 p=s.Matrix([R(9,8),s.sqrt(10)/8,0,s.sqrt(7)/8]);q=s.Matrix([R(9,8),-s.sqrt(10)/8,0,s.sqrt(7)/8])
 out=s.zeros(4); lo=10
 for perm in itertools.permutations(k):
  A=ident;Q=p
  for j,z in enumerate(perm):
   A=A*sl(z)*g5
   if j<3:
    Q=Q-z; dd=s.simplify(ds(Q,Q)-1);lo=min(lo,abs(dd))
    A=A*I*(sl(Q)+ident)/dd
   A=A.applyfunc(s.expand)
  out+=A
 zz=contraction(out,p,q,s.Matrix([1,0,0,1]))
 xx=contraction(out,p,q,s.Matrix([1,1,0,0]))
 assert zz==0 and abs(complex(xx.evalf()))>.1
 return dict(residue_z_exact=str(inc),residue_z_complex=[float(s.re(inc)),float(s.im(inc))],prompt_x_exact=str(xx),prompt_z_exact=str(zz),min_prompt_den=str(lo))
if __name__=='__main__':
 p,q=fixtures()
 exact=exact_spincheck()
 print('exact',exact,flush=True)
 rows=[]
 for kap,res in [(.02,(3,5,40,36)),(.06,(3,5,40,36)),(.06,(4,6,52,48)),(.06,(4,6,72,64)),(.06,(6,8,52,48))]:
  X,I=overlap(p,q,kap,*res)
  C=[np.vdot(tf(p,q,b),X) for b in [np.eye(3)[0],cz,-cz]]
  assert C[1].imag>0 and I>0
  rows.append(dict(kappa=kap,res=list(res),scalar_reference_integral=I,reduced_coefficient_norm=float(np.linalg.norm(X)),coeff_scaled=float(np.linalg.norm(X)/I),stress_coeff=[float(v.imag) for v in C]))
  print(rows[-1],flush=True)
 kappa=.06;Pmin=K-3*RADIUS-kappa;Pmax=K+3*RADIUS+kappa
 e_min=math.hypot(2,Pmin); xi_min=4/(math.hypot(2,Pmax)+Pmax)
 gate={'time':{str(s):math.exp(-.5*(s*e_min)**2) for s in [1,2,3,4]},'null':{str(s):math.exp(-.5*(s*xi_min)**2) for s in [1,2,3,4]}}
 assert Pmin>0
 res=dict(exact=exact,overlap=rows,poles=dict(p=p.tolist(),q=q.tolist()),central_support_min_beta=float(Pmin/e_min),Pmin=Pmin,Pmax=Pmax,omega_min=e_min,xi_min=xi_min,gaussian_suppression=gate,
          scalar_collateral_pair_invariant=(3-M)**2-K*K)
 json.dump(res,open('result.json','w'),indent=2)
