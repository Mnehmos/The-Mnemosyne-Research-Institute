"""Independent quadrature tests of the projection and square-root identities."""
from pathlib import Path
import json
from numpy.polynomial.legendre import leggauss
import numpy as np
from scipy.linalg import eigh
P=Path(__file__).resolve().parent
def matrix(K,a):
 p=np.arange(-K,K+1); eye=np.eye(len(p)); M=np.diag(1+1j*p)
 M+=a/2*(np.roll(eye,3,axis=0)+np.roll(eye,-3,axis=0))*((abs(p[:,None]-p[None,:]))==3)
 H=np.block([[M*0,M],[M.conj().T,M*0]])
 return H
out=[]
q,w=leggauss(112); theta=(q+1)*np.pi/4; w*=np.pi/4
for a in (-.15,-.05,0.,.05,.15):
 L=matrix(10,a);F=matrix(10,0)
 E,U=eigh(L);ex,V=eigh(F)
 A=L@L;B=F@F;Delta=A-B;I=np.eye(L.shape[0])
 expected=(U*abs(E))@U.conj().T-(V*abs(ex))@V.conj().T
 expected_p=U[:,E>0]@U[:,E>0].conj().T-V[:,ex>0]@V[:,ex>0].conj().T
 R=np.zeros_like(L);S=np.zeros_like(L)
 for z,weight in zip(theta,w):
  t=np.tan(z); dt=1+t*t
  aa=np.linalg.solve(A+t*t*I,I);bb=np.linalg.solve(B+t*t*I,I)
  R+=weight*2*t*t*dt/np.pi*(bb@Delta@aa)
  rl=np.linalg.solve(L-1j*t*I,I);rf=np.linalg.solve(F-1j*t*I,I)
  dif=rl@(F-L)@rf
  S+=weight*dt/(2*np.pi)*(dif+dif.conj().T)
 r=np.linalg.norm(R-expected,ord=2); s=np.linalg.norm(S-expected_p,ord=2)
 assert r<1e-11 and s<1e-12
 out.append(dict(lambda_=a,square_root_replay_error=float(r),projector_replay_error=float(s),
  square_root_difference_l2_op=float(np.linalg.norm(expected,ord=2)),projection_difference_l2_op=float(np.linalg.norm(expected_p,ord=2))))
 print(out[-1])
(P/'operators274.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
