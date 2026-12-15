"""Exact mode normalization and fixed smooth-gate trials at p proportional to k."""
import json
import numpy as np
from parent202 import regular,rule,m,T,matrix,r0,C
from scipy.linalg import eigvalsh
from scipy.special import spherical_jn,spherical_yn
def positive(l,p,r):
 rho=l*(l+1)/(p*r)**2
 n=np.ones_like(rho)
 w=n.copy();d=np.zeros_like(rho)
 for j in range(1,l+1):
  n=n*(2*j-1)/(2*j)*rho*(1-j*(j-1)/(l*(l+1)))
  w+=n;d-=2*j*n
 return w,d
def stable(k,t,p,eps):
 tt=t[:,None];pp=p[None,:];rr=r0+eps*tt;z=pp*rr
 E=np.hypot(pp,m);c=np.sqrt((1+m/E)/2);d=pp/np.sqrt(2*E*(E+m))
 Z=C*pp*np.exp(-1j*(E*tt+pp*r0))/2
 V=[]
 for sg in (1,-1):
  def F(l,prime):return spherical_jn(l,z,derivative=prime)+sg*1j*spherical_yn(l,z,derivative=prime)
  H=c*1j**(k-1)*F(k-1,False)-eps*d*1j**k*F(k,False)
  D=c*1j**(k-1)*F(k-1,True)-eps*d*1j**k*F(k,True)
  V.append((Z*H,Z*(eps*pp*D-1j*E*H)))
 return (V[0],V[1]) if eps==-1 else (V[1],V[0])
def run(k,A,cap,N,nt):
 P=A*k;u=np.linspace(0,1,8)
 c=P+.6+(cap*P-P-1.2)*u**1.4
 z,q=rule(N,-1,1)
 h=min(.45,.45*np.min(np.diff(c)))
 p=(c[:,None]+h*z[None,:]).ravel()
 w=h*q;B0=(1-z*z)**5;B0/=np.sqrt(w@B0**2)
 B=np.zeros((p.size,8))
 for j in range(8):B[j*N:(j+1)*N,j]=w*B0
 E=np.hypot(p,m)
 t,wt=rule(nt,-T,T);wt*=np.maximum(0,1-(t/T)**2)**6
 out=[]
 for eps in (-1,1):
  (X,dX),(Y,dY)=stable(k,t,p,eps)
  r=(r0+eps*t)[:,None]
  W,D=positive(k,p[None,:],r)
  # Stable reciprocal formula avoids subtracting nearly equal E and p.
  lamf=E+p/W;lams=m*m/(E+p)+p*(W-1)/W
  p0=p[None,:]
  invu=k*k/p0
  deriv=(p/E-1/W+D/W**2)*(-p0/invu)
  assert np.min(lams)>0 and np.min(deriv)>0
  zz=p0*r
  mod=zz**2*(spherical_jn(k,zz)**2+spherical_yn(k,zz)**2)
  modulus=float(np.max(np.abs(mod-W)))
  A0=X/np.sqrt(E);A1=Y/np.sqrt(E)
  F=A0@B;S=A1@B
  dq=(dX+dY)/np.sqrt(E)
  M=matrix(F+S,dq@B,wt)
  Qf=(A0*np.sqrt(lamf))@B;Qs=(A1*np.sqrt(lams))@B
  Q=Qf.conj().T@(wt[:,None]*Qf)+Qs.conj().T@(wt[:,None]*Qs)
  ef=matrix(F,(dX/np.sqrt(E))@B,wt)-Qf.conj().T@(wt[:,None]*Qf)
  es=matrix(S,(dY/np.sqrt(E))@B,wt)-Qs.conj().T@(wt[:,None]*Qs)
  ec=M-Q-ef-es
  out.append(dict(eps=eps,floor=float(eigvalsh(M)[0]),positive_floor=float(eigvalsh(Q)[0]),
        strong_error=float(np.linalg.norm(ef,2)),weak_error=float(np.linalg.norm(es,2)),cross=float(np.linalg.norm(ec,2)),
        gap=float(np.min(lamf.min(axis=1)-lams.max(axis=1))),reciprocal_slope=[float(deriv.min()),float(deriv.max())],
        squared_modulus_error=modulus))
 return out
def main():
 out=[]
 for eps in (-1,1):
  q=stable(12,np.array([-.03,.08]),np.array([36.,83.]),eps)
  u=regular(12,np.array([-.03,.08]),np.array([36.,83.]),eps)
  assert max(float(np.max(abs(a-b))) for f,g in zip(q,u) for a,b in zip(f,g))<2e-11
 for k in (16,32,64,128):
  for A in (.53,1.5,3.):
   nt=220+int(.4*8*A*k)
   a=run(k,A,8,12,nt)
   b=run(k,A,8,20,2*nt)
   r=max(abs(x['floor']-y['floor']) for x,y in zip(a,b))
   assert r<2e-9 and max(t['squared_modulus_error'] for t in b)<5e-10, (k,A,r,b)
   assert all(t['gap']>0 for t in b)
   out.append(dict(k=k,lower_over_k=A,cap_over_lower=8,rows=b,floor_refinement=r))
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
