"""Full regular spectrum matrices and the coherent positive comparator."""
import json
import numpy as np
from scipy.special import jv,yv,betaincc
from scipy.linalg import eigvalsh
from parent202 import r0,T,C,rule,matrix

def evaluate(k,eps,m,N,nt,cap):
 p0=(k+.5)/r0
 cen=p0*np.unique(np.r_[.015,.08,.25,.55,.78,.9,.95,.99,1.01,1.04,1.08,1.15,1.25,1.5,2.,2.7,3.2,3.9,np.geomspace(4.,cap,4)])
 x,w=rule(N,-1,1); h=np.minimum(.27,.32*np.minimum(np.r_[cen[0],np.diff(cen)],np.r_[np.diff(cen),cen[-1]]))
 p=(cen[:,None]+h[:,None]*x[None,:]).ravel()
 B=np.zeros((len(p),len(cen)));bb=(1-x*x)**5
 for i,hi in enumerate(h):
  B[i*N:(i+1)*N,i]=hi*w*bb/np.sqrt(hi*(w@bb**2))
 t,wt=rule(nt,-T,T);wt*=np.maximum(0,1-(t/T)**2)**6
 t=t[:,None];p=p[None,:];r=r0+eps*t;z=p*r;E=np.hypot(p,m)
 c=np.sqrt((1+m/E)/2);d=p/np.sqrt(2*E*(E+m));z0=np.exp(-1j*(E*t+p*r0))*C*p/np.sqrt(E)
 def jj(l,Z,kind):
  return np.sqrt(np.pi/(2*Z))*kind(l+.5,Z)
 j=jj(k,z,jv);o=jj(k-1,z,jv)
 dj=o-(k+1)*j/z;do=jj(k-2,z,jv)-k*o/z
 A=z0*(c*1j**(k-1)*o-eps*d*1j**k*j)
 dA=z0*eps*p*(c*1j**(k-1)*do-eps*d*1j**k*dj)-1j*E*A
 m0=A@B;m1=dA@B
 H=matrix(m0,m1,wt)
 s=1-k*(k+1)/z**2; d0=min(.08,1.4*k**(-2/3)); cL=betaincc(6,6,np.clip((s-d0)/d0,0,1));hR=1-cL
 zs=np.where(hR>0,z,np.sqrt(k*(k+1)/(1-d0)))
 jk=jj(k,zs,jv);yk=jj(k,zs,yv);oj=jj(k-1,zs,jv);oy=jj(k-1,zs,yv)
 w0=zs**2*(jk*jk+yk*yk);mu=p/w0
 U=(hR*z0*.5*(c*1j**(k-1)*(oj+1j*oy)-eps*d*1j**k*(jk+1j*yk)))
 V=(hR*z0*.5*(c*1j**(k-1)*(oj-1j*oy)-eps*d*1j**k*(jk-1j*yk)))
 if eps==1: U,V=V,U
 low=cL*A
 diff=float(np.max(abs(low+U+V-A)))
 assert diff<3e-13,(k,eps,m,diff)
 legs=[(low*np.sqrt(E))@B,(U*np.sqrt(E+mu))@B,(V*np.sqrt(np.maximum(0,E-mu)))@B]
 q=sum(legs);Q=q.conj().T@(wt[:,None]*q)
 diag=sum(l.conj().T@(wt[:,None]*l) for l in legs)
 # Norm of genuinely present mixed positive comparator terms is not silently dropped.
 return dict(floor=float(eigvalsh(H)[0]),norm=float(np.linalg.norm(H-Q,2)),
             positive_floor=float(eigvalsh(Q)[0]),coherence=float(np.linalg.norm(Q-diag,2)),
             identity=diff,scaled_row=float(k**(1/3)*np.linalg.norm(H-Q,2)))

def main():
 out=[]
 for k in (24,48,96,192,384):
  for ep in (-1,1):
   for m in (0.,1.):
    cap=5 if k<300 else 4.5
    nt=140+k
    a=evaluate(k,ep,m,10,nt,cap);b=evaluate(k,ep,m,16,2*nt,cap)
    err=max(abs(a[key]-b[key]) for key in ('floor','norm','coherence'))
    assert err<1e-7,(k,ep,m,err)
    out.append(dict(k=k,ray=ep,m=m,max_over_nominal_turning=cap,refinement=err,**b))
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
