"""CP195: exact flat spherical spinors and finite-packet moving-ray controls."""
import json
import numpy as np
from scipy.special import roots_legendre,spherical_jn
from scipy.linalg import eigh
C=1/(np.sqrt(2)*np.pi)

def rule(n,a,b):
 x,w=roots_legendre(n)
 return a+(x+1)*(b-a)/2,w*(b-a)/2

def mode(t,p,m=1.,r0=4.,eps=1,kap=-1,moving=True):
 t,p=np.asarray(t)[:,None],np.asarray(p)[None,:]
 E=np.hypot(p,m)
 c,d=np.sqrt((1+m/E)/2),p/np.sqrt(2*E*(E+m))
 r=r0+(eps*t if moving else 0.)
 j0,j1=(spherical_jn(l,p*r) for l in [0,1])
 j0r,j1r=(p*spherical_jn(l,p*r,derivative=True) for l in [0,1])
 if kap==-1:
  u,v=c*j0-1j*eps*d*j1,c*j0r-1j*eps*d*j1r
 else:
  u,v=1j*c*j1-eps*d*j0,1j*c*j1r-eps*d*j0r
 phase=C*p*np.exp(-1j*E*t)
 # In both experiments derivative is along k; only evaluation position differs.
 return phase*u,phase*(-1j*E*u+eps*v)

def split(t,p,m,r0,eps,kap):
 t=np.asarray(t)[:,None];p=np.asarray(p)[None,:]
 E=np.hypot(p,m);c=np.sqrt((1+m/E)/2);d=p/np.sqrt(2*E*(E+m));r=r0+eps*t
 parts=[]
 for s in [-1,1]:
  if kap==-1:
   A=1j*(eps*d-s*c)/(2*r)-eps*s*d/(2*p*r*r)
  else:
   A=1j*(eps*s*d-c)/(2*r)+s*c/(2*p*r*r)
  parts.append(C*A*np.exp(1j*s*p*r0-1j*(E-s*eps*p)*t))
 return parts

def direct(t,p,m,r0,eps,kap,n=100):
 # At n=z, azimuth-integrated Cartesian spinor plane-wave expansion.
 q,w=roots_legendre(n); r=r0+eps*t; E=np.hypot(p,m)
 c=np.sqrt((1+m/E)/2);d=p/np.sqrt(2*E*(E+m))
 U=np.array([c+0*q,d*q] if kap==-1 else [c*q,d+0*q])
 A=np.array([[1,-eps],[-eps,1]])
 phase=C*p*np.exp(1j*(p*r*q-E*t))*w/2
 psi=U@phase; deriv=U@(phase*(-1j*(E-eps*p*q)))
 return psi[0]-eps*psi[1],-np.imag(psi.conj()@A@deriv)

def gate(n,T):
 t,w=rule(n,-T,T); g=(1-(t/T)**2)**3
 return t,w*g*g/(np.dot(w,g*g))

def matrix(p,pw,t,tw,**kw):
 M,D=mode(t,p,**kw)
 X=M*np.sqrt(tw[:,None]*pw[None,:]);Y=D*np.sqrt(tw[:,None]*pw[None,:])
 B=X.conj().T@Y
 return (B.conj().T-B)/(2j)

def packet(p,params):
 p0,p1,p2,rs,z=params
 b=np.maximum(0.,1-((p-p0)/rs)**2)**3
 c=np.maximum(0.,1-((p-p1)/rs)**2)**3
 return b+c*z

def expectation(params,n1,n2,**kw):
 T=kw.pop('T'); a,b,_,s,z=params
 # Resolve support edges exactly rather than relying on an optimization grid.
 edges=sorted(set([max(0,a-s),a+s,max(0,b-s),b+s]))
 pp,ww=zip(*(rule(n1,l,r) for l,r in zip(edges,edges[1:])))
 p=np.concatenate(pp);w=np.concatenate(ww);t,tw=gate(n2,T)
 v=packet(p,params);norm=np.dot(w,abs(v)**2); v=v/np.sqrt(norm)
 M,D=mode(t,p,**kw)
 stress=float(-np.dot(tw,np.imag((M@(w*v)).conj()*(D@(w*v)))))
 return dict(mean=stress,mean_energy=float(np.dot(w,np.hypot(p,kw.get('m',1))*abs(v)**2)))

def main():
 audit=[]
 for q in [-1,1]:
  for k in [-1,1]:
   for m in (0.,1.,4.):
    for p in (.03,.4,1.0,2.5,7.,18.):
     for t in (-.3,0,.4):
      u,d=mode([t],[p],m=m,eps=q,kap=k)
      x,y=direct(t,p,m,4.,q,k)
      s=sum(split([t],[p],m,4.,q,k))
      audit.append([abs(u.item()-x),abs(float(-np.imag(u.conj()*d).item())-y),abs(u.item()-s.item())])
 assert np.max(audit)<3e-13
 # A unit spinor eigenstate of alpha_z with v=+1 has zero stress along k_+ even before smearing.
 I=np.eye(2);X=np.array([[0,1],[1,0]])
 for q in [-1,1]:
  for v in [-1,1]:
   s=np.array([1,v])/np.sqrt(2)
   got=s@(I-q*X)@s*(7-q*v*7)
   assert abs(got-(0 if q==v else 28))<1e-13
 # Track a fixed compact radial two-packet family, optimized ONLY on the coarse mesh.
 cases=[]
 for T in [.15,.4,.8,1.25]:
  t,tw=gate(144,T)
  for k in [-1,1]:
   for moving in [False,True]:
    p,pw=rule(128,.01,20)
    B=matrix(p,pw,t,tw,kap=k,moving=moving)
    e,u=eigh(B,subset_by_index=[0,0])
    bb=[]
    for a in [.5,1.,1.5,2.5,4.,6.,9.]:
     for b in [1.,1.5,2.5,4.,6.,9.,12.]:
      if b<=a:continue
      for width in [.18,.35]:
       F=np.array([packet(p,(a,b,0,width,0)),packet(p,(b,a,0,width,0))]).T
       F=F*np.sqrt(pw[:,None]); G=F.conj().T@F
       if np.linalg.det(G)<1e-10:continue
       e2,z=eigh(F.conj().T@B@F,G)
       if abs(z[0,0])>1e-7:bb.append((e2[0],(a,b,0,width,z[1,0]/z[0,0])))
    _,params=min(bb,key=lambda x:x[0])
    a=expectation(params,24,144,kap=k,moving=moving,T=T)
    b=expectation(params,48,288,kap=k,moving=moving,T=T)
    c=expectation(params,48,288,kap=k,moving=not moving,T=T)
    cases.append(dict(T=T,k=k,optimized_on_moving=moving,grid_min=float(e[0]),
                      packet_parameters=list(params[:4])+[params[4].real,params[4].imag],
                      clean_coarse=a,clean_fine=b,same_packet_other_probe=c,
                      minimum_grid_mode_diagonal=float(np.min(np.diag(B).real))))
 hf=[]
 for m in [0.,1.,4.]:
  for k in [-1,1]:
   for p in [100.,1000.,10000.]:
    f,s=split([0],[p],m,4.,1,k)
    hf.append(dict(m=m,k=k,p=p,p_times_copropagating=abs(p*s.item()),
                   counterpropagating=abs(f.item())))
 out=dict(max_cartesian_proj_stress_split_errors=np.max(audit,axis=0).tolist(),cases=cases,high_frequency=hf)
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
