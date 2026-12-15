"""Finite regular radial Hankel check, opposed phases, and continuum identity controls."""
import json,numpy as np
from scipy.special import roots_legendre,spherical_jn
from scipy.linalg import eigvalsh
C=1/(np.sqrt(2)*np.pi);r0=4.;T=.125;m=1.

def rule(n,a,b):
 x,w=roots_legendre(n)
 return (a+b)/2+(b-a)*x/2,(b-a)*w/2
def hankel(l,z):
 v=np.ones_like(z,dtype=complex);s=v.copy();d=np.zeros_like(v)
 for j in range(1,l+1):
  v=v*(1j*(l+j)*(l-j+1)/(2*j*z))
  s+=v;d-=j*v
 return s,d
def regular(k,t,p,eps):
 t=t[:,None];p=p[None,:];r=r0+eps*t
 E=np.hypot(p,m);wminus=m*m/(E+p);wplus=E+p
 c=np.sqrt((1+m/E)/2);d=p/np.sqrt(2*E*(E+m))
 S,Sz=hankel(k-1,p*r);Q,Qz=hankel(k,p*r)
 u=c*S-eps*d*Q;uz=c*Sz-eps*d*Qz
 v=(-1)**(k-1)*(c*S.conj()+eps*d*Q.conj());vz=(-1)**(k-1)*(c*Sz.conj()+eps*d*Qz.conj())
 a=C*u/(2j*r);ap=C*eps*(uz-u)/(2j*r*r)
 b=-C*v/(2j*r);bp=-C*eps*(vz-v)/(2j*r*r)
 wa=wminus if eps==1 else wplus;wb=wplus if eps==1 else wminus
 b=b*np.exp(-2j*p*r0);bp=bp*np.exp(-2j*p*r0)
 out=[]
 for V,D,W in [(a,ap,wa),(b,bp,wb)]:
  phase=np.exp(-1j*t*W)
  out.append((phase*V,phase*(D-1j*W*V),W))
 return (out[1],out[0]) if eps==1 else (out[0],out[1])

def bessel(k,t,p,eps):
 t=t[:,None];p=p[None,:];r=r0+eps*t
 E=np.hypot(p,m);c=np.sqrt((1+m/E)/2);d=p/np.sqrt(2*E*(E+m))
 u=1j**(k-1)*p*spherical_jn(k-1,p*r)*c
 v=1j**(k-1)*p*spherical_jn(k,p*r)*(-eps*d)
 # radial convention uses common prefactor, with outgoing Hankel polynomial S_l.
 ur=1j**(k-1)*p*p*spherical_jn(k-1,p*r,derivative=True)*c
 vr=1j**(k-1)*p*p*spherical_jn(k,p*r,derivative=True)*(-eps*d)
 # Component l=k requires i**k, not i**(k-1).
 psi=u+1j*v; dr=ur+1j*vr
 a=C*np.exp(-1j*(E*t+p*r0))
 return a*psi,a*(-1j*E*psi+eps*dr)

def matrix(U,V,w):
 M=U.conj().T@(w[:,None]*(1j*V))
 return (M+M.conj().T)/2
def run(k,cap,n,nT,gatewidth=T):
 P=k*k/8.;t,wt=rule(nT,-gatewidth,gatewidth)
 gate=(1-(t/gatewidth)**2)**6;wt=wt*gate
 # A normalized real compact polynomial on each disjoint p interval.
 nB=8;xs,z=rule(n,-1,1);cent=np.geomspace(P+1,cap*P-1,nB)
 span=min(.70,.45*float(min(np.diff(cent))))
 p=(cent[:,None]+span*xs).ravel()
 w=span*z;b=(1-xs*xs)**5;b=b/np.sqrt(w@b**2)
 B=np.zeros((nB*n,nB))
 for j in range(nB):B[j*n:(j+1)*n,j]=w*b
 E=np.hypot(p,m)
 gain=[]
 for eps in (-1,1):
  (V,D,W),(v,d,_)=regular(k,t,p,eps)
  V=V/np.sqrt(E);D=D/np.sqrt(E);v=v/np.sqrt(E);d=d/np.sqrt(E)
  X=V@B;Y=D@B;x=v@B;y=d@B
  pos=(V*np.sqrt(W))@B; Q=pos.conj().T@(wt[:,None]*pos)
  f=matrix(X,Y,wt);s=matrix(x,y,wt); K=matrix(X+x,Y+y,wt);cross=K-f-s
  # Independently integrate one complex alternating wavepacket.
  z=(1j)**np.arange(nB)/np.sqrt(nB)
  direct=float(-wt@np.imag(((X+x)@z).conj()*((Y+y)@z)))
  assert abs(np.real(z.conj()@K@z)-direct)<1e-12
  gain.append(dict(eps=eps,floor=float(eigvalsh(K)[0]),gram_floor=float(eigvalsh(Q)[0]),
     residual=float(np.linalg.norm(f-Q,2)),weak=float(np.linalg.norm(s,2)),cross=float(np.linalg.norm(cross,2)),
     combined_error=float(np.linalg.norm(K-Q,2)),complex_control=direct))
 return dict(k=k,pmin=P,cap=cap,n=n,nT=nT,rows=gain)

def main():
 # Compare exact regular finite Hankel variety with direct spherical Bessels.
 checks=[]
 for eps in (-1,1):
  for k in (8,16,32):
   t=np.array([-.1,.04,.09]);p=np.array([k*k/8.,k*k*.6,2*k*k])
   (A,D,_),(B,F,_)=regular(k,t,p,eps); C,Tb=bessel(k,t,p,eps)
   # Common phase depends on ordering conventions; these two formulas agree.
   checks.append([eps,k,float(np.max(abs(A+B-C))),float(np.max(abs(D+F-Tb)))])
 assert max(max(x[-2:]) for x in checks)<4e-9,checks
 ans=[]
 for k in (8,16,32,64,96):
  for cap in (2.,8.):
   nT=256+int(2*T*cap*k*k/8.)
   lo=run(k,cap,12,nT); hi=run(k,cap,20,2*nT)
   err=max(abs(x['floor']-y['floor']) for x,y in zip(lo['rows'],hi['rows']))
   assert err<3e-9,(k,cap,err)
   assert min(a['gram_floor'] for a in hi['rows'])>=-1e-15
   hi['floor_refine_abs']=err;ans.append(hi)
 print(json.dumps(dict(rows=ans,bessel_check=checks),indent=2))

if __name__=='__main__':main()
