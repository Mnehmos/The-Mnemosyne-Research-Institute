"""Standing-root experiment with a real pressure change and imaginary spectral control."""
from pathlib import Path
import json
from fractions import Fraction as F
from scipy.linalg import eigh
from scipy.optimize import root
import numpy as np
D=Path(__file__).resolve().parent
E=lambda p:np.hypot(1,p)
V=lambda p:np.array([1.,(1-1j*p)/E(p)])/np.sqrt(2)
G=E(1)
sx=np.array([[0,1],[1,0]])
def ov(p,q): return np.vdot(V(p),V(q))
def mode(K,p): 
 a=np.zeros((2*K+1,2),complex);a[K+p]=V(p)
 return a.ravel()
def real_mode(K,p,z=1.):
 return mode(K,0) if p==0 else z*mode(K,p)+np.conj(z)*mode(K,-p)
def ker(K,e,theta):
 b=np.zeros(K+1,complex);b[0 if e else 1]=1. if e else 1j
 for k in range(1,K):
  b[k+1]=-ov(-1,k-1)/ov(1,k+1)*b[k-1]
 h=np.zeros(2*(2*K+1),complex)
 for p in range(K+1):
  h+=np.real(b[p])*mode(K,0)/(1.+G) if p==0 else real_mode(K,p,b[p]*np.exp(1j*p*theta))/(E(p)+G)
 return h
def model(K,a,sign,mix=0.):
 p=np.arange(-K,K+1);H=np.zeros((2*p.size,2*p.size),complex)
 for k,m in enumerate(p):
  H[2*k:2*k+2,2*k:2*k+2]=[[0,1+1j*m],[1-1j*m,0]]
  if k+1<p.size and mix:
   H[2*k:2*k+2,2*k+2:2*k+4]=a*mix/2*sx
   H[2*k+2:2*k+4,2*k:2*k+2]=a*mix/2*sx
  if k+2<p.size:
   H[2*k:2*k+2,2*k+4:2*k+6]=a/2*sx
   H[2*k+4:2*k+6,2*k:2*k+2]=a/2*sx
 val,w=eigh(H);wp=w[:,val>0];assert len(wp.T)==p.size
 Bs=[]
 if mix:
  zero=np.zeros_like(H[:,0]);zero[2*K:2*K+2]=np.array([1.,sign])/np.sqrt(2);Bs.append(zero)
 for j in range(1,K+1,1 if mix else 2):
  for q in range(2):
   a0=np.zeros_like(H[:,0]);a0[2*(K+j)+q]=1/np.sqrt(2)
   a0[2*(K-j)+1-q]=sign/np.sqrt(2)
   Bs.append(a0)
 B=np.column_stack(Bs);ev,ew=eigh(B.conj().T@H@B)
 gidx=np.argmin(abs(ev-G));b=B@ew[:,gidx]; g=float(ev[gidx])
 theta=np.pi/8+(0 if sign==1 else np.pi/2)
 phi=real_mode(K,1,np.exp(1j*theta)/np.sqrt(2))
 phase=np.vdot(phi,b);b*=np.conj(phase)/abs(phase)
 assert np.linalg.norm(b-np.conj(b.reshape(-1,2)[::-1].ravel()))<1e-11
 assert np.linalg.norm(H@b-g*b)<1e-11
 def P(v):
  q=wp@(wp.conj().T@v)
  q-=np.outer(b,b.conj())@q
  return (q+np.conj(q.reshape(-1,2,q.shape[1])[::-1].reshape(q.shape)))/2
 Ks=P(np.column_stack((ker(K,True,theta),ker(K,False,theta),real_mode(K,0))))
 ηe,ηo,ζ=Ks.T
 bases=P(np.column_stack([real_mode(K,j,t*np.exp(1j*j*theta)) for j in range(2,K+1) for t in (1.,1j)]))
 return p,H,val,w,b,g,ηe,ηo,ζ,bases,theta
def prog(K,a,sign,ep,mix=0.):
 p,H,val,w,φ,g,η,ηo,ζ,Z,θ=model(K,a,sign,mix)
 X=lambda x:np.exp(1j*x[:,None]*p)
 Q=lambda M,v:M@v.reshape(-1,2)
 dens=lambda f,h:np.sum(f.conj()*h,axis=1).real
 dg=lambda u:float(np.vdot(u,H@u-g*u).real)
 se,so,sz=map(dg,(η,ηo,ζ))
 assert se>0 and so>0 and sz<0,(se,so,sz)
 x=np.arange(512)*np.pi/256; A=X(x);e0=dens(Q(A,φ),Q(A,H@φ))
 def r0(z):
  u=η+Z@z
  q=dens(Q(A,u),Q(A,H@φ))+dens(Q(A,φ),Q(A,H@u))
  f=np.fft.fft(q)[1:K]/len(x)
  return np.r_[f.real,f.imag]
 O=np.zeros(Z.shape[1]);R0=r0(O)
 const=np.column_stack([r0(np.eye(len(O))[:,j])-R0 for j in range(len(O))])
 f=np.linalg.solve(const,-R0)
 en=η+Z@f
 e_t=dg(en)
 assert e_t>.015
 seed=np.r_[f,np.sqrt(-e_t/sz)]
 def state(z):
  u=η+Z@z[:-1]+1j*z[-1]*ζ
  norm=ep**2*np.vdot(u,u).real
  return (φ+ep*u)/np.sqrt(1+norm),u
 def res(z):
  c,u=state(z)
  e=dens(Q(A,c),Q(A,H@c))-e0
  f=np.fft.fft(e)[1:K]/(len(x)*ep)
  return np.r_[f.real,f.imag,dg(u)]
 DZ=np.column_stack((Z,1j*ζ))
 def jac(z):
  v,u=state(z); n=1+ep**2*np.vdot(u,u).real
  dc=ep*DZ/np.sqrt(n)-np.outer(v,ep**2*(np.conj(u)@DZ).real/n)
  dpsi=np.einsum('xp,pqj->xqj',A,dc.reshape(-1,2,dc.shape[1]))
  dh=np.einsum('xp,pqj->xqj',A,(H@dc).reshape(-1,2,dc.shape[1]))
  psi=Q(A,v);hv=Q(A,H@v)
  de=np.sum(psi.conj()[:,:,None]*dh+dpsi.conj()*hv[:,:,None],axis=1).real
  f=np.fft.fft(de,axis=0)[1:K]/(ep*len(x))
  grow=2*(DZ.conj().T@(H@u-g*u)).real
  return np.vstack((f.real,f.imag,grow[None]))
 sol=root(res,seed,jac=jac,tol=2e-11,options={"factor":.2})
 residual=float(np.max(np.abs(res(sol.x))))
 assert residual<5e-11,(K,a,sign,ep,residual)
 c,r=state(sol.x); x=(np.arange(6144)+.321)*np.pi/3072;A=X(x)
 def real(u):
  z=Q(A,u); dz=Q(A,np.repeat(1j*p,2)*u);gg=1+a*(np.cos(2*x)+mix*np.cos(x))
  return z,np.column_stack((dz[:,1]+gg*z[:,1],-dz[:,0]+gg*z[:,0]))
 ψ,h=real(c);ψ0,h0=real(φ)
 dρ=dens(ψ,h)-dens(ψ0,h0);dB=dens(ψ,ψ[:,::-1])-dens(ψ0,ψ0[:,::-1])
 h1=np.mean(dB*np.exp(-1j*(x+θ))); n=dens(ψ,ψ); n0=dens(ψ0,ψ0)
 # Independent weighted smallest singular value of finite complementary map.
 smin=np.linalg.svd(const / np.repeat(1+np.arange(2,K+1),2)[None,:],compute_uv=False)[-1]
 return dict(K=K,lam=a,mix=mix,parity=sign,epsilon=ep,reference_E=g,seed_even_defect=se,seed_odd_defect=so,im_defect=sz,
  projected_even_defect=e_t,complement_smallest_weighted_sv=float(smin),alpha=float(sol.x[-1]),solver_residual=residual,
  unprojected_density_max=float(max(abs(dρ))),mean_number_error=float(abs(np.mean(n-n0))),local_number_max=float(max(abs(n-n0))),
  referenced_pressure_harmonic=[float(h1.real),float(h1.imag)],raw_pressure_harmonic=float(abs(h1)),neg_spectral_residual=float(np.linalg.norm(w[:,val<0].conj().T@c)))
R=[]
for lam in (0.,-.02,.02,-.05,.05):
 for s in (-1,1):
  for K in (12,24,42,60):
   r=prog(K,lam,s,.05); R.append(r)
   if K==60:
    print(lam,s,r['reference_E'],r['projected_even_defect'],r['im_defect'],r['unprojected_density_max'],r['raw_pressure_harmonic'],flush=True)
    assert r['unprojected_density_max']<3e-10 and abs(r['mean_number_error'])<1e-12 and r['raw_pressure_harmonic']>.003
for lam in (-.05,.05):
 for sign in (-1,1):
  for K in (12,24,42,60):
   r=prog(K,lam,sign,.05,.17);R.append(r)
   if K==60:
    print('mixed',lam,sign,r['reference_E'],r['unprojected_density_max'],r['raw_pressure_harmonic'],flush=True)
    assert r['unprojected_density_max']<3e-10 and r['raw_pressure_harmonic']>.003
(D/'standing275.json').write_text(json.dumps(R,indent=2,sort_keys=True)+'\n')
