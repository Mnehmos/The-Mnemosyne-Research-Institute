import ast, json, hashlib, math
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import gamma
src=Path('cp277_reference.py').read_bytes()
assert hashlib.sha1(b'blob '+str(len(src)).encode()+b'\0'+src).hexdigest()=='07099f9d19628ad5456149ff061916ce2746e4e6'
# Import the verified upstream functions, not the upstream result loop.
mod=ast.parse(src)
mod.body=mod.body[:next(i for i,node in enumerate(mod.body) if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='out' for t in node.targets))]
exec(compile(mod,'cp277_reference.py','exec'))
def matrices(q,m1,m2,N):
 p,w=leg(320);p=p*18;w=w*18
 D=np.prod(p[:,None]**2+np.arange(1,q+1)[None,:]**2,axis=1)
 A=np.stack([A0(p,m1)/N[0],A0(p,m2)/N[1]])
 G0=(A*(D*w))@A.T
 H0=(A*(D*w*np.hypot(q,p)))@A.T
 return G0,H0
def residue_scale(q,n):
 eta=q-n
 a,_=ex(q,eta)
 v=(-1)**eta*sqrt(eta*factorial(n)/factorial(q+eta))*factorial(q+eta)/factorial(q)*comb(q,eta)
 return a/v
def state(q,m1,m2,z,t,phi,X,T):
 r=box(q,4,X);l=box(q,2,X);F1,G1,P1,Q1=cont(q,m1,X,T,q-.45,384);F2,G2,P2,Q2=cont(q,m2,X,T,q-.45,384)
 return (r,l,F1,G1,P1,Q1,F2,G2,P2,Q2)
def splice_branch(q,A,x,which):
 # Integrate the cut for y=q+u/x to height q+.8. Return with e^(-qx) x^(-3/2) removed.
 # The factor 1/E in V has a p-dependent zero from (q+ip) at p=iq.
 # Use q-y=-u/x stably instead of subtracting q from q+u/x.
 def kernel(u):
  y=q+u/x; z=np.array([complex(0,y)]);t=np.array([np.tanh(x)])
  P,DP=poly(q,z,t); P=float(P[0,0].real); DP=float(DP[0,0].real)
  pref=A(1j*y).real*np.exp(-u)
  fac=np.sqrt(u*(2*q+u/x))
  if which=='HU':return pref*P*fac
  st=4*np.exp(-2*x)/(1+np.exp(-2*x))**2
  return pref*(P*fac/(2*q+u/x)- x*(st*DP+q*(np.tanh(x)-1)*P)/fac)
 return -np.sqrt(2/np.pi)*quad(kernel,0,.8*x,epsrel=2e-10,epsabs=1e-11,limit=100)[0]
out={}
for q in (8,10):
 er,el=E(q,4),E(q,2);eta=q-4;ell=q-2;N=[ledger(q,m)[0] for m in (eta,ell)]
 G,Hm=matrices(q,eta,ell,N);K=Hm-er*G
 Rr,Rl=residue_scale(q,4),residue_scale(q,2)
 # Solve the real continuum ratio using its true energy quadratic form.
 roots=np.roots([K[0,0],2*K[0,1],K[1,1]-(er-el)*Rl**2])
 assert roots.dtype.kind!='c' and len(roots)==2
 X=np.linspace(0,5,101); xx=8*(1+leg(160)[0]);wx=8*leg(160)[1]
 f1,g1,_,_=cont(q,eta,xx,0,0,384);f2,g2,_,_=cont(q,ell,xx,0,0,384)
 M=np.array([f1,f2]);HM=np.array([g1,g2])
 GG=np.einsum('ajx,bjx,x->ab',M.conj(),M,wx).real;SH=np.einsum('ajx,bjx,x->ab',M.conj(),HM,wx).real
 assert np.max(abs(GG-G))<1e-10 and np.max(abs(SH-Hm))<1e-9
 rows=[]
 for z in sorted(roots):
  ray=np.array([z,1.])
  W=float(ray@G@ray+Rl**2);U=z*Rr
  d=.035/max(np.sqrt(W),abs(U));c=np.sqrt(1.-W*d*d)
  w=d*np.exp(1j*np.arccos((W-U*U)*d/(2*c*U))); Z=c+U*w
  low=-Rl*w; assert abs(abs(Z)-1)<1e-13
  assert abs(abs(c)**2+abs(low)**2+float(ray@G@ray)*abs(w)**2-1)<1e-13
  assert abs(abs(c)**2*er+abs(low)**2*el+float(ray@Hm@ray)*abs(w)**2-er)<1e-12
  assert abs(low+Rl*w)<1e-15
  vals=[]
  for T in (0.,.4):
   r,l,F1,G1,P1,Q1,F2,G2,P2,Q2=state(q,eta,ell,z,d,w,X,T)
   assert np.max(abs(P1-Rr*np.exp(-1j*T*er)*r))<1e-9
   assert np.max(abs(P2-Rl*np.exp(-1j*T*el)*l))<1e-8
   ref=Z*np.exp(-1j*T*er)*r
   unt=w*(z*F1+F2);hint=w*(z*G1+G2)
   D=energy(unt,hint)+np.sum((ref.conj()*hint+unt.conj()*(er*ref)).real,axis=0)
   vals.append(dict(time=T,min=float(min(D)),max=float(max(D)),center=float(D[0])))
  A=lambda p:float((w/Z).real)*(z*A0(p,eta)/N[0]+A0(p,ell)/N[1])
  amp=A(1j*q).real*np.prod(q+np.arange(1,q+1))
  C0=-2*np.sqrt(q/np.pi)*gamma(1.5)*amp
  assert abs(C0)>1e-14 and abs((w/Z).real)>1e-15
  check=[]
  for x in (12.,24.,48.,96.,192.):
   B0=splice_branch(q,A,x,'HU');BV=splice_branch(q,A,x,'V')
   check.append([x,B0/C0,2*q*BV/B0])
  assert abs(check[-1][1]-1)<.12 and abs(check[-1][2]-1)<.01
  rows.append(dict(ratio=float(z),d=float(d),c_ref=float(c),c_low=abs(low),continuum_probability=float(ray@G@ray)*abs(w)**2,Re_projected_coeff=float((w/Z).real),residue_lower_error=abs(low+Rl*w),branch_HU_coefficient=float(C0),cut_scaled_ratios=check,finite_x=vals))
 out[q]=dict(norm_G=G.tolist(),energy_H=Hm.tolist(),K=K.tolist(),Gram_condition=float(np.linalg.cond(G)),spectral_orthogonality_correction=float(G[0,1]),Rr=Rr,Rl=Rl,margin=float((er-el)*Rl**2-K[1,1]),independent_real_space_gram_max=float(np.max(abs(GG-G))),independent_real_space_energy_max=float(np.max(abs(SH-Hm))),roots=rows)
Path('results.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
