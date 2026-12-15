"""Two-channel finite ODE test of a forbidden + turn-halo residual compression."""
import json,numpy as np
from scipy.integrate import solve_ivp
from scipy.special import lambertw
from scipy.optimize import brentq
from scipy.linalg import eigvalsh
x0=3-2*np.log(2); om=1/np.sqrt(27)
def geom(x):
 u=lambertw(np.exp(x/2-1)).real;r=2*(1+u);f=u/(1+u)
 return r,f,np.sqrt(f)/r
def test(k,n,nx,edges,tol):
 D=.69*np.sqrt(k); rho0=1.2; step=(D-rho0)/n; rho=rho0+(np.arange(n)+.5)*step
 E=k*om-rho;ell=k**(-.5)*rho**(-1/6)
 L=np.array([brentq(lambda x:k*geom(x)[2]-e,edges[0],x0) for e in E]);R=np.array([brentq(lambda x:k*geom(x)[2]-e,x0,edges[1]) for e in E])
 pad=1.5; ED=k*om-D
 edgeL=brentq(lambda x:k*geom(x)[2]-ED,edges[0],x0);edgeR=brentq(lambda x:k*geom(x)[2]-ED,x0,edges[1]);
 span=max(x0-edgeL,edgeR-x0)+pad*k**(-.5)*rho0**(-1/6)+.35
 x=np.linspace(x0-span,x0+span,nx); dx=x[1]-x[0]
 def rhs(xx,z):
  V=k*geom(xx)[2];a,b=z.reshape((2,n))
  return (1j*np.array([E*a-V*b,V*a-E*b])).ravel()
 def fl(U):return abs(U[0])**2-abs(U[1])**2
 U=[]
 for q,s in zip(edges,(-1,1)):
  r,f,w=geom(q);v=k*w; vp=v*(3-r)/r**2;p=np.sqrt(E**2-v*v)
  A=E*vp/(4*p**3); theta=np.arctanh(v/E)/2;c,ss=np.cosh(theta),np.sinh(theta)
  a,b=(np.ones(n),1j*A) if s==1 else (-1j*A,np.ones(n))
  seed=np.array([c*a+ss*b,ss*a+c*b]);seed/=np.sqrt(abs(fl(seed)))
  sol=solve_ivp(rhs,(q,x0-s*span),seed.ravel(),method='DOP853',rtol=tol,atol=.02*tol,max_step=.6/E.max(),dense_output=True)
  assert sol.success
  U.append(sol.sol(x).reshape(2,n,nx))
 X,Y=U;det=lambda a,b:a[0]*b[1]-a[1]*b[0];flip=lambda a:np.conjugate(a[::-1])
 Wv=det(X,Y);m=nx//2; W=Wv[:,m];T=-1/W;tp=abs(T)**2
 rr=-det(X[:,:,m],flip(Y[:,:,m]))/W;rl=det(Y[:,:,m],flip(X[:,:,m]))/W
 S=np.array(U)*T[None,None,:,None]
 flux=max(np.max(abs(abs(rr)**2+tp-1)),np.max(abs(abs(rl)**2+tp-1)),np.max(abs(fl(S[0])+tp[:,None])),np.max(abs(fl(S[1])-tp[:,None])))
 r,f,w=geom(x);v=k*w
 dS=1j*np.stack((E[None,:,None]*S[:,0]-v*S[:,1],v*S[:,0]-E[None,:,None]*S[:,1]),axis=1)
 clip=lambda z:np.clip(z,0,1)
 smooth=lambda z:z**3*(10+z*(-15+6*z))
 ds=lambda z:30*z*z*(1-z)**2
 lhs=clip(2+2*(x[None,:]-L[:,None])/ell[:,None]/pad)
 rhs0=clip(2-2*(x[None,:]-R[:,None])/ell[:,None]/pad)
 c0=smooth(lhs)*smooth(rhs0)
 c1=(ds(lhs)*smooth(rhs0)-smooth(lhs)*ds(rhs0))*2/(ell[:,None]*pad)
 g=(1-((x-x0)/span)**2)**6/(f*r*r)*dx
 out=[]
 q=np.tile(E,2)
 df=.5*(np.sqrt(q[:,None])-np.sqrt(q[None,:]))**2
 for sign in (-1,1):
  i=(sign+1)//2; norm=np.sqrt(step/(2*np.pi*E))[:,None];phase=np.exp(-1j*sign*E[:,None]*(x-x0))
  raw=S[:,i]*phase*norm;draw=sign*dS[:,i]*phase*norm
  A=(raw*c0).reshape(2*n,nx);dA=(draw*c0+sign*raw*c1).reshape(2*n,nx)
  B=(raw*(1-c0)).reshape(2*n,nx);dB=(draw*(1-c0)-sign*raw*c1).reshape(2*n,nx)
  def ker(a,b,da,db):
   K=df*((a.conj()*g)@b.T)+.5j*((a.conj()*g)@db.T-(da.conj()*g)@b.T)
   env=df*((abs(a)*g)@abs(b).T)+.5*((abs(a)*g)@abs(db).T+(abs(da)*g)@abs(b).T)
   return K,env
  K,env=ker(A,A,dA,dA);mix,_=ker(A,B,dA,dB)
  he=np.max(abs(K-K.T.conj())); found=float(max(abs(eigvalsh(K))))
  hmix=mix+mix.conj().T
  row=float(np.max(env.sum(axis=1)))
  assert found<=row+1e-12 and he<5e-14
  masses=env.sum(axis=1);rr=np.tile(rho,2);jj=np.abs(rr[:,None]-rr[None,:])<=2*rr[:,None]**(1/3)
  masked=np.sum(env*jj,axis=1)/np.maximum(masses,1e-300)
  out.append(dict(ray=sign,turn_norm=found,turn_row_bound=row,
     scaled_turn_row=float(row*np.sqrt(k)/D**(1/6)),
     lower=float(eigvalsh(K)[0]),mixed_unphased_norm=float(max(abs(eigvalsh(hmix)))),
     local_fraction_min=float(masked.min()),hermiticity=float(he)))
 return dict(k=k,D=float(D),n=n,nx=nx,max_physical_flux=float(flux),max_wronskian=float(np.max(abs(Wv/W[:,None]-1))),min_transmission=float(min(tp)),rays=out)
def main():
 out=[]
 for k in (96,192,384):
  boundary_short=test(k,48,7201,(-24.,30.),5e-11)
  energy_base=test(k,48,7201,(-31.,39.),2e-12)
  energy_fine=test(k,72,7201,(-31.,39.),2e-12)
  c=test(k,72,10801,(-31.,39.),2e-12)
  err=max(abs(x['turn_norm']-y['turn_norm']) for x,y in zip(energy_fine['rays'],c['rays']))
  en=max(abs(x['turn_norm']-y['turn_norm'])/y['turn_norm'] for x,y in zip(energy_base['rays'],energy_fine['rays']))
  bd=max(abs(x['turn_norm']-y['turn_norm'])/y['turn_norm'] for x,y in zip(boundary_short['rays'],energy_base['rays']))
  print(k,err,en,bd,flush=True,file=__import__('sys').stderr)
  assert err<1e-7 and en<.10 and bd<.03 and c['max_physical_flux']<6e-7 and c['max_wronskian']<2e-7,(k,err,en,bd,c)
  out.append(dict(boundary_short=boundary_short,energy_base=energy_base,energy_fine=energy_fine,time_refined=c,time_refine=err,energy_rel=en,boundary_rel=bd))
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
