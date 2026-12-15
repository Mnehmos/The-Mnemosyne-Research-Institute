"""Exact finite-boundary 1st-order scattering and independent gate bilinears."""
import json,numpy as np
from scipy.integrate import solve_ivp,simpson
from scipy.special import wrightomega
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
O=1/np.sqrt(27.);XR=1.4
def geo(x,k):
 a=wrightomega(.5*x-1.);r=2*(1+a);f=a/(1+a)
 return r,f,k*np.sqrt(f)/r
def act(x,k):
 a=wrightomega(.5*x-1.)
 # 2 asinh(sqrt(a)) equals 2 artanh(sqrt(f)) without loss far out.
 return 2*k*np.arcsinh(np.sqrt(a))
def rhs(x,z,E,k):
 _,_,v=geo(x,k);a,b=z
 return 1j*np.array([E*a-v*b,v*a-E*b])
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def js(E,k,X,ref):
 L=-143.-8*ref
 hu=np.array([0.,np.exp(-1j*E*L)])
 l=solve_ivp(lambda x,z:rhs(x,z,E,k),(L,XR),hu,method='DOP853',rtol=2e-11/(1+ref*50),atol=3e-13/(1+ref*50),max_step=1.,dense_output=True)
 # Deep positive band here; normalize every step while integrating from far exterior.
 turn=brentq(lambda x:geo(x,k)[2]-E,3.-2*np.log(2.),5*k/E,xtol=1e-9)
 R=(8+3*ref)*turn+10
 r,f,v=geo(R,k); vp=v*(3-r)/r**2
 p=np.sqrt((E+v)*(E-v));t=.5*np.arctanh(v/E);b=1j*E*vp/(4*p**3)
 init=np.array([np.cosh(t)+np.sinh(t)*b,np.sinh(t)+np.cosh(t)*b])
 init/=np.sqrt(abs(init[0])**2-abs(init[1])**2)
 x=R;hlog=0.;norm=np.linalg.norm(init);z=init/norm;hlog+=np.log(norm)
 order=np.argsort(-X); find=0; out=np.empty((2,len(X)),complex);la=np.zeros(len(X))
 while x>min(X.min(),XR)+1e-13:
  # On this monotone half, bound WKB-free integration step by local speed
  # and cap maximum relative change in large radius.
  d=min(.19*(3+abs(x)), 7./(E+geo(x,k)[2]))
  nx=max(min(X.min(),XR),x-d)
  if x>XR and nx<XR:nx=XR
  q=solve_ivp(lambda y,z:rhs(y,z,E,k),(x,nx),z,method='DOP853',
    rtol=2e-11/(1+ref*50),atol=3e-13/(1+ref*50),dense_output=True)
  assert q.success
  while find<len(X) and X[order[find]]>=nx-1e-12:
   j=order[find];out[:,j]=q.sol(X[j]);la[j]=hlog;find+=1
  z=q.y[:,-1];m=np.linalg.norm(z);z=z/m;hlog+=np.log(m);x=nx
  if x==XR:Rm=z.copy();im=hlog
 assert find==len(X) and l.success
 Lm=l.y[:,-1];W=det(Lm,Rm)
 # Psi horizon incident is -(unit outgoing right)/W(un-normalized);
 # right seed's arbitrary phase and huge overall scale cancel.
 U=-out*np.exp(la-im)[None,:]/W
 RL=det(Rm,np.conj(Lm[::-1]))/W
 logtp=-2*(np.log(abs(W))+im)
 flux=abs(1-abs(RL)**2-np.exp(logtp))
 u0=np.array([1,-1j])[:,None]*np.exp(-act(X,k))
 dg=np.max(np.abs(U-u0))/np.max(np.abs(u0))
 return U,dict(reflection=[float(RL.real),float(RL.imag)],refl_error=float(abs(RL+1j)),local_rel_error=float(dg),physical_flux=float(flux),log10T2=float(logtp/np.log(10)))
def grow(E,k,X,ref):
 v=np.exp(act(XR,k))*np.array([1,1j])
 Q=[]
 for end in (min(X.min(),XR),max(X.max(),XR)):
  q=solve_ivp(lambda x,z:rhs(x,z,E,k),(XR,end),v,method='DOP853',rtol=5e-12/(1+ref*20),atol=1e-12,dense_output=True)
  assert q.success
  Q.append(q)
 return np.where(X[None,:]<XR,Q[0].sol(X),Q[1].sol(X))
def pack(V,E,X,t,k,nu):
 i=(nu+1)//2
 vd=np.transpose(np.array([rhs(x,z,E,k) for x,z in zip(X,V.T)]))
 ph=np.exp(-1j*E*t)
 return V[i]*ph,(nu*vd[i]-1j*E*V[i])*ph
def bil(p,q,t,G):return 1j/2*simpson(G*(p[0].conj()*q[1]-p[1].conj()*q[0]),x=t)
def test(k,ref):
 h=.43;t=np.linspace(-h,h,241+80*ref);X=XR+t
 r,f,v=geo(X,k);gate=(1-(t/h)**2)**8/(f*r*r)
 Elist=(.012,.0012,.00012,1.2e-5,1.2e-6)
 ctl=[];V={}
 for E in Elist:
  z,d=js(E,k,X,ref);ctl.append(dict(E=E,**d));V[E]=z
 xg,wg=leggauss(10);ee=.036+.012*xg
 hh=1.5*wg*(1-xg*xg)**2/1.6 # finite positive quadrature, overall scale unimportant
 grow_sol=[grow(a,k,X,ref)for a in ee]
 signs=[];cache={}
 def inz(e):
  if e not in cache:cache[e]=js(e,k,X,ref)[0]
  return cache[e]
 z0=np.array([1.,-1j])[:,None]*np.exp(-act(X,k))
 zg=np.array([1.,1j])[:,None]*np.exp(act(X,k))
 for nu in (-1,1):
  def pu(z,e):
   a=z if nu==1 else z[:,::-1];xx=X if nu==1 else X[::-1]
   return pack(a,e,xx,t,k,nu)
  G=gate if nu==1 else gate[::-1]; vt=v if nu==1 else v[::-1]
  soft0=pu(z0,0.);grow0=pu(zg,0.)
  exact=-1j*simpson(G*vt,x=t); stat=bil(soft0,grow0,t,G)
  assert abs(stat/exact-1)<3e-13
  H=np.sum([q*np.array(pu(x,e))for q,x,e in zip(hh,grow_sol,ee)],axis=0)
  c0=bil(soft0,H,t,G)
  assert (c0/exact).real>.90
  result=[]
  for turns in (2.,6.,12.,21.):
   Y=np.linspace(0.,turns,17+8*ref);E=.006*np.exp(-Y)
   # This is the exact spectral log chart: alpha dE = dy/sqrt(turns).
   S=np.array([pu(inz(j),j) for j in E])
   vsoft=simpson(S,x=Y,axis=0)/np.sqrt(turns)
   c1=bil(vsoft,H,t,G)
   ss=bil(vsoft,vsoft,t,G)
   result.append(dict(L=turns,minE=float(E[-1]),relative_cross_real=float((c1/(np.sqrt(turns)*c0)).real),
     relative_cross_imag=float((c1/(np.sqrt(turns)*c0)).imag),soft_self=float(ss.real),
     hard_self=float(bil(H,H,t,G).real),negative_phase_full=float(ss.real+bil(H,H,t,G).real-2*abs(c1.imag))))
  signs.append(dict(ray=nu,static=[float(exact.real),float(exact.imag)],hard_cross=[float(c0.real),float(c0.imag)],log_trials=result))
 return dict(k=k,ref=ref,modes=ctl,rays=signs)
if __name__=='__main__':
 results=[]
 for k in (2,4):
  a=test(k,0);b=test(k,1)
  assert max(x['physical_flux'] for x in b['modes'])<1e-8
  assert max(x['local_rel_error'] for x in b['modes'][-1:])<5e-4
  diff=max(abs(x['local_rel_error']-y['local_rel_error']) for x,y in zip(a['modes'],b['modes']))
  assert diff<2e-5,(k,diff)
  for r in b['rays']:
   assert abs(r['log_trials'][-1]['relative_cross_real']-1)<.05,(k,r)
  results.append(dict(base=a,refined=b,local_limit_boundary_difference=diff))
 print(json.dumps(results,indent=2))
