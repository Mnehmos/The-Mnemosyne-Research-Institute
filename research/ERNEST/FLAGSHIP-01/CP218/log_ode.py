import json
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from scipy.special import wrightomega
O=1/np.sqrt(27.);X0=3-2*np.log(2.)
def geom(x,k):
 a=wrightomega(x*.5-1.);r=2*(1+a)
 w=k*np.sqrt(a/(1+a))/r;return w,w*(3-r)/r**2
def det(l,r):return l[0]*r[1]-l[1]*r[0]
def run(k,F,dref,tol):
 E=k*O*F
 fn=lambda x:geom(x,k)[0]-E
 la,ra=brentq(fn,-130,X0),brentq(fn,X0,max(50,4*k/E))
 span=ra-la; n=int(np.clip(np.ceil(span*32),901,2601))
 K=np.sort(np.unique(np.r_[np.linspace(la,ra,n),X0,0.,1.,1.4,2.,3.]))
 # Only use points inside the forbidden interval for the normalized table.
 K=K[(K>=la)&(K<=ra)]
 def one(left):
  s=-1 if left else 1
  anc=(la-(36+dref)) if left else (ra*(1.65+dref/23)+10+dref)
  v,vp=geom(anc,k);p=np.sqrt(E*E-v*v)
  th=np.arctanh(v/E)/2;A=E*vp/(4*p**3)
  a,b=(1.,1j*A) if s==1 else (-1j*A,1.)
  c,vv=np.cosh(th),np.sinh(th);u=np.array([c*a+vv*b,vv*a+c*b])
  u/=np.sqrt(abs(abs(u[0])**2-abs(u[1])**2))
  vals=np.empty((2,len(K)),complex); logs=np.empty(len(K));running=0.
  x=anc;seq=np.arange(len(K)) if left else np.arange(len(K)-1,-1,-1)
  def ode(x,z):
   a,b=z;v,_=geom(x,k);return 1j*np.array([E*a-v*b,v*a-E*b])
  ys=K[seq]; j=0
  while j<len(ys):
   # Constrain logarithmic dynamic range even across the deep barrier.
   dx=min(3.,10./max(k*O,1e-9))
   end=x-s*dx
   if (end-ys[-1])*(-s)>0:end=ys[-1]
   t=solve_ivp(ode,(x,end),u,method='DOP853',rtol=tol,atol=tol*.03,dense_output=True)
   assert t.success
   while j<len(ys) and (ys[j]-end)*(-s)<=1e-13:
    q=t.sol(ys[j]);norm=np.linalg.norm(q)
    vals[:,seq[j]]=q/norm;logs[seq[j]]=running+np.log(norm);j+=1
   u=t.y[:,-1];norm=np.linalg.norm(u);u/=norm;running+=np.log(norm);x=end
  return vals,logs
 L,l=one(True);R,r=one(False)
 W=det(L,R);wl=l+r+np.log(abs(W));pW=W/abs(W);mid=int(np.argmin(abs(K-X0)))
 tm=wl[mid];tphase=-np.conj(pW[mid])
 # Flux calculation avoids subtracting large unnormalized columns.
 rr=-det(L[:,mid],np.conj(R[::-1,mid]))/W[mid]
 rl= det(R[:,mid],np.conj(L[::-1,mid]))/W[mid]
 werr=max(np.max(abs(wl-tm)),np.max(abs(pW-pW[mid])))
 flux=max(abs(abs(rr)**2+np.exp(-2*tm)-1),abs(abs(rl)**2+np.exp(-2*tm)-1))
 rho=k*O-E;ell=(k*(1+rho)**(1/3))**(-.5)
 vals=np.stack([L*np.exp(l-tm)[None,:],R*np.exp(r-tm)[None,:]])*tphase
 AA=(vals[:,0]+vals[:,1])/np.sqrt(2);BB=(vals[:,0]-vals[:,1])/np.sqrt(2)
 gate=(K>=0.)&(K<=3.)
 amp=max(np.abs(vals[:,:,gate]).ravel()) if np.any(gate) else 0.
 v,vp=geom(K,k); t=(K-la)*(ra-K);m=t>1e-9
 Q=(v[m]-E)/t[m]
 # Numerical derivative ratio and exact action in an interior interval.
 J=(K>=la+.13*span)&(K<=ra-.13*span)
 kap=np.sqrt(np.maximum(0,v*v-E*E))
 margin=.36-.8*max(E*abs(vp[J])/kap[J]**3)
 p,c=np.flatnonzero(J)[[0,-1]]
 vfun=lambda x:geom(x,k)[0]
 kfun=lambda x:np.sqrt(max(0.,(vfun(x)-E)*(vfun(x)+E)))
 I=quad(kfun,K[p],K[c],epsabs=1e-8)[0]
 # Compute pointwise action envelopes in log space to avoid loss of tiny numbers.
 # Work on each normalized column without ever forming a vanishing T.
 testidx=np.unique(np.linspace(p,c,33,dtype=int));over=0.;offset=[]
 for n0,B0 in enumerate((L,R)):
  logscale=(l,r)[n0]-tm
  for z in [(B0[0]+B0[1])/np.sqrt(2),(B0[0]-B0[1])/np.sqrt(2)]:
   A=np.log(np.maximum(abs(z),1e-300))+logscale
   for ix in testidx:
    a=quad(kfun,K[p],K[ix],epsabs=1e-8)[0];b=quad(kfun,K[ix],K[c],epsabs=1e-8)[0]
    over=max(over,A[ix]-np.logaddexp(A[p]-.8*a,A[c]-.8*b))
    if 1<=K[ix]<=2:offset.append(A[ix])
 # Stable scalar summaries at fixed gate; the left-turn dominated wave is never replaced by zero.
 ix=int(np.argmin(abs(K-1.4)))
 amag=np.maximum(np.max(abs(L[:,ix])),1e-300)
 lg=float(max(l[ix]+np.log(amag),r[ix]+np.log(max(np.max(abs(R[:,ix])),1e-300)))-tm)
 assert werr<1e-6 and flux<1e-8 and (margin<=0 or over<1e-7), (k,F,werr,flux,margin,over)
 return dict(k=k,f=F,E=E,turns=[la,ra],W_logerr=float(werr),flux=float(flux),log10Tp=float(-2*tm/np.log(10)),log_gate_amp=lg,gate_amp=float(amp),qlo=float(Q.min()/k),qhi=float(Q.max()/k),scaled_edge=max(float(np.max(abs(AA))/np.sqrt(k*ell)),float(np.max(abs(BB))*np.sqrt(k*ell))),margin=float(margin),action=I,log_overshoot=float(over))
if __name__=='__main__':
 a=[]
 for k in (64,160,320):
  for f in (.68,.21,.025,.003):
   g=run(k,f,0.,1e-9);h=run(k,f,7.,5e-12)
   d=max(abs(g['log_gate_amp']-h['log_gate_amp']),abs(g['log10Tp']-h['log10Tp']))
   assert d<.006,(k,f,d,g,h)
   a.append(dict(coarse=g,fine=h,refinement=d))
 print(json.dumps(a,indent=2))
