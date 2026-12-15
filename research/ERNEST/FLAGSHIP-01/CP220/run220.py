from radial import *
from scipy.integrate import quad
from scipy.special import logsumexp
def xis(r):return r+2*np.log(r*.5-1)
def dxds(s,k):
 z=s/k
 if z<1e-4:return (4./z+(5./3.)*z)/k
 return (np.sinh(z)+2./np.tanh(z/2))/k
def anchor(k):
 z=1./k;a=np.sinh(z/2)**2
 xk=2*(1+a)+2*np.log(a)
 # Near-horizon first moment, and the tail convolution for the growing entry.
 first=quad(lambda s: s*dxds(s,k),0.,1.,epsabs=1e-12)[0]
 q=quad(lambda s:np.exp(1.-s)*dxds(s,k),1.,120.,epsabs=1e-12)[0]
 q0=quad(lambda s:np.exp(1.-s)*dxds(s,k),1.,70.,epsabs=1e-11)[0]
 assert abs(q-q0)<1e-8,(k,d,irr,max(q["physical_flux"] for q in R))
 out=[]
 for E in (0.,.002,.01,.03):
  def eval(tol,edge):
   ya=xk-edge
   z0=np.array([0.,np.exp(-1j*E*(ya-xk))])
   rr=solve_ivp(lambda x,u:rhs(x,u,E,k),(ya,xk),z0,rtol=tol,atol=.05*tol,method='DOP853',max_step=.8)
   assert rr.success
   j=rr.y[:,-1];g=.5*(j[0]-1j*j[1])
   gp=-.5j*np.e
   return float(abs(g)),float(abs(g-gp)),float(abs(abs(j[0])**2-abs(j[1])**2+1))
  a=eval(1e-10,104.);b=eval(1.2e-13,144.)
  assert b[0]>1.2 and abs(a[0]-b[0])<2e-9 and b[2]<1e-9
  out.append(dict(E=E,projection=b[0],deviation=b[1],error=b[2],refinement=max(abs(np.array(a)-b))))
 return dict(k=k,xk=xk,first_moment=first,tail_convolution=q,projection=out)
def moments(a):
 Y=np.log([r['E'] for r in a])
 score={}
 for tag in ('left','right'):
  J=np.array([np.max(np.r_[r['log_'+tag],r['log_'+tag+'_dx']]) for r in a])
  # Nonnegative trapezoidal contributions to integral of amplitude^2 dE/E.
  logq=np.log(-np.diff(Y)/2)+np.logaddexp(2*J[1:],2*J[:-1])
  score[tag]=dict(log_shells=logq.tolist(),total_log=float(logsumexp(logq)),
    ratio_first_last=float(np.exp(logq[-1]-logq[0])),missing_last_shell_fraction=float(np.exp(logq[-1]-logsumexp(logq))))
 return score
def sector(k):
 X=np.linspace(.95,1.85,41);E=np.array([.016,.005,.0016,.0005,1.6e-4,5e-5,1.6e-5,5e-6,1.6e-6])
 L=[modes(e,k,X,0)for e in E];R=[modes(e,k,X,1)for e in E]
 d=max(abs(a['log10T2']-b['log10T2']) for a,b in zip(L,R))
 irr=max(max(abs(np.array(a['log_right'])-b['log_right'])) for a,b in zip(L,R))
 m=moments(R)
 assert d<1e-5 and irr<1e-5 and max(q['physical_flux']for q in R)<1e-8,(k,d,irr,max(q["physical_flux"] for q in R))
 assert m['right']['ratio_first_last']<1e-12 and m['left']['ratio_first_last']>.4
 return dict(k=k,coarse=L,fine=R,relative_refinement_log10_T2=d,relative_refinement_log_right=irr,moments=m)
if __name__=='__main__':
 print(json.dumps(dict(anchors=[anchor(k)for k in (2,4,16,64,256,1024,4096,16384)],sectors=[sector(k)for k in (2,4,8,16)]),indent=2))
