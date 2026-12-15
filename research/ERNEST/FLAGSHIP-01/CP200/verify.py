"""CP200: convergence checks and independent time-domain quadrature."""
import json,numpy as np
from scipy.linalg import toeplitz,eigh
from scipy.special import roots_legendre,erf
from scipy.integrate import quad

def rule(n,lo,hi):
 x,w=roots_legendre(n)
 return lo+(x+1)*(hi-lo)/2,w*(hi-lo)/2
def sharp(D,N):
 h=D/N;d=np.arange(1,N,dtype=float)
 def f(a):
  v=np.zeros_like(a);k=a>0;v[k]=a[k]*np.log(a[k]);return v
 cauchy=2*(f(d+1)+f(d-1)-2*f(d))
 x1,w1=rule(32,-1,0);x2,w2=rule(32,0,1)
 x,w=np.r_[x1,x2],np.r_[w1,w2]
 X=h*(d[:,None]+x[None,:])
 R=1/np.tanh(X/2)-2/X
 K=toeplitz(np.r_[0.,cauchy+h*(R@((1-abs(x))*w))])
 return np.tril(K,-1)-np.triu(K,1)
def smooth(a,b,N,order=6):
 # Scaled coordinates with sigma=1; multiply physical u by sigma.
 x0,x1=np.log(a),np.log(b);D=x1-x0;h=D/N
 c=x0+h*(np.arange(N)+.5);ds,ws=rule(order,-h/2,h/2);ws/=h
 diff=np.zeros((N,N)); comp=np.zeros((N,N))
 for r,sr in zip(ds,ws):
  X=(c+r)[:,None]
  for t,st in zip(ds,ws):
   Y=(c+t)[None,:];z=X-Y;du=np.exp(X)-np.exp(Y);g=2*du**2
   v=np.divide(np.expm1(-g),np.tanh(z/2),out=np.zeros_like(z),where=z!=0)
   diff+=h*sr*st*v
   comp+=h*sr*st*np.tanh(z/4)*np.exp(-g)
 M=np.eye(N)*.5-1j*(sharp(D,N)+(diff-diff.T)/2)/(4*np.pi)
 R=-1j*(comp-comp.T)/(8*np.pi)
 return M,R
def direct(sigma=.45):
 E0=1.5+.25*4.5
 def mode(s,c):
  v=np.sinc(s/np.pi);d=(s*np.cos(s)-np.sin(s))/(s*s) if s else 0.
  phase=np.exp(-2j*c*s)
  return phase*v,phase*(2*c*v+1j*d)
 def j(s,phase):
  U,A=mode(s,1.5);V,B=mode(s,4.5)
  return float(np.real(np.conj(U+phase*V)*(A+phase*B))/(2*np.pi*E0))
 a,w=rule(100,1,2);b,q=rule(100,4,5)
 d=b[None,:]-a[:,None]
 off=np.sum(w[:,None]*q[None,:]*(a[:,None]+b[None,:])/d*np.exp(-2*sigma**2*d*d))
 exact=.5-off/(4*np.pi*E0)
 vals=[]
 for cut in [25,100,500]:
  vals.append(.5+sum(quad(lambda s:(j(-s,.5j)-j(s,.5j))*.5*erf(s/(np.sqrt(2)*sigma)),i,i+1,epsabs=1e-12)[0] for i in range(cut)))
 assert abs(vals[-1]-exact)<1e-6 and exact<.5
 return dict(sigma=sigma,exact=exact,cut=[25,100,500],time=vals)
def main():
 rows=[]
 for a,b in [(1,4),(.3,4),(.1,4),(.03,4),(np.exp(-4),1),(np.exp(-8),1),(np.exp(-12),1),(np.exp(-14),1),(np.exp(-20),1),(np.exp(-8),2),(np.exp(-8),4),(np.exp(-8),8)]:
  vals=[]
  for n in [64,128,256]:
   M,R=smooth(a,b,n)
   e=float(eigh(M,subset_by_index=[0,0],check_finite=False)[0][0])
   q=float(eigh(M-R,subset_by_index=[0,0],check_finite=False)[0][0])
   assert q>=-2e-8,(a,b,n,q)
   assert e>=-1/(32*np.pi*a*a)-1e-10
   vals.append(e)
  assert np.all(np.diff(vals)<=3e-8),(a,b,vals)
  rows.append(dict(a=float(a),b=b,ratios=vals,schur=-1/(32*np.pi*a*a),base=.5+np.log(a)/(2*np.pi**2),positive_comparator=q))
 assert rows[7]['ratios'][-1]<-1/30
 print(json.dumps(dict(rows=rows,sign_check=direct()),indent=2))
if __name__=='__main__':main()
