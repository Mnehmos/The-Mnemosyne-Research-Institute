"""Exact two-component channel matching in Schwarzschild, M=1."""
import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import lambertw,expit
x0=3-2*np.log(2.)
Om=1/np.sqrt(27.)
def g(x,k):
 u=float(lambertw(np.exp(.5*x-1)).real)
 # r=2*(1+u), f=u/(1+u); stable near horizon
 w=k*np.sqrt(u/(1+u))/(2*(1+u))
 return w
def wp(x,k):
 u=float(lambertw(np.exp(.5*x-1)).real); r=2*(1+u)
 return g(x,k)*(3-r)/(r*r)
def spin(y):
 return np.conjugate(y[::-1,...])
def J(y):
 return np.abs(y[0])**2-np.abs(y[1])**2
def run(k,e,edges,tol):
 E=k*Om+e
 l,r=edges
 B=[]
 span=np.sqrt(27./k)
 def rhs(x,z):
  v=g(x,k)
  return 1j*np.array([E*z[0]-v*z[1],v*z[0]-E*z[1]])
 for q,sign in [(l,-1),(r,1)]:
  assert g(q,k)<E
  theta=.5*np.arctanh(g(q,k)/E)
  c=np.cosh(theta);s=np.sinh(theta)
  p0=np.sqrt(E*E-g(q,k)**2)
  A=E*wp(q,k)/(4*p0**3)
  lead=np.array([1,1j*A] if sign==1 else [-1j*A,1]); seed=np.array([[c,s],[s,c]])@lead
  seed/=np.sqrt(abs(J(seed)))
  sol=solve_ivp(rhs,(q,x0),seed,method='DOP853',rtol=tol,atol=tol*.03,
    max_step=1.3/E)
  assert sol.success
  B.append(sol.y[:,-1])
 L,R=B
 # Incidence from either side. Rows express matching T_R L_-=R_-+R_R R_+, and conversely.
 tr,rr=np.linalg.solve(np.stack([L,-R],axis=1),spin(R))
 tl,rl=np.linalg.solve(np.stack([R,-L],axis=1),spin(L))
 # Local scaled system avoids loss of cancellation when the two components align.
 X=np.linspace(-3.,3.,81)
 def rhs_uv(X,z):
  v=g(x0+span*X,k)
  return 1j*np.array([np.sqrt(27.)/k*(E+v)*z[1],np.sqrt(27.)*(E-v)*z[0]])
 def profile(y):
  z=np.array([(y[0]+y[1])/np.sqrt(2)/k**.25,(y[0]-y[1])/np.sqrt(2)*k**.25])
  a=solve_ivp(rhs_uv,(0,-3),z,method='DOP853',t_eval=X[:41][::-1],rtol=tol,atol=tol*.03)
  b=solve_ivp(rhs_uv,(0,3),z,method='DOP853',t_eval=X[40:],rtol=tol,atol=tol*.03)
  Y=np.c_[a.y[:,::-1],b.y[:,1:]]
  d=np.stack([rhs_uv(x,Y[:,j]) for j,x in enumerate(X)],axis=1)
  ab=(k**.25*Y[0]+np.array([[1.],[-1.]])*k**(-.25)*Y[1])/np.sqrt(2)
  dab=(k**.25*d[0]+np.array([[1.],[-1.]])*k**(-.25)*d[1])/(np.sqrt(2)*span)
  return [float(np.max(abs(ab))/k**.25),float(np.max(abs(dab))/k**.75),float(np.max(abs(J(ab)-J(y))))]
 y=[profile(tr*L),profile(tl*R)]
 norm=max(abs(J(L)+1),abs(J(R)-1),abs(abs(tr)**2+abs(rr)**2-1),abs(abs(tl)**2+abs(rl)**2-1),abs(abs(tr)**2-abs(tl)**2),max(row[2] for row in y))
 return dict(T=float(abs(tr)**2),control=float(expit(np.pi*2*np.sqrt(27.)*e)),flux_error=float(norm),scaled_envelopes=y)
def main():
 out=[]
 for k in (16,32,64,128):
  for e in (-.12,-.055,0.,.055,.12):
   a=run(k,e,(-28.,29.),2e-9);b=run(k,e,(-38.,45.),2e-11)
   err=abs(a['T']-b['T'])
   assert b['flux_error']<5e-7 and err<6e-5, (k,e,a,b,err)
   out.append(dict(k=k,e=e,edge_and_step_shift=float(err),**b))
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
