import json, sys
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import spherical_jn
from scipy.integrate import solve_ivp
from pathlib import Path
pi=np.pi
def quad(edges,n):
 a,w=leggauss(n); u,v=np.asarray(edges[:-1]),np.asarray(edges[1:])
 x=((v+u)[:,None]+(v-u)[:,None]*a)/2
 return x.ravel(),((v-u)[:,None]*w/2).ravel()
def bump(y):
 a=np.ones_like(y,float)-np.asarray(y)**2;o=np.zeros_like(a); i=a>0
 o[i]=np.exp(1-1/a[i]);return o
def waves(k,Es,x):
 q=np.abs(Es[:,None])*x
 return q*spherical_jn(k-1,q)/np.sqrt(pi), np.sign(Es[:,None])*q*spherical_jn(k,q)/np.sqrt(pi)
def run(k,lim,n,space,step,eps,quiet=False):
 T=3.; peak=.9
 # Exact input support breakpoints included in spectral quadrature.
 e,w=quad(np.unique(np.r_[np.linspace(0,lim,2*lim+1),.65,1.75]),n)
 E=np.r_[-e[::-1],e]; W=np.r_[w[::-1],w]
 x,wx=quad(np.linspace(1,3,space+1),10)
 f0=np.sqrt(W)*bump((E-1.20)/.55)*np.exp(1j*E*1.1); fn=np.linalg.norm(f0)
 f0=f0/fn
 X0,X1=waves(k,E,x); X0=X0*np.sqrt(W[:,None]); X1=X1*np.sqrt(W[:,None]); qx=wx*bump(x-2)*k/x
 B=(X0*qx)@X1.T+(X1*qx)@X0.T
 p=2.**(-np.arange(4.,15.)); special=np.r_[p,-p,E[B.shape[0]//4],E[3*B.shape[0]//4]]
 Y0,Y1=waves(k,special,x); C=(Y0*qx)@X1.T+(Y1*qx)@X0.T
 def env(t):return eps*bump((t-T/2)/(T/2))*np.cos(peak*(t-T/2))
 def core(t,a):
  s=np.exp(-1j*E*t)*a; b=env(t)
  return -1j*b*np.exp(1j*E*t)*(B@s), -1j*b*np.exp(1j*special*t)*(C@s)
 def rhs(t,a):
  x,y=core(t,a[:len(E)]); _,z=core(t,f0)
  return np.r_[x,y,z]
 a0=np.r_[f0,np.zeros(2*len(special),complex)]
 a=solve_ivp(rhs,[0,T],a0,method='DOP853',rtol=step,atol=step*1e-2,max_step=.10 if lim<20 else .058).y[:,-1]
 f,b,born=np.split(a,[len(E),len(E)+len(special)])
 dev=np.linalg.norm(f)**2-1
 b1,b2=b[:len(p)],b[len(p):2*len(p)]
 slopes=lambda a:np.diff(np.log2(abs(a)))/np.diff(np.log2(p)) if np.all(a!=0) else []
 id0=np.argmin(abs(E-special[-2]));id1=np.argmin(abs(E-special[-1]))
 residual=max(abs(b[-2]-(f-f0)[id0]/np.sqrt(W[id0])),abs(b[-1]-(f-f0)[id1]/np.sqrt(W[id1])))
 def zz(q):return np.c_[q.real,q.imag].tolist()
 # high and negative sectors bounded by probability conservation, not Killing-energy conservation.
 out=dict(k=k,emax=lim,n=n,space=space,rtol=step,eps=eps,p=p.tolist(),coef_plus=zz(b1/p**k),coef_minus=zz(b2/p**k),odd_coef=zz((b1-b2)/p**(k+1)),
  slopes_plus=list(slopes(b1)),slopes_minus=list(slopes(b2)),slopes_odd=list(slopes(b1-b2)),
  BORN_rel=float(np.linalg.norm(b[:2*len(p)]-born[:2*len(p)])/max(np.linalg.norm(born[:2*len(p)]),1e-300)),
  norm_err=float(dev),input_H=float(np.dot(abs(E),abs(f0)**2)),output_H=float(np.dot(abs(E),abs(f)**2)),
  negativity_branch_prob=float(np.dot(abs(f[E<0]),abs(f[E<0]))),projection_control=float(residual),B_self=float(np.max(abs(B-B.T))),
  delta_norm=float(np.linalg.norm(f-f0)),static_ratio_control_max=float(np.max(np.abs(np.sqrt((1+.21*bump(x-2))**2)/(x*(1+.21*bump(x-2)))-1/x))))
 if not quiet:
  print(k,lim,eps,out['slopes_plus'][-1:],out['slopes_minus'][-1:],out['slopes_odd'][-1:],out['coef_plus'][-1],out['norm_err'],out['BORN_rel'],flush=True)
 return out
def main():
 rows=[]
 for k in (1,2,4):
  for lim,n,m,tol in [(10,4,10,2e-7),(16,5,14,5e-9),(22,6,18,1e-10)]:
   rows.append(run(k,lim,n,m,tol,.27))
  rows.append(run(k,16,5,14,5e-9,.0135))
  rows.append(run(k,10,4,10,2e-7,0.))
 def summary(rows):
  def cv(a):return complex(*a)
  fine=[r for r in rows if r['emax']==22]
  co=[r for r in rows if r['emax']==16 and r['eps']==.27]
  od=[(abs(cv(r['coef_plus'][-1])-cv(s['coef_plus'][-1]))/abs(cv(r['coef_plus'][-1])),abs(cv(r['odd_coef'][-1])-cv(s['odd_coef'][-1]))/abs(cv(r['odd_coef'][-1]))) for r,s in zip(fine,co)]
  return dict(refine_rel_per_k=od,max_norm_err=max(abs(r['norm_err']) for r in rows),max_projection_err=max(r['projection_control'] for r in rows),controls_zero=all(r['delta_norm']==0 for r in rows if r['eps']==0))
 S=summary(rows)
 assert S["controls_zero"] and S["max_norm_err"]<1e-7 and S["max_projection_err"]<1e-7
 for r in rows:
  if r['eps']:
   assert abs(r['slopes_plus'][-1]-r['k'])<.003 and abs(r['slopes_minus'][-1]-r['k'])<.003 and abs(r['slopes_odd'][-1]-(r['k']+1))<.003
 Path('results.json').write_text(json.dumps(dict(summary=S,rows=rows),indent=2,allow_nan=False)+'\n')
 print(S,flush=True)
if __name__=='__main__':main()
