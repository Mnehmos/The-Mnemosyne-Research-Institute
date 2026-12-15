import math
from pathlib import Path
import json
import numpy as np
from scipy.special import spherical_jn,spherical_yn
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import leggauss
def bump(x):
 z=1-(np.asarray(x)-2)**2
 return np.exp(1-1/np.maximum(1e-9,z))*(z>0)
def free(k,e,x,j=True):
 e=np.array(e);p=np.abs(e);z=p*x
 f=spherical_jn if j else spherical_yn
 return np.array([z*f(k-1,z),np.sign(e)*z*f(k,z)])
def solution(k,e,kind,eps,x,tol):
 p=abs(e);c=math.prod(range(1,2*k,2))
 def delta(x):return eps*float(bump(x))*((k/x) if kind=='metric' else 1.)
 def fun(x,U):
  v=k/x; u=0.
  if kind=='metric':v+=delta(x)
  else:u=delta(x)
  G,B=U
  return (v*G-(e-u)*B,(e-u)*G-v*B)
 y0=free(k,e,1.)/p**k
 sol=solve_ivp(fun,(1.,3.),y0,dense_output=True,rtol=tol,atol=tol*.03,max_step=.16 if tol>1e-9 else .084,method='DOP853')
 # Exterior matching with rescaled columns; protects 2^-30, k=4 from loss of dynamic range.
 U=sol.sol(3.)
 M=np.array([free(k,e,3.)/p**k,free(k,e,3.,False)*p**k]).T
 aa,bb=np.linalg.solve(M,U)
 f=1/(np.sqrt(np.pi)*np.hypot(aa,bb*p**(2*k)))
 check=np.max(abs(M@np.array([aa,bb])-U))
 return sol.sol(x)*f*p**k,float(aa),float(bb),float(check)
def zero(k,kind,amp,x,tol):
 def f(x,y):
  b=amp*float(bump(x)); v=k/x;u=0.
  if kind=='metric':v*=1+b
  else:u=b
  a,c=y
  return [v*a+u*c,-u*a-v*c]
 sol=solve_ivp(f,(1,3),[1.,0.],method='DOP853',dense_output=True,max_step=.08,rtol=tol,atol=tol*.02)
 a=sol.sol(3)[0]/3**k
 return a,sol.sol(x)
def quad(a,b,n,pan):
 z,w=leggauss(n); r=np.linspace(a,b,pan+1); u,v=r[:-1],r[1:]
 return (((u+v)[:,None]+(v-u)[:,None]*z)/2).ravel(),((v-u)[:,None]*w/2).ravel()
def run(k,kind,amp,tag):
 j={'coarse':(7,10,7,13,2e-8),'mid':(9,14,9,19,4e-10),'fine':(11,20,11,27,2e-12)}[tag]
 nx,px,nq,pq,tol=j; x,w=quad(1,3,nx,px); X=np.r_[1.,x,3.]; a=.25
 p=2.**(-np.arange(8.,31.,2.)); qlow=min(p)*1e-6
 z,W=quad(np.log(qlow),np.log(a),nq,pq); q=np.exp(z)
 I=free(k,q[:,None],X[None,:])/np.sqrt(np.pi)
 b=np.exp(1-1/(1-(x-2)**2))
 d=amp*b*(k/x if kind=='metric' else 1.)
 g=I[:,:,1:-1]; A0,Z=zero(k,kind,amp,X,tol)
 # Match zero regular solution G / p^k to flat irregular/regular asymptotics.
 d_fac=math.prod(range(1,2*k,2))
 U0=Z/(A0*d_fac*np.sqrt(np.pi))
 C0=float(np.sum(w*d*U0[0,1:-1]*x**k/(d_fac*np.sqrt(np.pi)))) if kind=='identity' else 0.
 vals=[]
 for e in p:
  U,alpha,beta,err=solution(k,-e,kind,amp,X,tol)
  G,B=U[:,1:-1]
  if kind=='metric':M=(g[0]*B[None,:]+g[1]*G[None,:])@(w*d)
  else:M=(g[0]*G[None,:]+g[1]*B[None,:])@(w*d)
  wr=(U[0,-1]*I[1,:,-1]-U[1,-1]*I[0,:,-1])-(U[0,0]*I[1,:,0]-U[1,0]*I[0,:,0])
  alt=wr-(q+e)*((g[0]*G[None,:]+g[1]*B[None,:])@w)
  scale=max(abs(M).max(),float(np.max(abs(alt))),1e-299)
  cross=float(np.max(abs(M-alt))/scale) if amp else float(np.max(abs(M-alt)/e**k))
  weight=(M/(e+q)/e**k)**2
  dual2=float(W@weight)
  N2=float(W@(weight*q))
  vals.append(dict(p=e,dual2=dual2,unweighted2=N2,crosscheck_rel=cross,match_residual=err,matchA=alpha,matchB=beta,
        zero_profile_rel=float(np.linalg.norm(U/e**k-U0)/np.linalg.norm(U0))))
 slopes=(vals[-1]['dual2']-vals[-3]['dual2'])/math.log(vals[-3]['p']/vals[-1]['p'])
 return dict(k=k,kind=kind,amp=amp,refine=tag,analytic_log_slope=C0*C0 if k==1 else 0.,zeroA=A0,rows=vals,tail_log_slope=slopes)
def main():
 rows=[]
 for k in (1,2,4):
  for V in ('metric','identity'):
   for j in ('coarse','mid','fine'):
    r=run(k,V,.23,j);rows.append(r)
    print(k,V,j,r['rows'][0]['dual2'],r['rows'][-1]['dual2'],r['tail_log_slope'],r['analytic_log_slope'],max(q['crosscheck_rel'] for q in r['rows']),flush=True)
  rows.append(run(k,'metric',0.,'fine'))
 s={(r['k'],r['kind'],r['refine']):r for r in rows if r['amp']}
 fine=[r for r in rows if r['amp'] and r['refine']=='fine']
 refine=max(abs(r['rows'][-1]['dual2']/s[r['k'],r['kind'],'mid']['rows'][-1]['dual2']-1) for r in fine)
 proof=s[1,'identity','fine']
 sr=proof['tail_log_slope']/proof['analytic_log_slope']
 cross=max(q['crosscheck_rel'] for r in fine for q in r['rows'])
 Z=[r for r in rows if not r['amp']]
 assert all(q['dual2']==0 for r in Z for q in r['rows'])
 assert refine<1e-4 and abs(sr-1)<2e-4 and cross<1e-4
 for r in fine:
  if r['k']!=1 or r['kind']!='identity':
   assert abs(r['rows'][-1]['dual2']/r['rows'][-2]['dual2']-1)<.0002
 out={'refinement_tail_relative':refine,'crosscheck_max':cross,'log_slope_over_exact':sr,'rows':rows}
 Path('results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
 print({k:v for k,v in out.items() if k!='rows'},flush=True)
if __name__=='__main__':main()
