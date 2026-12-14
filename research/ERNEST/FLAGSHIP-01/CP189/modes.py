"""Finite-frequency massless radial controls; no proof by sampling."""
import json,math
import numpy as np
from scipy.integrate import solve_ivp
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
def star(pc):
 def rhs(s,y):
  p,h=y
  return [-s*(1+2*p)*(h+p)/(1-2*s*s*h),(1+p-3*h)/s]
 def surf(s,y):return y[0]
 surf.terminal=True
 s0=1e-6;q=(1+4*pc)/3
 sol=solve_ivp(rhs,(s0,2),(pc-.5*(1+2*pc)*q*s0*s0,(1+pc)/3),events=surf,
  dense_output=True,method='DOP853',rtol=1e-12,atol=1e-13,max_step=.02)
 s=sol.t[-1];h=sol.y[1,-1];C=2*s*s*h;R=18;M=C*R/2
 a0=np.sqrt((1-C)/(1+2*pc))
 def metric(r):
  if r>=R:
   u=M/r;F=1-2*u;al=math.sqrt(F);D=1-3*u
  else:
   z=s*r/R;p,h=sol.sol(max(s0,z));u=z*z*h;F=1-2*u;D=1-3*u-z*z*p;al=math.sqrt((1-C)/(1+2*p))
  return al,math.sqrt(F),D
 return metric,C,a0
def evolve(pc,k,r,w,far=8.,tol=2e-10):
 metric,C,a0=star(pc)
 r0=min(1e-5,1e-4*a0/w);theta0=math.pi/2-w*r0/(a0*(2*k+1))
 def fun(r,v):
  alpha,rootF,_=metric(r); th=v[0];ang=k*alpha/r
  return ((-w+ang*math.sin(2*th))/(alpha*rootF),-ang*math.cos(2*th)/(alpha*rootF))
 # Separate the material surface; step length follows continuum, not a fixed box radius.
 final=max(23.,far*(k+1)/w);bounds=sorted(set([r0,r,18.,final]))
 A=np.array([theta0,0.]);at=None
 for a,b in zip(bounds,bounds[1:]):
  sol=solve_ivp(fun,(a,b),A,method='DOP853',rtol=tol,atol=tol*.125,max_step=min(b-a,.35/w))
  assert sol.success,(pc,k,w,sol.message)
  A=sol.y[:,-1]
  if b==r:at=A.copy()
 assert at is not None
 al,rootF,D=metric(final);V=al/final;W=D/rootF
 U=k*(k+W)*V*V;q2=w*w-U
 assert q2>0
 g0,h0=math.cos(A[0]),math.sin(A[0]);der=-k*V*g0+w*h0
 den=math.sqrt(der*der+q2*g0*g0)
 amp=math.exp(at[1]-A[1])*w/(math.sqrt(math.pi)*den)
 al,rootF,D=metric(r);vv=al/r; gg=amp*math.cos(at[0]);hh=amp*math.sin(at[0])
 vl=k*vv
 fac=math.sqrt(q2)/w
 return dict(pc=pc,ell=k,r=r,w=w,w_over_kV=w/vl,probe_V=vv,compactness=C,cut_radius=final,
             upper_norm_factor=1.,lower_norm_factor=fac,g_norm_upper=gg,h_norm_upper=hh,
             derivative_over_w_upper=hh-vl/w*gg,abs_legdiff_upper=abs(hh-gg),average_leg_over_w13=abs((hh+gg)/2)/((1+w)**(1/3)))
def task(q):return evolve(*q)
def main():
 tasks=[]
 for pc in (.14,.32):
  metric,_,_=star(pc)
  for r in (4.,12.):
   a=metric(r)[0];V=a/r
   for k in (1,2,8,32,128):
    for f in (.62,.90,1.,1.10,1.70):
     tasks.append((pc,k,r,k*V*f))
  for k in (1,2,6):
   for w in (.05,.01,.002):
    tasks.append((pc,k,4.,w))
 with ProcessPoolExecutor(max_workers=6) as ex:
  base=list(ex.map(task,tasks))
 checks=[]
 for row in base:
  if (row['ell']==32 and abs(row['w_over_kV']-1)<.0001) or (row['ell']==1 and row['w']==.002):
   opts=evolve(row['pc'],row['ell'],row['r'],row['w'],16.,5e-12)
   def bound(d,field):
    a,b=d[field],d[field]*d['lower_norm_factor']
    return min(a,b),max(a,b)
   for field in ('g_norm_upper','h_norm_upper'):
    x,y=bound(row,field);u,v=bound(opts,field)
    # Analytic exterior norm envelope with floating ODE values, not an interval ODE proof.
    assert max(x,u)<=min(y,v)+2e-6,(row,opts,field)
   checks.append(opts)
 out={'finite_rows':base,'duplicate_checks':checks}
 Path('mode_result.json').write_text(json.dumps(out,indent=2)+'\n')
 for p in (.14,.32):
  x=[r for r in base if r['pc']==p];print(p,'N',len(x),'max |d|',max(y['abs_legdiff_upper'] for y in x),'max |gprime/w|',max(abs(y['derivative_over_w_upper']) for y in x),'max cutoff-bracket gap',max(1-y['lower_norm_factor'] for y in x),'thin',[(y['ell'],y['r'],y['g_norm_upper'],y['h_norm_upper']) for y in x if y['w_over_kV']==1])
 print('tail refinement checks',len(checks))
if __name__=='__main__':main()
