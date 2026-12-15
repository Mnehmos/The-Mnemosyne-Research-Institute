"""CP238: co-design stress and the constraint, following the moving compact sphere."""
from pathlib import Path
import json,sys,numpy as np
from scipy.integrate import solve_ivp,simpson
from scipy.interpolate import CubicSpline
from scipy.linalg import svd
from scipy.optimize import brentq
from cp236 import block,spec,derv,bq,basis,comp,G
from optimize import base_env,positive_fixed,M
from coupled import energy_audit
from evolve import follow

def anchor(c,geo,k,L):
 x=np.linspace(.001,L,int(np.ceil(L/.008))+1)
 R,V=geo.sol(x); i=int(np.argmin(V))
 if i in (0,len(x)-1):return dict(accept=False,why='minimum at domain edge',s=float(x[i]),F=float(V[i]**2))
 def D(s):
  R,V=geo.sol(s)
  b,q=bq(*derv(k,L,c,[s]))[:,0]
  return (1-V*V)/(2*R)+8*np.pi*G*(b-q/R)/R
 lo=x[max(i-2,0)];hi=x[min(i+2,len(x)-1)]
 if D(lo)*D(hi)>=0:return dict(accept=False,why='minimum not resolved',s=float(x[i]),F=float(V[i]**2))
 s=brentq(D,lo,hi);r,v=geo.sol(s)
 b,q=bq(*derv(k,L,c,[s]))[:,0]; rho,pr,tau,_=comp(r,b,q)
 Lambda=8*np.pi*G*q/(r*(1-v*v))
 x1=np.linspace(max(.15,s-1.15),s+1.35,751)
 r1=geo.sol(x1)[0]
 rho1=comp(r1,*bq(*derv(k,L,c,x1)))[:,0]
 slope=-4*np.pi*G*r*tau
 assert abs(slope+(1-v*v)*(1-Lambda)/r)<5e-8
 return dict(accept=True,F=float(v*v),s=float(s),R=float(r),V=float(v),Lambda=float(Lambda),rho=float(rho),tau=float(tau),
             local_min_rho=float(np.min(rho1)),negative_region_fraction=float(np.mean(rho1<0)),initial_dD=float(slope))
def eig(c,geo,k,L,aux,cut):
 s,w,A,B=aux
 U,e,V=svd(block(s,w,k,A,B,geo.sol(s)[0]),full_matrices=False,check_finite=False)
 # positive eigenspace embeds energy-whitened control directions as columns
 U,e,V=U[:,::-1],e[::-1],V.T[:,::-1]
 idx=(e>=.34)&(e<=cut)
 Z=np.r_[U[:,idx],V[:,idx]]/np.sqrt(2*M*e[idx])
 coef=(np.r_[U[:,idx],V[:,idx]].T@c)*np.sqrt(M*e[idx]/2)
 return Z,coef,e[idx]
def gradients(c,geo,k,L,s0,Z):
 x=np.linspace(1e-4,s0,max(501,int(np.ceil(s0/.004))))
 rr,vv=geo.sol(x)
 a,b,ap,bp=derv(k,L,c,x); b=-1j*b;bp=-1j*bp
 B,Q=bq(a,1j*b,ap,1j*bp)
 P,T,DP,DT=basis(x,k,L,True)
 eu,ev=np.split(Z,2,axis=0)
 P,T,DP,DT=P@eu,T@ev,DP@eu,DT@ev
 # g satisfying delta B=Re(g dot delta z), split into real and imaginary coordinates.
 dB=2*(-P*bp.conj()[:,None]-DT*a.conj()[:,None]+T*ap.conj()[:,None]+DP*b.conj()[:,None])
 dQ=4*(P*b.conj()[:,None]+T*a.conj()[:,None])
 unfold=lambda q:np.c_[q.real,-q.imag]
 dB,dQ=unfold(dB),unfold(dQ)
 j21=(-1+vv*vv)/(2*rr*rr)-8*np.pi*G*B/rr**2+16*np.pi*G*Q/rr**3
 j22=-vv/rr
 j1=CubicSpline(x,j21);j2=CubicSpline(x,j22)
 def adj(s,val):
  a,b=np.reshape(val,(2,2))
  return np.r_[-j1(s)*b,-a-j2(s)*b]
 ad=solve_ivp(adj,(s0,x[0]),np.eye(2).ravel(),t_eval=x[::-1],atol=2e-10,rtol=4e-10,max_step=.015)
 assert ad.success
 aa=ad.y[2:,::-1]
 delta=8*np.pi*G*(dB-dQ/rr[:,None])/rr[:,None]
 DR,DV=(simpson(a0[:,None]*delta,x=x,axis=0) for a0 in aa)
 r,v=rr[-1],vv[-1];F=v*v
 Fg=2*v*DV
 vs2=j21[-1]*v+8*np.pi*G*(CubicSpline(x,B)(s0,1)-CubicSpline(x,Q)(s0,1)/r)/r
 ds=-(j21[-1]*DR+j22[-1]*DV+delta[-1])/vs2
 fac=8*np.pi*G/(r*(1-F))
 dLambda=fac*(dQ[-1]+CubicSpline(x,Q)(s0,1)*ds -Q[-1]*(DR+v*ds)/r+Q[-1]*Fg/(1-F))
 freeze=fac*dQ[-1]
 return dLambda,Fg,ds,freeze,float(vs2)
def energy_axis(g,h):
 return g-h*np.dot(h,g)/max(np.dot(h,h),1e-30)
def vc(a):
 h=len(a)//2
 return a[:h]+1j*a[h:]
def control_seed(which,z,g,k,L,aux,ref):
 prof=z/np.sqrt(ref['total_energy'])
 p=np.load('witnesses.npz')
 if which=='parent':return prof
 if which=='short':return p['0.6_10_0.1']
 if which=='long':return p['0.6_10_0.35']
 if which=='mixI':return np.sqrt(.75)*prof+1j*.5*p['0.6_10_0.1']
 if which=='mixpi':return np.sqrt(.75)*prof-.5*p['0.6_10_0.1']
 if which=='mixplus':return np.sqrt(.75)*prof+.5*p['0.6_10_0.1']
 raise ValueError(which)
def audit_derivative(c,g,k,L,aux,cut,base):
 Z,coef,e=eig(c,g,k,L,aux,cut);dg,fg,sg,zf,curv=gradients(c,g,k,L,base['s'],Z)
 ca=np.r_[coef.real,coef.imag]
 d=energy_axis(dg,ca);d/=np.linalg.norm(d)
 eps=[.002,.0005,.000125];out=[]
 from optimize import constraint
 for h in eps:
  v=[]
  for sign in [-1,1]:
   q=c+sign*h*(Z@vc(d))
   z,info=constraint(q,k,L)
   assert not info['turn']
   v.append(anchor(q,z,k,L))
  diff=(np.array([v[1][s]-v[0][s] for s in ['Lambda','F','s']])/(2*h))
  out.append(dict(eps=h,observed=diff.tolist(),linear=[float(a@d) for a in [dg,fg,sg]],err=(diff-[a@d for a in [dg,fg,sg]]).tolist()))
 assert max(abs(v) for v in out[-1]['err'])<.003,out
 return dict(directions=len(e),curvature=curv,checks=out)
def pilot(which,cut=12,L=36,goal=.01,E=19.5,steps=18):
 z,g,k,aux,ref,s0=base_env(L,36)
 seed=control_seed(which,z,g,k,L,aux,ref)
 c,geo,inf=positive_fixed(seed*np.sqrt(E),g,k,L,aux,E)
 if c is None:return None,None,k,L,dict(seed=which,cut=cut,failed=True,projection=inf)
 start=anchor(c,geo,k,L)
 if not start['accept']:return None,None,k,L,dict(seed=which,cut=cut,failed=True,start=start)
 history=[start|{'trial':0,'amplitude':0}]
 lin=audit_derivative(c,geo,k,L,aux,cut,start) if start['F']>.001 else None
 fmin=.0015
 # tolerances belong to algorithm, not an inferred physical inequality
 def merit(a):
  if not a['accept'] or a['F']<.0005:return -np.inf
  dev=max(.002-a['F'],0,a['F']-.030)
  return a['Lambda']-24*dev-2*max(abs(a['s']-start['s'])-.55,0)
 rad=.18; failed=[]
 for i in range(steps):
  if rad<.0018:break
  a=history[-1]
  Z,coef,e=eig(c,geo,k,L,aux,cut)
  dg,fg,sg,zf,curv=gradients(c,geo,k,L,a['s'],Z)
  h=np.r_[coef.real,coef.imag]
  dg,fg=[energy_axis(x,h) for x in (dg,fg)]
  if np.linalg.norm(fg)<1e-10:break
  u=fg/(fg@fg)
  # Project out the first-order F change, then add a prescribed change towards the floor-safe target.
  td=dg-u*(fg@dg)
  if np.linalg.norm(td)<1e-10:break
  td=td/np.linalg.norm(td)
  accepted=False
  for sc in [1,.5,.25]:
   step0=rad*sc*td
   desired=np.clip(goal-a['F'],-.010,.010)*min(1,sc*2)
   step0+=desired*u
   if np.linalg.norm(step0)>2*rad:step0*=2*rad/np.linalg.norm(step0)
   q=c+Z@vc(step0)
   test,met,inf=positive_fixed(q,geo,k,L,aux,E,maxit=15)
   if test is None:
    failed.append(dict(i=i,step=sc,turn=inf['turn'],F=inf['info']['min_F']))
    continue
   b=anchor(test,met,k,L)
   if merit(b)>merit(a)+1e-5:
    c,geo,av=test,met,inf
    history.append(b|dict(trial=i+1,amplitude=rad*sc,nneg=av['negative'],energy=av['energy'],
               norm=av['norm'],linear_pred=[float(dg@step0),float(fg@step0),float(sg@step0)],fixed_iter=av['audits']))
    accepted=True;rad=min(.28,rad*1.13)
    print('TAKE',which,cut,goal,len(history)-1,b,flush=True);break
   failed.append(dict(i=i,step=sc,turn=False,F=b['F'],Lambda=b.get('Lambda'),s=b['s']))
  if not accepted:rad*=.6
  if history[-1]['Lambda']>1.32 and .002<history[-1]['F']<.03 and len(history)>4:break
 return c,geo,k,L,dict(seed=which,cut=cut,goal=goal,E=E,history=history,derivative=lin,rejected=failed)
def main():
 name=sys.argv[1];cut=float(sys.argv[2]);goal=float(sys.argv[3]);steps=int(sys.argv[4]) if len(sys.argv)>4 else 18
 E=float(sys.argv[5]) if len(sys.argv)>5 else 19.5
 pre=sys.argv[6] if len(sys.argv)>6 else ''
 c,geo,k,L,r=pilot(name,cut,goal=goal,steps=steps,E=E)
 if c is not None:
  s=r['history'][-1]['s']
  r['audit']=energy_audit(c,geo,k,L)
  x=np.linspace(1e-4,L,15001)
  R,V=geo.sol(x)
  np.savez(f'{pre}{name}-{cut}-{goal}.npz',c=c,k=k,L=L,x=x,R=R,V=V)
  w=min(1.74,s-.30);t=min(.40,(w-.45)/2.76)
  if t>.08:
   offs=(-.12,-.08,-.04,0,.04,.08,.12)
   r['evolution']=[]
   for dx,pw in [(.02,w),(.01,w),(.005,w),(.005,min(w+.08,s-.27,1.84))]:
    try:
     q=follow(c,geo,k,L,s,dx,end=t,width=pw,offsets=offs)
     r['evolution'].append(q)
     print('RAYS',s,dx,pw,t,q['max_constraint'],[(z['offset'],z['peak'][2],z['span_both_positive'],z['roots'][:1]) for z in q['inward']['rays']],flush=True)
    except (AssertionError,ValueError,FloatingPointError) as e:r.setdefault('evol_failure',[]).append(str(e))
 Path(f'{pre}{name}-{cut}-{goal}.json').write_text(json.dumps(r,indent=1)+'\n')
if __name__=='__main__':main()
