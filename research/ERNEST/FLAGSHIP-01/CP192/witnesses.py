from pathlib import Path
import math,json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.special import roots_legendre
from itertools import product
from concurrent.futures import ProcessPoolExecutor
from star import star
G=.01
def metro(pc,R):
 # independent second integration for quantitative fluid null stress; model radius R=18.
 def rhs(s,y):
  P,H=y
  return [-s*(1+2*P)*(H+P)/(1-2*s*s*H),(1+P-3*H)/s]
 def ev(s,y):return y[0]
 ev.terminal=True
 a=1e-6;q=(1+4*pc)/3
 s=solve_ivp(rhs,(a,2),(pc-.5*(1+2*pc)*q*a*a,(1+pc)/3),events=ev,dense_output=True,method='DOP853',rtol=3e-13,atol=3e-14,max_step=.012)
 z=s.t[-1]; mu=s.y[1,-1]; ps=s.sol(z*R/18)[0]
 rho=z*z/(4*np.pi*18**2)
 return (1+2*ps)*rho, z**3*mu/(z/18)
def evals(pc,R,k,mu,n,outer,tol):
 mt,com,a0=star(pc)
 al=mt(R)[0];Va=al/R; M=com*9; b=max(1.10,.79*k*Va); c=max(4.2,1.31*k*Va+.6)
 W,sw=roots_legendre(n); om=b+(c-b)*(W+1)/2; sw=sw*(c-b)/2
 r0=min(1e-5,1.e-4*a0/c); L=max(65.,outer*(k+1)/b)
 def rhs(r,v):
  alpha,root,_=mt(r); ang=k*alpha/r;m=mu*alpha
  h=v[:n]; cs=np.cos(2*h);ss=np.sin(2*h)
  return np.r_[(-om+m*cs+ang*ss)/(alpha*root),(-ang*cs+m*ss)/(alpha*root)]
 t=np.r_[np.pi/2-(om+mu*a0)*r0/(a0*(2*k+1)),np.zeros(n)]; probe=None
 zz=sorted(set([r0,R,18.,L]))
 for a,b_ in zip(zz,zz[1:]):
  s=solve_ivp(rhs,(a,b_),t,method='DOP853',rtol=tol,atol=.1*tol,max_step=min(b_-a,1.1/c))
  if not s.success:raise RuntimeError(s.message)
  t=s.y[:,-1]
  if b_==R:probe=t.copy()
 F=1-2*M/L; Fr=2*M/L**2;a=math.sqrt(F); ar=M/(a*L**2)
 arr=-2*M/(a*L**3)-M*M/(a**3*L**4)
 B=om+mu*a; Bx=mu*F*ar; Bxx=mu*F*(Fr*ar+F*arr)
 V=a/L; Vx=-V*V*(1-3*M/L)/a
 U=a*a+k*k*V*V-k*Vx+k*V*Bx/B-Bxx/(2*B)+.75*(Bx/B)**2
 assert np.all(om*om-U>0)
 g,h=np.cos(t[:n]),np.sin(t[:n])
 y=g/np.sqrt(B); yp=(-k*V*g+B*h)/np.sqrt(B)-.5*Bx/B*y
 q=np.sqrt(om*om-1); J=yp*yp+(om*om-U)*y*y
 C=np.exp(probe[n:]-t[n:])*np.sqrt(q/(np.pi*J))
 return om,sw,C*np.cos(probe[:n]),C*np.sin(probe[:n]),al,M
DEG=20
def mat(E,g,h,K,mu,gau):
 tw=E[:,None]+E[None,:]; GG=np.outer(g,g);HH=np.outer(h,h);gh=np.outer(g,h)
 A=(tw-mu)*GG+(tw+mu)*HH-K*(gh+gh.T); B=1j*tw*(gh-gh.T)
 T=tw*.5*(GG+HH)
 return A*gau,B*gau,T*gau
def get(task):
 pc,R,k,mu,n,outer,tol=task
 om,w,g,h,al,M=evals(*task); rho_geo,MM=metro(pc,R)
 assert abs(M-MM)<1.e-8
 # E and dω spectral legs from the same time coordinate; one orbital's angular average.
 E=om/al;K=k/R;fw=np.outer(np.sqrt(w),np.sqrt(w))/(4*np.pi*R*R*al)
 lo=max(1.10,.79*K*al);hi=max(4.2,1.31*K*al+.6)
 u=(2*om-hi-lo)/(hi-lo)
 Phi=np.polynomial.legendre.legvander(u,DEG)*(1-u*u)[:,None]
 P0,R0=np.linalg.qr(Phi*np.sqrt(w)[:,None])
 H=(P0.T*om)@P0
 stress=[]
 for sig in (2.,3.,5.):
  fac=fw*np.exp(-.5*sig*sig*(E[:,None]-E[None,:])**2)
  S,J,T=mat(E,g,h,K,mu,fac);Q=S+J; Norm=np.sqrt(np.outer(om,om))
  vals,us=eigh(P0.T@Q@P0,H,subset_by_index=[0,0]);b=us[:,0];b/=np.linalg.norm(b)
  co=np.linalg.solve(R0,b)
  ph=np.exp(-1j*np.angle(co[np.argmax(abs(co))]));co=co*ph
  c=(Phi@co)*np.sqrt(w)
  assert np.max(abs(Q-Q.conj().T))<1e-10
  def ev(z):return float(np.vdot(c,z@c).real)
  en=float(np.dot(om,abs(c)**2));rho=rho_geo/G;adm=M/G
  # Mixed vacuum / equally occupied filled magnetic multiplet uses <=1% ADM test-energy budget, at most once per orbital.
  p=min(1.,.01*adm/(2*k*en)); one=ev(Q); opp=ev(S-J)
  if one<0: assert abs(one/en-vals[0])<1e-10
  stress.append(dict(sigma=sig,energy=en,deficit=max(0.,-one),opposite=opp,T00=ev(T),even_stress=ev(S),deficit_per_energy=max(0.,-one/en),geom_fluid=rho_geo,
      adm_units=adm,geometric_budget_pct=1.,mix_probability=p,same_state_deficit_pct=100*p*2*k*max(0.,-one)/rho,
      formal_linear_ADM_fraction=None if one>=0 else rho/(-one/en)/adm,
      node_count=n,polynomial_degree=DEG,interval=[lo,hi],legendre_coefficients=[[float(v.real),float(v.imag)] for v in co]))
 return dict(pc=pc,r=R,k=k,sign=mu,cutoff_multiplier=outer,n=n,omega_range=[float(om.min()),float(om.max())],stress=stress)
def eval_tuple(p):return evals(*p)
if __name__=='__main__':
 jobs=[(p,r,k,m,48,10.,2e-9) for p,r,k,m in product([.14,.32],[4.,12.],[1,4,8,16,32,64],[-1,1])]
 with ProcessPoolExecutor(max_workers=8) as ex:
  a=list(ex.map(get,jobs))
  picks=[]
  for p,r in product([.14,.32],[4.,12.]):
   t=max([a0 for a0 in a if (a0['pc'],a0['r'])==(p,r)],key=lambda z:z['stress'][0]['deficit_per_energy'])
   for s0 in (0,1,2):
    q=max([a0 for a0 in a if (a0['pc'],a0['r'])==(p,r)],key=lambda z:z['stress'][s0]['deficit_per_energy'])
    t1=(p,r,q['k'],q['sign'],96,22.,2e-11)
    if t1 not in picks:picks.append(t1)
  b=list(ex.map(get,picks))
  ne={t[:4]:d for t,d in zip(picks,ex.map(eval_tuple,picks))}
 for p,r in product([.14,.32],[4.,12.]):
  for i in (0,1,2):
   cand=max((t for t in a if (t['pc'],t['r'])==(p,r)),key=lambda z:z['stress'][i]['deficit_per_energy'])
   rr=next(t for t in b if all(t[k]==cand[k] for k in ('pc','r','k','sign')))
   z0,z1=cand['stress'][i],rr['stress'][i]
   keys=['deficit_per_energy','energy','opposite','T00','same_state_deficit_pct','formal_linear_ADM_fraction']
   # Retest the identical coarse variational wavefunction on independent fine-grid modes, not just re-optimization.
   om,w,g,h,al,M=ne[(p,r,cand['k'],cand['sign'])]
   lo,hi=z0['interval'];u=(2*om-lo-hi)/(hi-lo)
   PP=np.polynomial.legendre.legvander(u,DEG)*(1-u*u)[:,None]
   vec=(PP@np.array([complex(*x) for x in z0['legendre_coefficients']]))*np.sqrt(w);vec/=np.linalg.norm(vec)
   E=om/al;nrm=np.sqrt(np.outer(w,w))/(4*np.pi*r*r*al)*np.exp(-.5*z0['sigma']**2*(E[:,None]-E[None,:])**2)
   Ss,Js,Tt=mat(E,g,h,cand['k']/r,cand['sign'],nrm)
   oo=float(np.vdot(vec,(Ss+Js)@vec).real)
   z1['coarse_packet_replay_ratio']=float(max(0,-oo)/np.dot(om,abs(vec)**2))
   if z0['deficit_per_energy']>1e-7:assert abs(z1['coarse_packet_replay_ratio']/z0['deficit_per_energy']-1)<.12
   print(p,r,cand['k'],cand['sign'],z0['sigma'],[(k,z0[k],z1[k]) for k in keys],flush=True)
 Path('witnesses.json').write_text(json.dumps({'base':a,'refined':b},indent=2)+'\n')
