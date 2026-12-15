import argparse,json,numpy as np
from scipy.integrate import solve_ivp,cumulative_trapezoid
cases=['bonnor_kick','extremal_loose','subextremal','sign_changing','steep_infall','overcharged_control']
def profiles(s,case):
 if case=='bonnor_kick': return np.ones_like(s),s**3, .05+(3-s*s)/2, -.012*np.ones_like(s),30.
 if case=='extremal_loose': return np.ones_like(s),s**3,3+0*s,-.18+0*s,40.
 if case=='subextremal': return .8+0*s,.8*s**3,4+0*s,-.2+0*s,60.
 if case=='sign_changing': return .95-1.8*s*s,.95*s**3-1.08*s**5,4+0*s,-.24+0*s,60.
 if case=='steep_infall': return .8+0*s,.8*s**3,8+0*s,-.06-2.2*s**10,25.
 if case=='overcharged_control': return 1.22+0*s,1.22*s**3,5+0*s,-.035+0*s,14.
 raise ValueError(case)
def setup(s,case):
 q,Q,Rscale,z,tf=profiles(s,case)
 R=s*Rscale
 def fn(s,m):
  if s<=0:return [0.]
  q0,Q0,p0,z0,_=profiles(s,case);R0=p0*s
  F=1-2*m[0]/R0+(Q0/R0)**2
  A2=F+(z0*s)**2
  if A2<0:raise ValueError(('initial constraint negative',case,s,A2))
  return [3*s*s*(Q0*q0/R0+np.sqrt(A2))]
 m=solve_ivp(fn,(0,1),[0.],t_eval=s,method='DOP853',rtol=4e-13,atol=1e-24,max_step=.003).y[0]
 div=lambda x:np.divide(x,R,out=np.zeros_like(R),where=R>0)
 F=1-2*div(m)+div(Q)**2
 assert min(F)>0,(case,min(F))
 U=s*z
 gam=np.sqrt(F+U*U)+div(Q*q)
 C=m-gam*Q*q;D=Q**2*(q*q-1)
 return q,Q,Rscale,z,tf,m,gam,C,D,F
def run(case,n,step=.045,guard=.002):
 s=np.linspace(0,1,n+1);ix=s>0
 q,Q,p0,z0,tf,m,gam,C,D,F0=setup(s,case)
 def facts(Y):
  p,z=Y.reshape(2,-1);R=s*p;U=s*z
  inv=np.divide(1.,R,out=np.zeros_like(R),where=ix)
  A=gam-Q*q*inv
  F=1-2*m*inv+(Q*inv)**2
  Rd=p+s*np.gradient(p,s,edge_order=2)
  return p,z,R,U,inv,A,F,Rd
 def rhs(t,Y):
  p,z,R,U,inv,A,F,Rd=facts(Y)
  # Lapse is normalized to the central clock. No independently evolved
  # neighboring shell clocks in the density or crossing diagnostic.
  la=cumulative_trapezoid(Q*q*Rd*inv**2/np.maximum(A,1e-10),s,initial=0)
  L=np.exp(np.clip(la,-10,10))
  d=np.divide(-(C+D*inv)*inv**2,s,out=np.zeros_like(s),where=ix)
  d[0]=-(1-q[0]**2)/p[0]**2
  return np.r_[L*z,L*d]
 def trap(t,Y):return np.min(facts(Y)[6])
 def cross(t,Y):return np.min(facts(Y)[7])-guard
 def center(t,Y):return min(facts(Y)[0])-.015
 def rebound_all(t,Y):return np.min(facts(Y)[1])
 for f in (trap,cross,center):f.terminal=True;f.direction=-1
 rebound_all.terminal=(case!='overcharged_control');rebound_all.direction=1
 sol=solve_ivp(rhs,(0,tf),np.r_[p0,z0],method='DOP853',rtol=2e-9,atol=3e-11,
               events=(trap,cross,center,rebound_all),max_step=step,dense_output=True)
 assert sol.success,sol.message
 event=next((l for l,r in zip(('marginal','crossing_guard','radius_guard'),sol.t_events[:3]) if len(r)),'time_end_after_turnaround' if len(sol.t_events[3]) else 'time_end')
 rows=[];error=0.;largest_u=-np.inf
 for t in np.linspace(0,sol.t[-1],81):
  p,z,R,U,inv,A,F,Rd=facts(sol.sol(t))
  # Two distinct first-integral invariants.
  uu=gam**2-1+2*C*inv+D*inv**2
  error=max(error,max(abs(U**2-uu)),max(abs(F-(A*A-U*U))))
  largest_u=max(largest_u,float(max(z)))
  den=3*A/(4*np.pi*p*p*Rd)
  rows.append(dict(t=float(t),min_F=float(min(F)),min_Rd=float(min(Rd)),min_lapse_spatial_factor=float(min(A)),min_density=float(min(den)),max_z=float(max(z)),min_z=float(min(z)),outer_R=float(R[-1]),outer_U=float(U[-1])))
 end=rows[-1]
 p,z,R,U,inv,A,F,Rd=facts(sol.y[:,-1])
 return dict(case=case,n=n,initial_F=float(min(F0)),min_mass_minus_abs_Q=float(min(m-abs(Q))),total_mass=float(m[-1]),charge=float(Q[-1]),event=event,event_time=float(sol.t[-1]),last_shell_turn_time=float(sol.t_events[3][0]) if len(sol.t_events[3]) else None,shell_min_F=float(s[F.argmin()]),shell_min_Rd=float(s[Rd.argmin()]),end=end,largest_z_seen=largest_u,integral_error=error,history=rows)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--n',type=int,default=160);a=p.parse_args()
 print(json.dumps(dict(n=a.n,cases=[run(c,a.n) for c in cases]),indent=2))
