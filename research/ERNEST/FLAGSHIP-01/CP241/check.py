from reconstruct import *
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_simpson,simpson
from scipy.optimize import brentq
from prior233 import rhs,step,diff,sig
orig=json.load(open(Path(__file__).parent/'original237'/'checks.json'))
def sim(c,h,k,L,center,dx,half):
 x=np.arange(-round(half/dx),round(half/dx)+1)*dx
 s=center+x
 assert min(s)>.24
 R0,V0=h.sol(s);a,b,*_=__import__('cp236').derv(k,L,c,s)
 state=np.zeros((8,len(x)),complex)
 state[0]=R0;state[4:]=[a,b,a.conj(),b.conj()]
 T=np.linspace(0,.20,round(.20/(dx/4))+1);dt=T[1]
 I=np.linspace(-.24,.24,193)
 initR,initV=h.sol(center+I)
 assert np.all(initV>0)
 tube=[];cs=[];ch=[];gr=[];future=[];q0=2*(abs(a)**2+abs(b)**2)
 ant=CubicSpline(x,q0).antiderivative()
 for j,t in enumerate(T):
  out,v=rhs(state,dx,0.,True)
  R,S,P,U,Rx,Sx,Px,Rxx,rho,pr,pt,f,norm,rad=v
  K=np.exp(2*S);F=(Rx**2-P**2)/K;N=norm.sum(0)
  H=state[4:].reshape(2,2,-1)
  Q=2*np.imag(H[0,0].conj()*H[0,1]-H[1,0].conj()*H[1,1])
  C=8*np.pi*G*np.exp(S)/R**2;g=K*(1-F)/R;m=R*(1-F)/(2*G)
  bplus=P+Rx;bminus=P-Rx
  Lm=-4*np.pi*G*R*(rho+pr-2*f);Lp=-4*np.pi*G*R*(rho+pr+2*f)
  vals=np.column_stack([bplus,bminus,bplus/K,bminus/K,C*Q,C*N,g,m,Lp,Lm,rho,C,F])
  interpolant=CubicSpline(x,vals,axis=0)
  tube.append([interpolant(I-t),interpolant(I+t)])
  ok=abs(x)<=t+.29
  Gt=out[2].real+Rxx-2*(U*P+Sx*Rx)+4*np.pi*G*R*K*(rho+pr)
  Gx=Px-Sx*P-U*Rx+4*np.pi*G*R*K*f
  cs.append([max(abs((Gt+2*Gx)[ok]).max(),abs((Gt-2*Gx)[ok]).max()),abs(diff(m,dx)[0][ok]-(4*np.pi*R**2*(rho*Rx-f*P))[ok]).max(),abs((out[2].real-Rxx-C*Q+g)[ok]).max()])
  # Full shrinking causal annulus: integrate at smoothly moving boundaries.
  ll,rr=x[0]+.10+t,x[-1]-.10-t
  hq=CubicSpline(x,np.c_[N,rad[0]-rad[1]],axis=0)
  l,r=hq(ll),hq(rr);ch.append([(hq.antiderivative()(rr)-hq.antiderivative()(ll))[0],l[1]-l[0]-r[1]-r[0]])
  # Capture initial causal norm for outgoing band [a+t,b+t].
  future.append(float(ant(.24+2*t)-ant(-.24)))
  if j+1<len(T):state=step(state,dt,dx,0)
  assert np.isfinite(state).all() and state[0].real.min()>.25
 tube=np.array(tube);ch=np.array(ch);cs=np.array(cs);z=tube[:,1]
 d0=z[0,:,1]
 cross=cumulative_simpson(z[:,:,4]-z[:,:,6],x=T,initial=0,axis=0)
 aff1=cumulative_simpson(z[:,:,8],x=T,initial=0,axis=0)
 aff0=cumulative_simpson(tube[:,0,:,9],x=T,initial=0,axis=0)
 allerr=dict(cross=float(np.max(abs(z[:,:,1]-d0-cross))),affine_out=float(np.max(abs(z[:,:,2]-z[0,:,2]-aff1))),affine_in=float(np.max(abs(tube[:,0,:,3]-tube[0,0,:,3]-aff0))),null=float(cs[:,0].max()),mass=float(cs[:,1].max()),cross_rhs=float(cs[:,2].max()),charge=float(np.max(abs(ch[:,0]-ch[0,0]-cumulative_simpson(ch[:,1],x=T,initial=0)))))
 y=z[:,len(I)//2,2];jj=np.where((y[:-1]>0)&(y[1:]<0))[0][0]
 g=CubicSpline(T,z[:,len(I)//2],axis=0)
 t0=brentq(lambda t:float(g(t)[2]),T[jj],T[jj+1])
 tables=[]
 for end in (.1,.2):
  u=T<=end+1e-13;Z=z[u];tm=T[u]
  inte=lambda d:cumulative_simpson(d,x=tm,axis=0,initial=0)
  mass=Z[:,:,7]
  floor=float(np.min(Z[:,:,6]));opt=inte(Z[:,:,5]-Z[:,:,6]);nsum=inte(Z[:,:,5])
  qcap=np.maximum(opt,0).max(0);signed=np.maximum(cross[u],0).max(0)
  actual=Z[:,:,1].max(0);cost=simpson(initV,x=I)
  lump=lambda val:float(simpson(val,x=I))
  visited=int(np.count_nonzero(actual>0))
  record=dict(end=end,launch_count=len(I),full_open_cost=cost,min_init_slope=float(initV.min()),m_min=float(mass.min()),rho_min_in_tube=float(Z[:,:,10].min()),g_min=floor,
   global_charge_cap=float(end*ch[0,0]*Z[:,:,11].max()),
   initial_causal_cap=float(simpson(np.array(future)[u]*Z[:,:,11].max(1),x=tm)),
   local_charge_cap=lump(nsum[-1]),charge_less_curvature_cap=lump(qcap),
   actual_signed_positive_gain=lump(signed),max_charge_ratio=float(np.max(qcap/initV)),
   max_Q_phase_ratio=float(np.max(abs(Z[:,:,4])/np.maximum(Z[:,:,5],1e-12))),
   max_norm_forcing_over_curvature=float(np.max(Z[:,:,5]/Z[:,:,6])),
   charge_excluded_sampled=int(np.count_nonzero(qcap<initV)),actual_Bm_positive_sampled=visited,
   cap_not_excluded_offsets=I[qcap>=initV].tolist(),max_Bm=float(Z[:,:,1].max()),
   max_signed_sample_Bm_gain=float(np.max(Z[:,:,1]-d0)),two_way_events=int(np.count_nonzero((Z[:,:,2]>0)&(Z[:,:,3]>0))),
   trapped_events=int(np.count_nonzero((Z[:,:,2]<0)&(Z[:,:,3]<0))))
  assert all(record[j]>=-1e-12 for j in ('m_min','global_charge_cap','local_charge_cap','charge_less_curvature_cap'))
  assert record['local_charge_cap']<=record['initial_causal_cap']+1e-6<=record['global_charge_cap']+1e-6
  tables.append(record)
 return dict(dx=dx,half=half,dt=dt,launch_intervals=[I[0],I[-1]],center=center,t_cross=t0,Din_cross=float(g(t0)[3]),errors=allerr,windows=tables,
  center_series=np.column_stack((T,z[:,len(I)//2,[2,3,4,5,6,7]]))[::max(1,round(.0025/dt))].tolist())
if __name__=='__main__':
 parts,k,L,aux,base=make()
 phase,c,geo,ext,info=min((p for p in parts if p[3]),key=lambda p:p[3][0]['F'])
 best=ext[0]; exp=orig['most_marginal']
 assert abs(best['F']-exp['F'])<1e-9 and abs(best['s']-exp['s'])<1e-7
 out=dict(base=base,phase=phase,extrema=best,projection=info,enriched=energy_audit(c,geo,k,L),controls=[dict(phase=p[0],compact=p[3][0],converged=p[4].get('converged')) for p in parts],runs=[])
 for d,h in ((.005,1.60),(.0025,1.60),(.00125,1.60),(.0025,1.75)):
  v=sim(c,geo,k,L,best['s'],d,h);out['runs'].append(v)
  print(d,h,v['t_cross'],v['Din_cross'],v['errors'],[{k:round(z[k],8)for k in ('global_charge_cap','initial_causal_cap','local_charge_cap','charge_less_curvature_cap','max_charge_ratio','max_norm_forcing_over_curvature','max_Bm')} for z in v['windows']],flush=True)
  Path('result.json').write_text(json.dumps(out,indent=2)+'\n')
