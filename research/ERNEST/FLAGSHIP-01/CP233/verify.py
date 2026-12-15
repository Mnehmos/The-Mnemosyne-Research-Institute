import json,itertools,hashlib
from pathlib import Path
import sympy as s
import numpy as np
from run import *
def geometry():
 u,v,z,w=s.symbols('u v z w', real=True); x=[u,v,z,w]
 R=s.Function('r')(u,v); a=s.Function('s')(u,v)
 g=s.Matrix([[0,s.exp(2*a)/2,0,0],[s.exp(2*a)/2,0,0,0],[0,0,-R**2,0],[0,0,0,-R**2*s.sin(z)**2]])
 h=g.inv()
 L={}
 inds=range(4)
 for i,j,k in itertools.product(inds,repeat=3):
  L[i,j,k]=s.simplify(sum(h[i,b]*(g[b,k].diff(x[j])+g[b,j].diff(x[k])-g[j,k].diff(x[b]))/2 for b in inds))
 Ric=s.Matrix(4,4,lambda j,k:s.trigsimp(s.simplify(sum(L[i,j,k].diff(x[i])-L[i,j,i].diff(x[k])+sum(L[i,l,i]*L[l,j,k]-L[i,l,k]*L[l,j,i] for l in inds) for i in inds))))
 sc=s.trace(h*Ric); E=(Ric-g*sc/2).applyfunc(s.simplify)
 expected=[-2*(R.diff(u,2)-2*a.diff(u)*R.diff(u))/R,
            2*R.diff(u,v)/R+2*R.diff(u)*R.diff(v)/R**2+s.exp(2*a)/(2*R**2),
            -4*s.exp(-2*a)*R*(R.diff(u,v)+R*a.diff(u,v)),
            -(2/R)*(R.diff(v,2)-2*a.diff(v)*R.diff(v))]
 assert all(s.simplify(E[i,j]-y)==0 for (i,j),y in zip([(0,0),(0,1),(2,2),(1,1)],expected))
 return ['G_uu','G_uv','G_theta theta','G_vv']
def stress_test():
 # Load only the original definitions, preserving the exact previous Git blob.
 blob=Path('prior232.py').read_bytes()
 assert hashlib.sha1(b'blob '+str(len(blob)).encode()+b'\0'+blob).hexdigest()=='a86abd64574b70d6f399e32f34eba30fec021b53'
 old={}
 exec(compile(blob.decode().split('\nr=dict(symbolic=')[0],'prior232.py','exec'),old)
 rng=np.random.default_rng(233); err=np.zeros(6)
 for i in range(160):
  R=rng.uniform(.6,4); S=rng.uniform(-.4,.4);g=rng.uniform(-.6,.6)
  h=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2));hx=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
  H=np.r_[R,S,0.,0.,h.ravel()][:,None];D=np.r_[np.zeros(4),hx.ravel()][:,None]
  hc,rho,pr,pt,flux,norm,f=source(H,D,g)
  E,J=old['direct'](h,hx,R,S,g); Href,*_=old['solve_fields'](h,hx,R,S,g)
  e=np.r_[np.array([rho[0],pr[0],pt[0],flux[0]])-E[[0,3,2,0],[0,3,2,3]],max(abs(hc[...,0]-Href).ravel()),
    np.max(abs(2*np.einsum('su,su->s',h.conj(),-1j*hc[...,0]).real+np.array([2,-2])*np.einsum('su,su->s',h.conj(),hx[:,::-1]).real))]
  err=np.maximum(err,abs(e))
 assert max(err)<2e-10
 return err.tolist()
def summarize():
 rr=json.load(open('result.json'));summ=[]
 for theta,on in [(.1,True),(.1,False),(.35,True),(.65,True),(.65,False),(0.,False)]:
  c=[q for q in rr if q['theta']==theta and q['on']==on]
  t=c[2] if len(c)>1 else c[0]
  assert t['min_F']>0 and all(r['direction_min']>0 for r in t['rays'])
  ref=[t['rays'][i] for i in range(len(t['rays'])) if t['rays'][i]['sign']==-1]
  b=max(ref,key=lambda k:k['max_relative_net'])
  edge=t['representative'][0]
  rec=dict(theta=theta,on=on,global_margin=t['global_min_direction_margin'],max_incoming_rel=b['max_relative_net'],
      max_incoming_ray=b['x0'],best_incoming=b,representative_in=edge,representative_out=t['representative'][1],min_rho=t['min_rho'],density_min_event=t['density_min_event'],density_inset_event=t['density_inset_event'],min_F=t['min_F'],compact=t['max_compact_init'],
      grids=[{k:q[k] for k in ('dx','dt','null_residual_max','mass_grad_residual','affine_ledger_error','moving_charge_max_residual','global_min_direction_margin')} for q in c])
  summ.append(rec)
 return summ
if __name__=='__main__':
 q={'geometry':geometry(),'matter':stress_test(),'runs':summarize()}
 Path('checks.json').write_text(json.dumps(q,indent=1)+'\n')
 for t in q['runs']:print({k:v for k,v in t.items() if k!='grids'})
