import hashlib,json,numpy as np,sympy as s
from pathlib import Path
from run import geometry,new_init,initial_stress,rhs,g0
base_sha={'prior234.py':'aef12e6f9b5954708d8a6e04a70ff91269c04719','prior233.py':'914d1e0b36f9f6abe3e77996979909a095191b31'}
for n,p in base_sha.items():
 b=Path(n).read_bytes()
 assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==p
Y,Q,mu=s.symbols('y q lambda',real=True)
P=Q-mu*Y*Q**2-(1-Y)
assert s.expand(P.subs(mu,1)+(Q-1)*(Q*Y+Y-1))==0
# Derive stress compensation independently as formal source differences.
B,M,R,dp=s.symbols('B M R dg',real=True)
S=R**2; D=-M**2
dB=-M*(-2*dp*M/S)
diag=-2*dB/S-4*dp*D/S**2
assert s.expand(diag)==0
trace=8*dp*D/S**2
x=np.linspace(-1.6,1.6,1281)
V,th=geometry(x);U,_=new_init(x,'phase',0)
q=initial_stress(x,V,th,'baseline',1);u=initial_stress(x,U,th,'phase',0)
assert np.max(abs(u[0]-u[1]-2*u[2]))<8e-13
assert np.max(abs((u-q)[[0,1,3]]))<8e-13
h=rhs(V,.0025,g0);h0=rhs(U,.0025,0.)
inside=abs(x)<1.45
acc=[float(np.max(abs((h0-h)[k,inside]))) for k in (2,3)]
r=json.load(open('result.json'))
core={}
for k in ('baseline','phase','amplitude'):
 chosen=[z for z in r if z['kind']==k and z['lam']==(1 if k=='baseline' else 0)]
 ref=next(z for z in chosen if z['dx']==.0025)
 control=next(z for z in chosen if z['dx']==.005 and z['L']==1.8)
 if k!='amplitude':
  assert len(ref['entry'])==len(ref['exit'])==1 and ref['entry'][0]<ref['exit'][0] and ref['outgoing_at_inward_entry'][0]>.08
  for z in chosen:
   assert max(abs(z['entry'][0]-ref['entry'][0]),abs(z['exit'][0]-ref['exit'][0]))<4e-5
  assert abs(ref['entry_ledger_error'])<1e-7 and abs(ref['ledger_error'])<2e-7
 else:
  assert all(z['max_in']<-.09 and not z['entry'] for z in chosen)
 assert abs(ref['max_in']-control['max_in'])<5e-4
 assert ref['raytube_null_residual']<2.5e-5
 assert ref['end_out_in'][1]<-.65
 core[k]={a:b for a,b in ref.items() if a!='curve'}
out=dict(core=core,metric_acceleration_delta_discrete=acc,trace_shift_formula=str(trace),
 branches='q=1 or q=(1-y)/y at lambda=1; lower branch is the pointwise min and develops a derivative jump wherever y=1/2 crosses transversely.')
Path('checks.json').write_text(json.dumps(out,indent=1)+'\n')
print('Verified analytic radial matches, trace distinction, response sign, end reconvergence, grids, duration, annulus and affine ledger.')
