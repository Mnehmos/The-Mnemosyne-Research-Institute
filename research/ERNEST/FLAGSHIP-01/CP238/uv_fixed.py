"""Self-consistent UV witness with explicit mode cutoff, constraints and ray checks."""
import json,numpy as np,sys
from pathlib import Path
from scipy.linalg import svd
from scipy.optimize import minimize_scalar,brentq
from cp236 import G,basis,block,bq,derv,turning_for,quadrature,spec,comp
from optimize import M,base_env
from design import anchor
from dual import sym
from evolve import follow

def env(L,kmax,spacing):
 k=np.arange(1,int(np.floor(kmax*L/np.pi))+1)*np.pi/L
 s,w=quadrature(L,spacing); A,B=basis(s,k,L)
 return k,s,w,A,B
def proj(g,k,s,w,A,B,c):
 return spec(block(s,w,k,A,B,g.sol(s)[0]),c)
def uvseed(g,s0,k,s,w,A,B,cap,E):
 U,e,VT=svd(block(s,w,k,A,B,g.sol(s)[0]),full_matrices=False,check_finite=False)
 active=(e>=.34)&(e<=cap)
 uu,vv=U[:,active]/np.sqrt(2*M*e[active]),VT.T[:,active]/np.sqrt(2*M*e[active])
 R,V=g.sol(s0);F=V*V;target=(1-F)/(8*np.pi*G*R*R*E)
 a,b,ap,bp=[z[0] for z in basis([s0],k,len(k)*np.pi/k[-1],True)]
 d=np.stack((a@uu,b@vv,ap@uu,bp@vv))
 J,H=np.linalg.qr(d.T,mode='reduced');U0,V0,U1,V1=H.T
 Q=4*sym(U0,V0); D=-4*(sym(V0,U1)-sym(U0,V1))/R**2+2*Q/R**3
 def fn(m):
  x,y=np.linalg.eigh(Q-m*D)
  return x[-1]+m*target,y[:,-1]
 sol=minimize_scalar(lambda m:fn(m)[0],bracket=(-1.,1.),options={'xtol':2e-12})
 val,v=fn(sol.x)
 return np.r_[uu,vv]@(J@v)*np.sqrt(E),dict(Lambda=float(val*E*8*np.pi*G/(R*(1-F))),rho=float(E*(v@D@v)),rho_target=float(E*target))
def setup_grid(L,k,dx):
 z=np.linspace(1e-4,L,int(np.ceil(L/dx))+1)
 return z,basis(z,k,L,True)
def solve(c,L,x,mat,h):
 A,B,Ap,Bp=mat; a,b=np.split(c,2)
 b0,q0=bq(A@a,1j*B@b,Ap@a,1j*Bp@b)
 return turning_for(L,x,b0,q0,1.,max_step=h*1.5)
def anchor_dense(c,g,k,L):
 x=np.linspace(1e-4,L,int(np.ceil(L/.00135))+1);_,V=g.sol(x)
 i=int(np.argmin(V));assert i not in (0,len(x)-1)
 def dv(s):
  R,V=g.sol(s);b,q=bq(*derv(k,L,c,[s]))[:,0]
  return (1-V*V)/(2*R)+8*np.pi*G*(b-q/R)/R
 # Cubic interpolation of stress can shift the stationary point slightly relative to exact evaluation.
 cand=np.linspace(x[max(0,i-4)],x[min(len(x)-1,i+4)],33);rho=np.array([dv(s) for s in cand])
 zz=np.where((rho[:-1]<=0)&(rho[1:]>=0))[0]
 if not len(zz):return dict(resolved=False,s=float(x[i]),F=float(V[i]**2))
 roots=[brentq(dv,cand[j],cand[j+1]) for j in zz]
 s=min(roots,key=lambda q:g.sol(q)[1])
 R,V=g.sol(s);F=V*V
 b,q=bq(*derv(k,L,c,[s]))[:,0]
 rr,pp,tau,pt=comp(R,b,q)
 Lambda=8*np.pi*G*q/(R*(1-F))
 vals=np.linspace(.15,min(L,5.5),2701);rad=g.sol(vals)[0]
 den=comp(rad,*bq(*derv(k,L,c,vals)))[:,0]
 assert abs(8*np.pi*G*R**2*rr-(1-F))<1e-8
 return dict(resolved=True,s=float(s),R=float(R),F=float(F),V=float(V),Lambda=float(Lambda),initial_rho=float(rr),initial_tau=float(tau),
             min_rho=float(den.min()),negative_density_fraction=float(np.mean(den<0)),dD=float(-4*np.pi*G*R*tau))

def attempt(L,cap,E,g0,thing,seed,dx,maxit=13):
 k,s,w,A,B=thing; x,mat=setup_grid(L,k,dx)
 c=seed.copy();g=g0; audits=[]
 for i in range(maxit):
  p,st=proj(g,k,s,w,A,B,seed)
  new=p*np.sqrt(E/(M*st['positive_energy']))
  lag=float(np.linalg.norm(new-c)/np.linalg.norm(new))
  g,inf=solve(new,L,x,mat,dx)
  if inf['turn']:return None,g,dict(accept=False,turn=True,stage=i,info=inf,progress=audits)
  r=anchor_dense(new,g,k,L)
  _,sp=proj(g,k,s,w,A,B,new)
  audits.append(dict(step=i+1,change=lag,negative=sp['negative_fraction'],energy=M*sp['signed_energy'],anchor=r))
  c=new
  print('UV_ITER',L,cap,E,dx,i+1,lag,sp['negative_fraction'],r,flush=True)
  if lag<2e-7 and sp['negative_fraction']<5e-14:
   # Direct enriched reference eigenspace, no interpolation of the state itself.
   k1,s1,w1,A1,B1=env(L,cap+26,.039)
   aa,bb=np.split(c,2);P,T=basis(s1,k,L)
   cc=np.r_[A1.T@(w1*(P@aa)),B1.T@(w1*(T@bb))]
   _,zz=proj(g,k1,s1,w1,A1,B1,cc)
   return c,g,dict(accept=True,turn=False,progress=audits,initial=inf,anchor=r,enriched_negative=zz['negative_fraction'])
 return None,g,dict(accept=False,turn=False,progress=audits)
def main():
 L=float(sys.argv[1]);cap=float(sys.argv[2]);E=float(sys.argv[3]);dx=float(sys.argv[4]); short=(len(sys.argv)>5 and sys.argv[5]=='short')
 c,g,k,aux,ref,s0=base_env(L,36)
 tg=env(L,cap+12,.044)
 seed,old=uvseed(g,s0,*tg,cap,E)
 z,h,out=attempt(L,cap,E,g,tg,seed,dx)
 proof=dict(old=old,L=L,cap=cap,input_energy=E,spacing=dx,projection=out)
 label=f'uv-{L}-{cap}-{E}-{dx}'+('-short' if short else '')
 if z is not None and out['anchor']['resolved']:
  k=tg[0];s=out['anchor']['s'];w=min(1.7,s-.28);t=min(.38,(w-.45)/2.75)
  es=[]
  if short:t=min(t,.16)
  seq=[(.002,.85),(.001,.85),(.0005,.85),(.0005,1.04)] if short else [(d,w) for d in [.004,.002,.001]]
  for d,w in seq:
   try:
    es.append(follow(z,h,k,L,s,d,end=t,width=w,offsets=(-.04,-.02,0,.02,.04)))
    es0=es[-1]
    print('UV_RAY',d,t,es0['max_constraint'],[(r['offset'],r['peak'][2],r['span_both_positive'],r['roots'][:1]) for r in es0['inward']['rays']],flush=True)
   except (AssertionError,ValueError,FloatingPointError) as err:proof.setdefault('ray_failure',[]).append(str(err))
  proof['evolution']=es
 Path(label+'.json').write_text(json.dumps(proof,indent=1)+'\n')
if __name__=='__main__':main()
