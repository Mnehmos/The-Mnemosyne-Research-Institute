import json,sys
import numpy as np
from pathlib import Path
from scipy.linalg import svd
from scipy.optimize import minimize_scalar
from method import (state,chart_data,check_metric_derivative,make,G,E0,derv,bq,comp,block,geom,M)
from optimize import positive_fixed
from compact_test import compact
from evolve import follow
from cp236 import turning_for
from prior233 import rhs
FILE=Path(__file__).resolve().parent
z,k,L,aux,meta=make()
phase,p,g,C,ref=min((r for r in z if r[3]),key=lambda a:a[3][0]['F'])
center=C[0]['s']
base=np.load(FILE/'seed_bank.npz')
assert abs(base['center']-center)<1e-12 and np.max(abs(base['p']-p))<1.e-11
stats=[];good=[]
def rates(c,geo,ss):
 return {str(d):state(c,geo,k,L,ss+np.linspace(-d/2,d/2,1601)) for d in (.12,.24,.48)}
def minwidth_search(c,geo,ss):
 # Comparison after recentering; scan any finite-width slot in an interior annulus.
 grid=np.linspace(ss-.48,ss+.48,3841)
 q=chart_data(c,geo,k,L,grid)
 H=np.minimum(q[:,6],q[:,7])
 from scipy.ndimage import minimum_filter1d,maximum_filter1d
 d=q[1,0]-q[0,0];W=int(round(.12/d))+1
 score=minimum_filter1d(H,size=W,mode='constant',cval=-1e9)
 from scipy.ndimage import maximum_filter1d
 v=maximum_filter1d(q[:,2]**2,size=W,mode='constant',cval=1e9)
 rho=minimum_filter1d(q[:,3],size=W,mode='constant',cval=-1e9);pr=minimum_filter1d(q[:,2],size=W,mode='constant',cval=-1e9)
 permiss=(rho>=0)&(pr>0)
 pre=permiss&(v<.01)
 def best(z):
  if not z.any():return None
  j=int(np.argmax(np.where(z,score,-1e9)))
  return dict(center=float(grid[j]),width=.12,min=float(score[j]),max_F=float(v[j]),min_rho=float(rho[j]))
 return dict(best_locally_ordinary=best(permiss),best_near_marginal=best(pre),max_single_point=float(np.max(H[permiss])) if permiss.any() else None)
stats.append(dict(key='parent',power=0,sign=1,projection=ref,focus=C[0],screen=rates(p,g,center),scan=minwidth_search(p,g,center)))
good.append((p,g,stats[0]))
for name in base.files:
 if name in ('p','center'):continue
 if name.startswith('0.48') and name.endswith('unmatched'):continue
 if name.startswith('0.12-12') and name.endswith('direct'):continue
 if not (name.endswith('matched_eigen') or name.endswith('direct')):continue
 f=base[name]
 for m,sign in ((.04,1),(.10,1),(.10,-1),(.28,1),(.28,-1),(1.0,1)):
  a,gg,inf=positive_fixed(np.sqrt(1-m)*p+sign*np.sqrt(m)*f,g,k,L,aux,E0)
  row=dict(key=name,power=m,sign=sign,projection=inf)
  if a is not None:
   cs=compact(a,gg,k,L)
   if cs:
    ss=cs[0]['s'];row.update(focus=cs[0],screen=rates(a,gg,ss),scan=minwidth_search(a,gg,ss))
    good.append((a,gg,row))
   else:row['no_compact_extremum']=True
  stats.append(row)
  print('REBUILD',name,m,sign,inf.get('turn'),inf.get('converged'),row.get('focus',{}).get('F'),row.get('scan',{}).get('best_near_marginal'),flush=True)
  Path('rebuild.json').write_text(json.dumps(dict(parent=C[0],rows=stats),indent=2)+'\n')
def rank(q,t):
 z=q[2]['scan'].get(t)
 return z['min'] if z else -1e99
def confirm(a,gg,row,s,threshold):
 runs=[]
 for grid in [.0025,.00125,.000625]:
  x=s+np.arange(-round(.105/grid),round(.105/grid)+1)*grid
  R,V=gg.sol(x)
  a0,b0,da,db=derv(k,L,a,x);H=np.zeros((8,len(x)),complex);H[0]=R;H[4:6]=[a0,b0];H[6:]=[a0.conj(),b0.conj()]
  f,parts=rhs(H,grid,0,True);R,_,_,_,_,_,_,Rxx=parts[:8]
  arr=chart_data(a,gg,k,L,x)
  sel=abs(x-s)<.06+1e-10
  cross=f[2].real-Rxx;own=f[2].real+Rxx
  tmp=dict(dx=grid,cross_error=float(max(abs(cross[sel]-arr[sel,6]))),own_error=float(max(abs(own[sel]-arr[sel,7]))),
        min_cross=float(min(cross[sel])),min_own=float(min(own[sel])))
  runs.append(tmp)
 b1=gg.sol(s)
 for step in [.006,.003]:
  xx=np.linspace(1e-4,L,int(np.ceil(L/step))+1)
  b,q=bq(*derv(k,L,a,xx));truth,meta=turning_for(L,xx,b,q,1.,max_step=step)
  if meta['turn']:runs.append(dict(h=step,turned=True));continue
  runs.append(dict(h=step,turned=False,max_at_s=float(np.max(abs(truth.sol(s)-b1))),state=state(a,truth,k,L,np.linspace(s-.06,s+.06,961))))
 return dict(key=row['key'],power=row['power'],sign=row['sign'],s=s,qualification=threshold,checks=runs,curve=chart_data(a,gg,k,L,s+np.linspace(-.15,.15,301)).tolist())
out=[]
for kind in ['best_near_marginal','best_locally_ordinary']:
 a,gg,row=max(good,key=lambda o:rank(o,kind))
 score=row['scan'][kind]
 if score is None:continue
 s=score['center'];out.append(confirm(a,gg,row,s,kind))
 if kind=='best_near_marginal' and score['min']>0:
  s1=state(a,gg,k,L,np.linspace(s-.06,s+.06,2401))
  independent=all(q.get('state',{}).get('weak_min',-1)>0 for q in out[-1]['checks'] if 'h' in q)
  if s1['weak_min']>0 and s1['min_Rprime']>0 and s1['max_F']<.01 and s1['min_rho']>=0 and independent:
   w=min(.9,s-.26);T=min(.16,(w-.23)/2.)
   out[-1]['coupled']=[follow(a,gg,k,L,s,dx,end=T,width=w,offsets=np.linspace(-.06,.06,31)) for dx in [.01,.005,.0025]]
Path('confirm.json').write_text(json.dumps(out,indent=2)+'\n')
