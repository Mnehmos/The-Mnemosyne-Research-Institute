"""Reproduce CP109, four independent batch labels (run all)."""
import importlib,argparse,json,numpy as np,os
from history import initial,History
from regular_solver import simulate
def initGR(C):
 H=History(C)
 def f(l):
    U=H.speed(l);M=H.mass(l)
    return np.array([l,U,1+0*l,1+0*l,-np.sqrt(2*M/l**3)*.5*(l**3*H.D(l)/M-1),
      0*l,0*l,0*l,2*M/l**3]),H.D(l),1.,dict(C=C,variant="GR marginal")
 return f
def exactGR(y,t):
 r=y[0];M=y[-1]*r**3/2
 rr=(r**1.5-1.5*np.sqrt(2*M)*t)**(2/3)
 return rr,-np.sqrt(2*M/rr)
def run(case):
 C,N,L,T,dx,dt,v,cfl=case
 kwargs=dict(N=N,Lout=L,tstop=1.75 if C==.18 else 1.42,floor=.10,cfl=cfl,launch_arg=.92 if C==.18 else .65)
 if v=='GR':return simulate("gr",2.,.18,C,initializer=initGR(C),gr_exact_fn=exactGR,**kwargs)
 return simulate("screen",2.,.18,C,initializer=lambda l:initial(l,C,2.,T,dx,dt,v),**kwargs)
def main():
 p=argparse.ArgumentParser();p.add_argument("--set",choices=["compact18","compact30","sensitivity","GR"],default="compact30")
 q=p.parse_args().set
 allj={
 'compact18':[(.18,N,5.8,30,.018,.023,v,.28) for N,v in [(1800,'retarded'),(3600,'retarded'),(3600,'tracking')]],
 'compact30':[(.30,N,5.8,30,.018,.023,v,.28) for N,v in [(1800,'retarded'),(3600,'retarded'),(3600,'tracking')]],
 'sensitivity':[(.30,3600,5.8,15,.022,.027,'retarded',.28),
                 (.30,3600,5.8,48,.014,.017,'retarded',.28),
                 (.30,3960,6.38,30,.018,.023,'retarded',.14)],
 'GR':[(C,1800,5.8,0,0,0,'GR',.28) for C in [.18,.30]]}
 out=[]
 for pa in allj[q]:
  z=run(pa);out.append(z);a=z['records'][-1];info=z['initial_info']
  print(info['variant'],pa[:6],z['trapped'],z['trapped_EF'],z['end'],z['exit'],z['max_anti'],
        a['constraint'],a.get('gr_exact_error'),flush=True)
  with open('results_'+os.environ.get('CP109_OUTPUT','')+q+'.json','w') as f:json.dump(out,f,indent=2,default=lambda x:float(x))
if __name__=='__main__':main()
