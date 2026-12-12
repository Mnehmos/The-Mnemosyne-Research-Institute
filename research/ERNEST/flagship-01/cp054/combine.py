"""Combine conservative independent margins; no omitted time or radial interval."""
import csv,numpy as np
def read(f):return list(csv.DictReader(open(f)))
D=read('box_support.csv');A=read('bridge_iv.csv');B=read('tight.csv')
def match(d,**kw):return next(x for x in d if all(float(x[k])==v for k,v in kw.items()))
with open('all_time.csv','w',newline='') as f:
 w=csv.writer(f);w.writerow('T R box_ratio alias_ratio omitted_radial_ratio late_ratio total_ratio amp_at_eps05 benchmark'.split())
 for x in D:
    T,R=float(x['T']),float(x['R'])
    if T!=128: continue
    a=match(A,T=T,R=R);b=match(B,T=T,R=R,step=1)
    v=[float(x['upper']),float(b['alias_integrated']),float(a['radial_integrated']),float(b['late_total'])]
    w.writerow([T,R,*v,sum(v),.05*sum(v),np.sqrt(.061513)])
